"""Compare all candidate large escalations to frozen H0 and calculate full rescue counts."""
from heapq import heappush, heappop
from bisect import bisect_left, bisect_right
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, ROOT, LOCAL_CATALOG, check_frozen_inputs, duckdb, estimator
from run_mimic_drug_composition import MIMIC_AGENTS

H0=ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'


def source_data():
    bounds="""WITH windows AS (
        SELECT stay_id,min(decision_time)-interval '1 hour' AS lower_time,
        max(decision_time)+interval '6 hours' AS upper_time
        FROM read_csv_auto(?) GROUP BY stay_id
    ) """
    # For same-agent overlapping records use the maximum available rate, matching
    # the frozen SQL maxima over joined overlapping combinations. Keep distinct
    # source segment boundaries, including starts and stops of inotropes.
    medications=bounds+"""SELECT w.stay_id AS CaseID,cast(e.itemid AS INTEGER) AS drug,
       epoch(try_cast(e.starttime AS TIMESTAMP)) AS starts,epoch(try_cast(e.endtime AS TIMESTAMP)) AS ends,
       CASE WHEN e.itemid='221906' AND e.rateuom='mg/kg/min' AND try_cast(e.patientweight AS DOUBLE)<>1
                THEN try_cast(e.rate AS DOUBLE)*1000
            WHEN e.itemid='221749' AND e.rateuom='mcg/min'
                THEN try_cast(e.rate AS DOUBLE)/nullif(try_cast(e.patientweight AS DOUBLE),0)
            WHEN e.itemid='222315' AND e.rateuom='units/min' THEN try_cast(e.rate AS DOUBLE)*2.5
            WHEN e.itemid='222315' THEN try_cast(e.rate AS DOUBLE)*2.5/60
            WHEN e.itemid='221749' THEN try_cast(e.rate AS DOUBLE)*.1
            WHEN e.itemid='221662' THEN try_cast(e.rate AS DOUBLE)*.01
            WHEN e.itemid IN ('221653','221986') THEN 0
            ELSE try_cast(e.rate AS DOUBLE) END AS neq,
       e.rateuom
      FROM windows w JOIN mimiciv_icu.inputevents e ON e.stay_id=cast(w.stay_id AS VARCHAR)
        AND e.starttime<strftime(w.upper_time,'%Y-%m-%d %H:%M:%S')
        AND e.endtime>strftime(w.lower_time,'%Y-%m-%d %H:%M:%S')
      WHERE e.itemid IN ('221906','221289','221749','221662','222315','221653','221986')
        AND e.endtime>e.starttime"""
    chart=bounds+"""SELECT w.stay_id AS CaseID,epoch(try_cast(c.charttime AS TIMESTAMP)) AS seconds,
      avg(try_cast(c.valuenum AS DOUBLE)) AS MAP
      FROM windows w JOIN mimiciv_icu.chartevents c ON c.stay_id=cast(w.stay_id AS VARCHAR)
        AND c.charttime>=strftime(w.lower_time,'%Y-%m-%d %H:%M:%S')
        AND c.charttime<=strftime(w.upper_time,'%Y-%m-%d %H:%M:%S')
      WHERE c.itemid IN ('220052','220181','225312') AND try_cast(c.valuenum AS DOUBLE)>0
      AND try_cast(c.valuenum AS DOUBLE)<300 GROUP BY ALL HAVING MAP BETWEEN 20 AND 200"""
    with duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True) as con:
        con.execute('SET threads=2')
        m=con.execute(medications,[str(H0)]).df()
        p=con.execute(chart,[str(H0)]).df()
    # Apply the weight conversion before phenylephrine's equivalence coefficient.
    m.loc[m.drug.eq(221749)&m.rateuom.eq('mcg/min'),'neq']*=.1
    return m,p


def segments(data):
    d=data.sort_values('starts')
    times=np.unique(np.r_[d.starts,d.ends])
    active={}
    rows=iter(d.itertuples(index=False))
    next_record=next(rows,None)
    out=[]
    for at in times[:-1]:
        while next_record is not None and next_record.starts<=at:
            v=next_record.neq
            if pd.notna(v) and v>=0:
                heappush(active.setdefault(next_record.drug,[]),(-v,next_record.ends))
            next_record=next(rows,None)
        total=0.
        for heap in active.values():
            while heap and heap[0][1]<=at:
                heappop(heap)
            total+=-heap[0][0] if heap else 0.
        dose=np.floor(total*10000+.5+1e-9)/10000
        out.append((at,dose))
    return pd.DataFrame(out,columns=['starts','neq'])


def main():
    check_frozen_inputs()
    meds,maps=source_data()
    e=estimator.load_inputs()
    clones=e['clones'].loc[lambda d:d.database.eq('MIMIC')]
    h0=pd.read_csv(H0,usecols=['clone_id','decision_neq_dose','h6_neq_dose',
                              'first_unrescued_prohibited_escalation_time'])
    merged=clones.merge(h0,on='clone_id',validate='one_to_one')
    times=pd.to_datetime(merged.first_unrescued_prohibited_escalation_time,errors='coerce')
    merged['frozen_unrescued']=(times-pd.Timestamp('1970-01-01')).dt.total_seconds()
    gmeds={case:segments(g) for case,g in meds.groupby('CaseID')}
    gmaps={case:g.sort_values('seconds') for case,g in maps.groupby('CaseID')}
    rows=[]
    for rec in merged.itertuples(index=False):
        a=rec.decision_time
        g=gmeds[rec.CaseID]
        dose=g.loc[g.starts.le(a),'neq'].iloc[-1]
        p=gmaps.get(rec.CaseID,maps.iloc[:0])
        pm=p.seconds.to_numpy()
        values=p.MAP.to_numpy()
        z=g[g.starts.lt(a+21600)].copy()
        ix=z.index[z.starts.le(a)]
        if len(ix):
            z=z.loc[ix[-1]:].copy()
        z.loc[z.starts.lt(a),'starts']=a
        escalated=z[z.neq.ge(rec.decision_neq_dose*1.25-1e-10)&
                     z.neq.sub(rec.decision_neq_dose).ge(.02-1e-10)]
        all_unres=[]
        all_res=[]
        for at in escalated.starts.to_numpy():
            w=values[bisect_right(pm,at-3600):bisect_left(pm,at)]
            if len(w) and (w.min()<60 or w.mean()<65):
                all_res.append(at)
            else:
                all_unres.append(at)
        first=all_unres[0] if all_unres else np.nan
        match=np.isclose(first,rec.frozen_unrescued,rtol=0,atol=1e-6,equal_nan=True)
        rows.append(dict(strategy=rec.strategy,trial=rec.trial_id,patient=rec.PatientID,
          t0_dose_matches=abs(dose-rec.decision_neq_dose)<=1e-6,first_unrescued_matches=match,
          rescued_by_assignment_end=sum(at<=rec.assignment_stop_time for at in all_res),
          unrescued_by_assignment_end=sum(at<=rec.assignment_stop_time for at in all_unres)))
    r=pd.DataFrame(rows)
    audit=r.groupby('strategy',as_index=False).agg(
       clones=('trial','size'),t0_dose_matches=('t0_dose_matches','sum'),
       first_unrescued_matches=('first_unrescued_matches','sum'))
    audit.to_csv(HERE/'mimic_rescue_replay_agreement_aggregate.csv',index=False)
    print(audit.to_string(index=False),flush=True)
    if not (r.t0_dose_matches.all() and r.first_unrescued_matches.all()):
        print('Historical signed counts retained. Exact all-segment equality not established.',flush=True)
        return
    rows=[]
    for arm,g in r.groupby('strategy'):
        ok=g.rescued_by_assignment_end.gt(0)
        rows.append(dict(strategy=arm,clones_assessed=len(g),clones_with_rescue=int(ok.sum()),
          patients_with_rescue=g.loc[ok,'patient'].nunique(),mapped_rescue_segments=g.rescued_by_assignment_end.sum(),
          clones_with_more_than_one_rescue_segment=int(g.rescued_by_assignment_end.gt(1).sum()),
          scopes='all large-dose segment starts up to the stop of strategy assessment'))
    result=pd.DataFrame(rows)
    result.to_csv(HERE/'mimic_full_rescue_replay_aggregate.csv',index=False)
    print(result.to_string(index=False),flush=True)


if __name__=='__main__':
    main()
