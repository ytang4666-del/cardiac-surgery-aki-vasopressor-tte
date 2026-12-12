"""Describe charted vasoactive-agent coverage and restart events in the frozen windows."""
import os
import numpy as np
import pandas as pd

from run_mimic_audit import HERE, ROOT, LOCAL_CATALOG, duckdb, check_frozen_inputs, estimator
from run_sicdb_audit import RAW

MIMIC_AGENTS={221906:'norepinephrine',221289:'epinephrine',221749:'phenylephrine',
              221662:'dopamine',222315:'vasopressin',221653:'dobutamine',221986:'milrinone'}
PRIMARY_AGENTS=set(list(MIMIC_AGENTS)[:5])
H0=ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'


def mimic():
    item_list=', '.join(f"'{i}'" for i in MIMIC_AGENTS)
    query="""WITH d AS (
       SELECT stay_id,min(decision_time) AS earliest,max(decision_time)+interval '6 hours' AS latest
       FROM read_csv_auto(?) GROUP BY stay_id)
       SELECT d.stay_id AS CaseID,cast(i.itemid AS INTEGER) AS drug,
         epoch(try_cast(i.starttime AS TIMESTAMP)) AS start,
         epoch(try_cast(i.endtime AS TIMESTAMP)) AS stop
       FROM d JOIN mimiciv_icu.inputevents i ON i.stay_id=cast(d.stay_id AS VARCHAR)
       AND i.starttime<strftime(d.latest,'%Y-%m-%d %H:%M:%S')
       AND i.endtime>strftime(d.earliest,'%Y-%m-%d %H:%M:%S')
       WHERE i.itemid IN ("""+item_list+""")
       AND try_cast(i.rate AS DOUBLE)>0 AND i.starttime < i.endtime
       AND coalesce(i.statusdescription,'')<>'Rewritten'"""
    with duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True) as conn:
        conn.execute('SET threads=2')
        return conn.execute(query,[str(H0)]).df(), MIMIC_AGENTS, PRIMARY_AGENTS


def sicdb(clones):
    os.environ['SICDB_RAW_DIR']=str(RAW)
    import s0_feasibility as source
    source.SICDB_RAW_DIR=RAW
    cases=pd.read_csv(RAW/'cases.csv.gz',usecols=['CaseID','ICUOffset','WeightOnAdmission'])
    cases=cases[cases.CaseID.isin(clones.CaseID)]
    records,_,_=source.load_pressor_intervals(cases)
    labels={key:value['class'] for key,value in (source.PRESSOR_DRUGS|source.INOTROPE_DRUGS).items()}
    return (records.rename(columns={'DrugID':'drug','start_t_icu':'start','end_t_icu':'stop'})[['CaseID','drug','start','stop']],
            labels,set(source.PRESSOR_DRUGS))


def aggregate_composition(clones, meds, labels, main_agents):
    decisions=clones[clones.strategy.eq(estimator.STRATEGY_A)][['trial_id','CaseID','PatientID','decision_time']]
    at0=decisions.merge(meds,on='CaseID',how='left')
    at0=at0[at0.start.le(at0.decision_time)&at0.stop.gt(at0.decision_time)]
    rows=[]
    for agent,name in labels.items():
        g=at0[at0.drug.eq(agent)]
        rows.append(dict(agent=name,decision_denominator=len(decisions),patient_denominator=decisions.PatientID.nunique(),
                         exposed_decisions=g.trial_id.nunique(),exposed_patients=g.PatientID.nunique()))
    pos=at0[at0.drug.isin(main_agents)].drop_duplicates(['trial_id','drug'])
    ne_id=next(code for code,name in labels.items() if name=='norepinephrine')
    agents=pos.groupby('trial_id').drug.agg(frozenset)
    only_ne=set(agents.index[agents.eq(frozenset([ne_id]))])
    no_covered=decisions[~decisions.trial_id.isin(agents.index)]
    g=decisions[decisions.trial_id.isin(only_ne)]
    for name,value in [('norepinephrine_only_among_mapped_pressors',g),('no_mapped_active_infusion',no_covered)]:
        rows.append(dict(agent=name,decision_denominator=len(decisions),patient_denominator=decisions.PatientID.nunique(),
                         exposed_decisions=value.trial_id.nunique(),exposed_patients=value.PatientID.nunique()))
    return pd.DataFrame(rows)


def restart_check(clones, meds, main_agents):
    groups={case: g.sort_values('start') for case,g in meds[meds.drug.isin(main_agents)].groupby('CaseID')}
    rows=[]
    for row in clones.itertuples(index=False):
        end=min(row.decision_time+6*3600,row.assignment_stop_time)
        source=groups.get(row.CaseID)
        if source is None or end<=row.decision_time:
            continue
        intervals=source[source.start.lt(end)&source.stop.gt(row.decision_time)][['start','stop']]
        overlap=intervals[intervals.start.le(row.decision_time)]
        if overlap.empty:
            continue
        reach=overlap.stop.max()
        restart=False
        gap=np.nan
        for interval in intervals[intervals.start.gt(row.decision_time)].itertuples(index=False):
            if interval.start>reach+1e-6:
                gap=interval.start-reach
                restart=True
                break
            reach=max(reach,interval.stop)
        rows.append(dict(strategy=row.strategy,patient=row.PatientID,
                         early_stopped=bool(restart or reach<end-1e-6),
                         restarted=restart,restarted_after_at_least_15min=bool(restart and gap>=900)))
    z=pd.DataFrame(rows)
    return z.groupby('strategy',as_index=False).agg(
       eligible_with_active_source_at_T0=('patient','size'),patients=('patient','nunique'),
       stopped_before_assignment_stop=('early_stopped','sum'),
       restart_before_assignment_stop=('restarted','sum'),
       restart_after_at_least_15_min=('restarted_after_at_least_15min','sum'))


def main():
    check_frozen_inputs()
    clones=estimator.load_inputs()['clones']
    tables=[]
    restart=[]
    for db in ['MIMIC','SICdb']:
        c=clones[clones.database.eq(db)]
        src,lab,agents=mimic() if db=='MIMIC' else sicdb(c)
        tables.append(aggregate_composition(c,src,lab,agents).assign(database=db))
        restart.append(restart_check(c,src,agents).assign(database=db))
    out=pd.concat(tables,ignore_index=True)
    out.to_csv(HERE/'drug_composition_aggregate.csv',index=False)
    pd.concat(restart,ignore_index=True).to_csv(HERE/'infusion_restart_aggregate.csv',index=False)
    print(out.to_string(index=False),flush=True)


if __name__=='__main__':
    main()
