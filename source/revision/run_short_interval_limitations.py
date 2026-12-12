"""Observed minute-position pressure burden and charted urine completeness."""
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, ROOT, LOCAL_CATALOG, check_frozen_inputs, duckdb, estimator
from run_dose_safety_audit import sicdb_measurements


def main():
    check_frozen_inputs()
    c=estimator.load_inputs()['clones']
    s=c[c.database.eq('SICdb')]
    p,_,_=sicdb_measurements(s)
    p=p[p.resolution.eq('decoded_minute_position')].groupby(['CaseID','seconds'],as_index=False)['map'].mean()
    by={key:g for key,g in p.groupby('CaseID')}
    rows=[]
    for row in s.itertuples(index=False):
        stop=min(row.assignment_stop_time,row.decision_time+21600)
        span=(stop-row.decision_time)/60
        vals=by[row.CaseID]
        vals=vals[vals.seconds.ge(row.decision_time)&vals.seconds.lt(stop)]
        assert not vals.seconds.duplicated().any()
        rows.append(dict(arm=row.strategy,obs=len(vals),span=span,
                         lt65=int(vals['map'].lt(65).sum()),lt60=int(vals['map'].lt(60).sum())))
    out=pd.DataFrame(rows).groupby('arm',as_index=False).sum()
    out['recorded_positions_MAP_lt65_fraction']=out.lt65/out.obs
    out['recorded_positions_MAP_lt60_fraction']=out.lt60/out.obs
    out['observed_minute_positions_per_assessed_minute']=out.obs/out.span
    out.to_csv(HERE/'sicdb_observed_minute_map_aggregate.csv',index=False)
    print(out.to_string(index=False),flush=True)

    # Hour bin completeness is a feasibility diagnostic. It does not create a urine-output endpoint.
    file=ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'
    sql="""WITH t AS (SELECT DISTINCT stay_id,trial_id,decision_time FROM read_csv_auto(?)),
    u AS (SELECT o.stay_id,o.charttime,o.storetime,o.itemid
          FROM mimiciv_icu.outputevents o JOIN (SELECT DISTINCT stay_id FROM t) s
            ON o.stay_id=cast(s.stay_id AS VARCHAR)
          WHERE o.itemid IN ('226559','226560','226561','226584','226563','226564','226565',
                           '226567','226557','226558','227488','227489')
          AND try_cast(o.value AS DOUBLE)>=0 AND lower(o.valueuom)='ml'),
    charted AS (
      SELECT t.trial_id,t.stay_id,
       count(DISTINCT floor(date_diff('second',try_cast(u.charttime AS TIMESTAMP),t.decision_time)/3600.0))
            FILTER (WHERE u.charttime IS NOT NULL) AS hours_charted,
       count(DISTINCT floor(date_diff('second',try_cast(u.charttime AS TIMESTAMP),t.decision_time)/3600.0))
            FILTER (WHERE u.storetime<strftime(t.decision_time,'%Y-%m-%d %H:%M:%S') AND u.storetime>=u.charttime)
            AS hours_available
      FROM t LEFT JOIN u ON u.stay_id=cast(t.stay_id AS VARCHAR)
      AND u.charttime>strftime(t.decision_time-interval '6 hours','%Y-%m-%d %H:%M:%S')
      AND u.charttime<strftime(t.decision_time,'%Y-%m-%d %H:%M:%S') GROUP BY ALL
    ) SELECT count(*) AS all_decisions,
      count(*) FILTER (WHERE hours_charted=6) AS all_6_bins_charted,
      count(DISTINCT stay_id) FILTER (WHERE hours_charted=6) AS patients_all_6_charted,
      count(*) FILTER (WHERE hours_available=6) AS all_6_bins_available,
      count(DISTINCT stay_id) FILTER (WHERE hours_available=6) AS patients_all_6_available
      FROM charted"""
    with duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True) as db:
        db.execute('SET threads=2')
        result=db.execute(sql,[str(file)]).df()
    result.to_csv(HERE/'mimic_urine_continuity_feasibility_aggregate.csv',index=False)
    print(result.to_string(index=False),flush=True)


if __name__=='__main__':
    main()
