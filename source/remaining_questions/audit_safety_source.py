"""Replay the original five-channel drainage rule against frozen admission paths."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'revision' if HERE.parent.name=='source'
                      else HERE.parents[1]/'perioperative_revision_data_audit'))
from audit_pacu_and_discharge import CATALOG,H0
from run_mimic_audit import check_frozen_inputs,duckdb,estimator


def main(out):
    check_frozen_inputs()
    d=estimator.load_inputs()['clones'].loc[lambda x:x.database.eq('MIMIC')&x.strategy.eq(estimator.STRATEGY_A)]
    with duckdb.connect(str(CATALOG),read_only=True) as con:
        con.execute("SET threads=2")
        actual=con.execute("""
            WITH decisions AS (
                SELECT DISTINCT trial_id,stay_id,decision_time FROM read_csv_auto(?)
            ), bounds AS (
                SELECT stay_id,min(decision_time) AS lo,max(decision_time)+INTERVAL '6 hours' AS hi
                FROM decisions GROUP BY 1
            ), records AS MATERIALIZED (
                SELECT b.stay_id,cast(o.charttime AS TIMESTAMP) AS at_time,o.itemid,try_cast(o.value AS DECIMAL(22,8)) AS vol
                FROM bounds b JOIN mimiciv_icu.outputevents o ON o.stay_id=cast(b.stay_id AS VARCHAR)
                WHERE o.charttime>strftime(b.lo,'%Y-%m-%d %H:%M:%S') AND o.charttime<=strftime(b.hi,'%Y-%m-%d %H:%M:%S')
                  AND o.itemid IN ('226588','226589','229413','229414','226592') AND try_cast(o.value AS DOUBLE)>0
            ), visits AS (
                SELECT d.trial_id,r.at_time,r.itemid,r.vol,
                    sum(r.vol) OVER (PARTITION BY d.trial_id ORDER BY r.at_time,r.itemid
                       ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW) AS cumvol
                FROM decisions d JOIN records r USING(stay_id)
                  WHERE r.at_time>d.decision_time AND r.at_time<=d.decision_time+INTERVAL '6 hours'
            ) SELECT trial_id,epoch(min(at_time) FILTER (WHERE cumvol>=500)) AS reconstructed
              FROM visits GROUP BY 1
        """,[str(H0)]).df()
    a=d.merge(actual,on='trial_id',how='left',validate='one_to_one')
    before=a.mimic_first_chest_output_crossing_time_0_6h_common
    after=a.reconstructed
    agreement=np.isclose(before,after,atol=1e-6,rtol=0,equal_nan=True)
    pd.DataFrame([dict(decisions=len(a),patients=a.PatientID.nunique(),frozen_drain_crossings=before.notna().sum(),
        replay_drain_crossings=after.notna().sum(),same_clock_or_both_absent=agreement.sum(),
        replay_only=(before.isna()&after.notna()).sum(),historical_only=(before.notna()&after.isna()).sum(),
        both_with_time_difference=(before.notna()&after.notna()&~agreement).sum(),
        frozen_new_ECMO_in_grace=a.mimic_first_new_ecmo_time_0_6h_common.notna().sum())]).to_csv(out,index=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    main(parser.parse_args().output)
