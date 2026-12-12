"""Refit censoring on time-vetted recovery proxies. Write only aggregate output."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
if HERE.parent.name == "source":
    modules = [(HERE.parent, n) for n in ("revision", "second_audit", "recovery", "scientific_closeout")]
else:
    modules = [(HERE.parents[1], n) for n in ("perioperative_revision_data_audit",
                "perioperative_second_audit", "perioperative_recovery_model")]
    modules.append((HERE.parent, "scientific_closeout"))
for base, name in modules:
    sys.path.insert(0, str(base / name))

from run_lactate_trend import TERM, lactate_trends
from run_mimic_audit import LOCAL_CATALOG, check_frozen_inputs, duckdb, estimator, match_labs, restrict_inputs
from run_focused_cluster_bootstrap import estimate, initialize, replay
from read_labs import source_labs
import run_clinical_recovery_model as clinical

KEYS = ["case_id", "row_start"]
CO = "cardiac_output_6h"
DRAIN = "recorded_chest_drain_6h"
PROXIES = [CO, DRAIN]
CUTOFFS = """
WITH bounds AS (
  SELECT case_id, min(moment) - INTERVAL '6 hours' AS lo, max(moment) AS hi
  FROM cutoffs GROUP BY case_id
), source_events AS MATERIALIZED (
  SELECT b.case_id, e.itemid, try_cast(e.charttime AS TIMESTAMP) AS measured,
    try_cast(e.storetime AS TIMESTAMP) AS stored, try_cast(e.{value} AS DOUBLE) AS value
  FROM bounds b JOIN mimiciv_icu.{table} e ON e.stay_id=cast(b.case_id AS VARCHAR)
  WHERE e.charttime>=strftime(b.lo,'%Y-%m-%d %H:%M:%S')
    AND e.charttime<strftime(b.hi,'%Y-%m-%d %H:%M:%S')
    AND e.itemid IN ({ids}) AND lower(trim(e.valueuom))='{unit}'
    AND {filter}
), available AS (
  SELECT c.case_id,c.row_start,c.moment,e.itemid,e.measured,e.stored,e.value
  FROM cutoffs c JOIN source_events e USING (case_id)
  WHERE e.measured>=c.moment-INTERVAL '6 hours' AND e.measured<c.moment
    AND e.stored>=e.measured AND e.stored<c.moment
)
"""


def measurements(panel):
    cutoffs = panel[KEYS].drop_duplicates().assign(moment=lambda x: pd.to_datetime(x.row_start,unit="s"))
    co_query = CUTOFFS.format(value="valuenum",table="chartevents",
                              ids="'220088','224842','228369'",unit="l/min",
                              filter="try_cast(e.valuenum AS DOUBLE) BETWEEN .5 AND 20") + """
    , latest AS (
      SELECT DISTINCT case_id, row_start, moment, measured, value
      FROM available QUALIFY measured=max(measured) OVER (PARTITION BY case_id,row_start)
    ) SELECT case_id,row_start,median(value) AS cardiac_output_6h,
      epoch(max(moment)-max(measured))/3600 AS recent_CO_age_h
    FROM latest GROUP BY case_id,row_start
    """
    drain_query = CUTOFFS.format(value="value",table="outputevents",
                                 ids="'226588','226589','226590','226591','226592','226593','226595','229413','229414'",
                                 unit="ml",filter="try_cast(e.value AS DOUBLE)>=0") + """
    , dedup AS (
      SELECT case_id,row_start,itemid,measured,median(value) AS value
      FROM (SELECT DISTINCT case_id,row_start,itemid,measured,stored,value FROM available
            QUALIFY stored=max(stored) OVER (PARTITION BY case_id,row_start,itemid,measured))
      GROUP BY case_id,row_start,itemid,measured
    ) SELECT case_id,row_start,sum(value) AS recorded_chest_drain_6h,count(*) AS chest_records_6h
    FROM dedup GROUP BY case_id,row_start
    """
    catalog = LOCAL_CATALOG / "catalog/clinical_raw_2026-11-23.duckdb"
    with duckdb.connect(str(catalog),read_only=True) as con:
        con.execute("SET threads=4")
        con.register("cutoffs",cutoffs)
        co = con.execute(co_query).df()
        drain = con.execute(drain_query).df()
    assert co.recent_CO_age_h.between(0,6,inclusive="right").all()
    assert drain.recorded_chest_drain_6h.ge(0).all()
    return cutoffs[KEYS].merge(co,on=KEYS,how="left",validate="one_to_one").merge(
        drain,on=KEYS,how="left",validate="one_to_one")


def coverage(panel, output):
    risk = panel[panel.risk_set_included.eq(1)]
    groups = [(s,"all",g) for s,g in risk.groupby("strategy")]
    groups.extend((s,b,g) for (s,b),g in risk.groupby(["strategy","model_state"]))
    rows = []
    for strategy,state,g in groups:
        for term in PROXIES:
            observed = g.loc[g[term].notna()]
            rows.append(dict(strategy=strategy,state=state,term=term,risk_rows=len(g),
                             observed_rows=len(observed),observed_patients=observed.subject_id.nunique(),
                             median_CO_age_h=observed.recent_CO_age_h.median() if term==CO else np.nan,
                             median_value=observed[term].median(),
                             explicit_zero=int(observed[term].eq(0).sum())))
    pd.DataFrame(rows).to_csv(output/"recovery_proxy_coverage_aggregate.csv",index=False)


def diagnose(source, columns, label):
    with clinical.recovery.denominator(columns):
        risk, final, fit = estimator.refit_ipcw(source["hourly"])
    assert fit.numerator_converged.all() and fit.denominator_converged.all()
    report = estimator.final_estimator_diagnostics(final,risk)
    for strategy,g in final[final.retained_uncensored_clone.eq(1)].groupby("strategy"):
        w = g.groupby("subject_id").final_stabilized_ipcw_truncated_1_99.sum()
        report.loc[report.strategy.eq(strategy),"patient_ESS"] = estimator.ess(w)
    rows = []
    for (strategy,state),g in risk.groupby(["strategy","model_state"]):
        kept = g[g.uncensored.eq(1)]
        weights = kept.cumulative_stabilized_ipcw.to_numpy()
        names = ["decision_neq_z", *(f"{term}_{suffix}" for term in [TERM,*PROXIES]
                                    for suffix in ("recovery_model","recovery_missing"))]
        for column in names:
            rows.append(dict(model=label,strategy=strategy,state=state,covariate=column,risk_rows=len(g),
                retained_rows=len(kept),weighted_SMD=clinical.recovery.smd(g[column].to_numpy(),
                                                                          kept[column].to_numpy(),weights)))
    return report.assign(model=label),pd.DataFrame(rows)


def main(output, comparator_path, workers):
    output.mkdir(parents=True,exist_ok=True)
    check_frozen_inputs()
    labs = source_labs()
    timing = match_labs()
    include = set(timing.loc[timing.seconds_from_available.ge(0),"trial_id"])
    assert len(include)==2014
    with patch.object(clinical,"source_labs",return_value=labs):
        full,expanded,_ = clinical.trials_in_original_order()
    source = restrict_inputs(full,include)
    panel = source["hourly"]
    covariates = measurements(panel)
    panel = panel.merge(covariates,on=KEYS,validate="many_to_one").merge(
        lactate_trends(panel,labs),on=["subject_id",*KEYS],validate="many_to_one")
    del labs
    coverage(panel,output)
    with patch.object(clinical.recovery,"ALL_TERMS",[TERM]):
        panel,lactate_cols,_ = clinical.recovery.prepare_covariates(panel)
    with patch.object(clinical.recovery,"ALL_TERMS",PROXIES):
        source["hourly"],proxy_cols,_ = clinical.recovery.prepare_covariates(panel)
    old_columns = [*expanded,*lactate_cols]
    new_columns = [*old_columns,*proxy_cols]
    config = estimator.AnalysisConfig("recovery_proxies",database="MIMIC")
    subjects = estimator.subject_list_for_config(full,config,"MIMIC")
    included = set(estimator.subject_list_for_config(source,config,"MIMIC"))
    clones = estimator.make_common_or_broader_outcomes(source["clones"],config.endpoint)
    assert (len(subjects),len(included),len(clones))==(422,395,4028)
    old = estimate(source,clones,old_columns,None,verify=True)
    np.testing.assert_allclose(old["RD"],-0.062004251121397624,atol=1e-9,rtol=0)
    print("Replayed the existing lactate sensitivity. New proxy coverage exported.",flush=True)
    reports,balance = [],[]
    for label,columns in [("lactate",old_columns),("lactate_cardio_drainage",new_columns)]:
        w,b = diagnose(source,columns,label)
        reports.append(w)
        balance.append(b)
    pd.concat(reports).to_csv(output/"recovery_proxy_weights_aggregate.csv",index=False)
    pd.concat(balance).to_csv(output/"recovery_proxy_balance_aggregate.csv",index=False)
    new = estimate(source,clones,new_columns,None,verify=True)
    print("New risk difference and paired point change (proportions):",new["RD"],new["RD"]-old["RD"],flush=True)
    archived = pd.read_csv(comparator_path).set_index("attempt").sort_index()
    assert len(archived)==1000 and archived.valid.eq(1).all()
    rng = np.random.default_rng(estimator.PRIMARY_SEED)
    draws = [(i,rng.choice(subjects,len(subjects),replace=True)) for i in range(1,1001)]
    for i in (1,500,1000):
        counts = pd.Series(draws[i-1][1]).value_counts().astype(float)
        previous = estimate(source,clones,old_columns,counts,verify=True)
        fields = ["A_risk","B_risk","RD"]
        np.testing.assert_allclose([previous[k] for k in fields],archived.loc[i,fields].astype(float),
                                   atol=1e-9,rtol=0)
    work = {"lactate_cardio_drainage":(source,clones,new_columns,included)}
    result = []
    with ProcessPoolExecutor(max_workers=workers,initializer=initialize,initargs=(work,)) as pool:
        tasks = [pool.submit(replay,draws[i:i+20]) for i in range(0,1000,20)]
        for count,done in enumerate(as_completed(tasks),1):
            result.extend(done.result())
            if count%10==0:
                print("Completed draws:",len(result),flush=True)
    result = pd.DataFrame(result).set_index("attempt").sort_index()
    assert result.index.equals(archived.index)
    for name in ("sampled_patient_instances","distinct_sampled_patients"):
        np.testing.assert_array_equal(result[name],archived[name])
    result["lactate_RD"] = archived.RD
    result["delta_RD"] = result.RD-archived.RD
    result.to_csv(output/"recovery_proxy_draws_aggregate.csv")
    good = result[result.valid.eq(1)]
    summary = dict(patients=395,decisions=2014,attempted=len(result),valid=len(good),
                   failed=len(result)-len(good),**new,lactate_RD=old["RD"],delta_RD=new["RD"]-old["RD"])
    for metric in ("A_risk","B_risk","RD","RR","delta_RD"):
        summary[metric+"_lower"],summary[metric+"_upper"] = good[metric].quantile([.025,.975])
    pd.DataFrame([summary]).to_csv(output/"recovery_proxy_effect_aggregate.csv",index=False)
    print(pd.DataFrame([summary]).to_string(index=False),flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--comparator",type=Path,required=True)
    ap.add_argument("--workers",type=int,default=5)
    args = ap.parse_args()
    try:
        main(args.output,args.comparator,args.workers)
    except Exception as error:
        print("Recovery proxy analysis failed:",type(error).__name__,file=sys.stderr)
        raise SystemExit(1)
