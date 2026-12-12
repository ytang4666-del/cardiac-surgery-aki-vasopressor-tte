"""Screen support for a narrower policy without using post-assignment outcomes as predictors."""

import argparse
import os
from pathlib import Path
import sys
from bisect import bisect_right

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
revision = HERE.parent/"revision" if HERE.parent.name=="source" else HERE.parents[1]/"perioperative_revision_data_audit"
sys.path.insert(0,str(revision))
from run_mimic_audit import check_frozen_inputs, estimator, SIC_PROJECT
from run_mimic_rescue_replay import H0, source_data, segments
from run_sicdb_audit import RAW

HOUR = 3600
RULES = {
    "A": {3:.75,4:.75,5:.50,6:.50},
    "B": {h:1. for h in range(1,7)},
}
TOL=1e-9


def mimic_doses(clones):
    inputs,_ = source_data()
    frozen = pd.read_csv(H0,usecols=["clone_id","decision_neq_dose",*[f"h{h}_neq_dose" for h in range(3,7)]])
    decisions = clones.merge(frozen,on="clone_id",validate="one_to_one")
    by_case = {}
    for case,g in inputs.groupby("CaseID"):
        x = segments(g)
        by_case[case] = (x.starts.to_numpy(),x.neq.to_numpy(),g.ends.max())
    rows = []
    for d in decisions.itertuples(index=False):
        times,doses,last = by_case[d.CaseID]
        def at(t):
            pos = bisect_right(times,t)-1
            return doses[pos] if pos>=0 and t<last else 0.
        assert abs(at(d.decision_time)-d.decision_neq_dose)<1e-6
        absolute = [at(d.decision_time+h*HOUR) for h in (1,2)]
        absolute.extend(0. if pd.isna(v) else v for v in [d.h3_neq_dose,d.h4_neq_dose,d.h5_neq_dose,d.h6_neq_dose])
        rows.append([d.trial_id,d.decision_neq_dose,*[value/d.decision_neq_dose for value in absolute]])
    return pd.DataFrame(rows,columns=["trial_id","decision_neq_dose",*range(1,7)])


def sic_doses(clones):
    os.environ["SICDB_RAW_DIR"] = str(RAW)
    import s0_feasibility
    from s1_exact_clone_censor import dose_at_case
    s0_feasibility.SICDB_RAW_DIR = RAW
    cases = pd.read_csv(RAW/"cases.csv.gz",usecols=["CaseID","WeightOnAdmission","ICUOffset"])
    cases = cases[cases.CaseID.isin(clones.CaseID)]
    med,_,_ = s0_feasibility.load_pressor_intervals(cases)
    groups = dict(tuple(med.groupby("CaseID")))
    trials = pd.read_csv(SIC_PROJECT/"outputs/phaseS1_2_outcome_assignment_repair/S12_04_eligible_decision_rows.csv",
                         usecols=["trial_id","CaseID","decision_t_icu","decision_total_neq"])
    assert set(trials.trial_id)==set(clones.trial_id)
    out = []
    for d in trials.itertuples(index=False):
        g=groups[d.CaseID]
        assert abs(dose_at_case(g,d.decision_t_icu)-d.decision_total_neq)<1e-7
        out.append([d.trial_id,d.decision_total_neq,*[dose_at_case(g,d.decision_t_icu+h*HOUR)/d.decision_total_neq
                                 for h in range(1,7)]])
    return pd.DataFrame(out,columns=["trial_id","decision_neq_dose",*range(1,7)])


def summarize(data,doses,db):
    frame = data.merge(doses,on="trial_id",validate="many_to_one")
    time_to_stop = (frame.assignment_stop_time-frame.decision_time)/HOUR
    dose = frame.decision_neq_dose
    frame["band"] = pd.cut(dose,[-np.inf,.03,.06,.10,np.inf],
                           labels=["le_0.03","0.03_to_0.06","0.06_to_0.10","gt_0.10"])
    rows = []
    for arm,policy in RULES.items():
        arm_only = frame.strategy.eq(estimator.STRATEGY_A if arm=="A" else estimator.STRATEGY_B)
        original = arm_only & (~frame.artificial_censor.eq(1) | time_to_stop.gt(6+TOL))
        full_original = original & time_to_stop.ge(6-TOL)
        expected = {("MIMIC","A"):950,("MIMIC","B"):570,("SICdb","A"):94,("SICdb","B"):48}
        assert int(full_original.sum())==expected[db,arm]
        top_line = frame[6].le(.50+TOL) if arm=="A" else frame[6].ge(1.-TOL)
        h6_expected = {("MIMIC","A"):773,("MIMIC","B"):375,("SICdb","A"):79,("SICdb","B"):35}
        size = int((full_original&top_line).sum())
        assert size==h6_expected[db,arm], (db,arm,size,h6_expected[db,arm])
        tracks = arm_only.copy()
        for h in range(1,7):
            if h in policy:
                dose_ok = frame[h].le(policy[h]+TOL) if arm=="A" else frame[h].ge(policy[h]-TOL)
                tracks &= dose_ok
            complete = arm_only & time_to_stop.ge(h-TOL) & (~frame.artificial_censor.eq(1) | time_to_stop.gt(h+TOL))
            supported = complete & tracks
            for label,band in [("all",arm_only),*((str(x),frame.band.eq(x)) for x in frame.band.cat.categories)]:
                rows.append(dict(database=db,arm=arm,hour=h,baseline_dose_band=label,
                    candidate_decisions=int((arm_only&band).sum()),
                    candidate_patients=frame.loc[arm_only&band,"PatientID"].nunique(),
                    original_compatible_observed=int((complete&band).sum()),
                    stricter_compatible_observed=int((supported&band).sum()),
                    stricter_compatible_patients=frame.loc[supported&band,"PatientID"].nunique()))
    return rows


def main(output):
    check_frozen_inputs()
    data = estimator.load_inputs()["clones"]
    rows = []
    for db,get_dose in [("SICdb",sic_doses),("MIMIC",mimic_doses)]:
        clones = data[data.database.eq(db)].copy()
        d = get_dose(clones[clones.strategy.eq(estimator.STRATEGY_A)])
        rows.extend(summarize(clones,d,db))
        print(db,"finished",flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(output,index=False)
    print(out[out.hour.eq(6)].to_string(index=False),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    try:
        main(args.output)
    except Exception as e:
        print("Six-hour support audit failed",type(e).__name__,file=sys.stderr)
        raise SystemExit(1)
