import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1] / 'revision'))
import pandas as pd
from run_mimic_audit import check_frozen_inputs, estimator
from run_sicdb_audit import RAW, DAY
from s1_3_canonical_assignment_contract import canonicalize_clones, build_canonical_assignment_panel, standardize_sicdb_clones
check_frozen_inputs()
historical = standardize_sicdb_clones()
cases = pd.read_csv(RAW/'cases.csv.gz', usecols=['CaseID','ICUOffset','TimeOfStay','HospitalDischargeDay','HospitalDischargeType'])
joined = historical.merge(cases, on='CaseID', validate='many_to_one', sort=False)
assert joined.clone_id.equals(historical.clone_id)
start=joined.HospitalDischargeDay*DAY-joined.ICUOffset
end=start+DAY
close=joined.TimeOfStay-joined.ICUOffset
base=canonicalize_clones(historical)
panel=build_canonical_assignment_panel(base)
legacy=end.combine(joined.TimeOfStay,max)
window_death=joined.death_time.notna()
same_day=joined.death_time.ge(start) & joined.death_time.lt(end)
death_compatible=joined.HospitalDischargeType.eq(3130) & same_day
counts=[]
for label, candidate, death in (
 ('correct_origin_with_case_close',end.combine(close,max),joined.death_time),
 ('discharge_date_end_only',end,joined.death_time),
 ('discharge_date_end_and_date_compatible_death',end,joined.death_time.where(death_compatible)),
):
    mapped_discharge=candidate.where(death.isna() & candidate.gt(joined.decision_time) & candidate.le(joined.administrative_end_time)
      & joined.HospitalDischargeType.isin([3129,3131,3132]))
    current=canonicalize_clones(historical.assign(alive_discharge_time=mapped_discharge,death_time=death))
    invariants=['terminal_time','terminal_reason','assignment_stop_time','assignment_status','artificial_censor','common_safety_branch']
    pd.testing.assert_frame_equal(base[invariants],current[invariants])
    pd.testing.assert_frame_equal(panel,build_canonical_assignment_panel(current))
    count=lambda mask: joined.loc[mask,'trial_id'].nunique()
    counts.append(dict(scenario=label,decisions_compared=joined.trial_id.nunique(),clones_compared=len(base),
        panel_rows_compared=len(panel),candidate_discharge_times_changed=count(candidate.ne(legacy)),
        mapped_live_discharge_decisions=count(mapped_discharge.notna()),
        death_candidate_decisions=count(death.notna()),terminal_death_clones=current.terminal_reason.eq('death_competing').sum(),
        terminal_or_assignment_changed_clones=0,changed_assignment_panel_rows=0))
table=pd.DataFrame(counts)
table.to_csv('working/perioperative_second_audit/sicdb_discharge_terminal_crosscheck_20261208.csv',index=False)
print(table.to_string(index=False))
