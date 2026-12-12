"""Joint preoperative-reference and 72-hour horizon sensitivity in both sources."""

from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from run_additional_effects import estimate, initialize, replay

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'second_audit'))
from verify_findings import timing_trials
from run_mimic_audit import check_frozen_inputs, estimator, restrict_inputs
from run_observation_components import sicdb_labs
from run_competing_risk_intervals import ARCHIVE


def main():
    check_frozen_inputs()
    inputs = estimator.load_inputs()
    timing = timing_trials()
    source = sicdb_labs()
    sic = inputs['clones'].query("database=='SICdb'")
    case_set = set(source.loc[source.reference_preoperatively_verified, 'CaseID'])
    subsets = {'MIMIC': set(timing.loc[timing.prior_days.lt(0), 'trial_id']),
               'SICdb': set(sic.loc[sic.CaseID.isin(case_set), 'trial_id'])}
    assert {name:len(rows) for name, rows in subsets.items()} == {'MIMIC':1428,'SICdb':226}
    rng = np.random.default_rng(estimator.PRIMARY_SEED)
    archive = pd.read_csv(ARCHIVE).set_index(['database','attempt_id'])
    jobs, sample_sets, points, archived_rd = {}, {}, {}, {}
    for database in ('MIMIC','SICdb'):
        code = (database,'strict_reference_72h')
        full = {key: frame[frame.database.eq(database)].copy() for key,frame in inputs.items()}
        sub = restrict_inputs(full,subsets[database])
        job = (sub,[],None)
        point = estimate(database,job,verify=True,horizon=72)
        point.update(database=database,patients=sub['clones'].PatientID.nunique(),decisions=len(subsets[database]))
        jobs[code],points[code] = job,point
        config = estimator.AnalysisConfig('reference',database=database)
        subjects = estimator.subject_list_for_config(full,config,database)
        draws = [rng.choice(subjects,len(subjects),replace=True) for _ in range(1000)]
        np.testing.assert_array_equal(archive.loc[database].sampled_distinct_patients, [len(set(x)) for x in draws])
        sample_sets[code] = draws
        with np.load(HERE.parent / 'revision' / f'{database}_competing_risk_bootstrap_aggregate.npz') as ar:
            archived_rd[code] = ar['claims'][:,2,np.where(ar['hours']==72)[0][0],0].copy()
        original = estimate(database,(full,[],None),pd.Series(draws[0]).value_counts(),verify=True,horizon=72)
        np.testing.assert_allclose(original['RD'],archived_rd[code][0],atol=1e-9,rtol=0)
    print('Source-verified subset counts and 72-hour V10 draw confirmed',flush=True)
    output = {key:[] for key in jobs}
    with ProcessPoolExecutor(max_workers=5,initializer=initialize,initargs=(jobs,)) as pool:
        futures = [pool.submit(replay,key,i+1,samples[i:i+25],72) for key,samples in sample_sets.items()
                   for i in range(0,1000,25)]
        for i,task in enumerate(as_completed(futures),1):
            key, rows = task.result()
            output[key].extend(rows)
            if i%20==0:
                print(sum(map(len,output.values())), 'of 2000 common-horizon draws',flush=True)
    summaries, all_draws = [], []
    for key,rows in output.items():
        table = pd.DataFrame(rows).sort_values('attempt').assign(database=key[0])
        np.testing.assert_array_equal(table.attempt,np.arange(1,1001))
        table['paired_RD_change'] = table.RD - archived_rd[key]
        valid = table[table.valid.eq(1)]
        result = dict(points[key],valid=len(valid),failed=1000-len(valid))
        for metric in ('RD','RR','paired_RD_change'):
            result[metric+'_lower'], result[metric+'_upper'] = valid[metric].quantile([.025,.975])
        summaries.append(result)
        all_draws.append(table)
    pd.concat(all_draws,ignore_index=True).to_csv(HERE/'common_horizon_bootstrap_aggregate.csv',index=False)
    summary = pd.DataFrame(summaries)
    summary.to_csv(HERE/'common_horizon_intervals_aggregate.csv',index=False)
    print(summary.to_string(index=False),flush=True)


if __name__=='__main__':
    main()
