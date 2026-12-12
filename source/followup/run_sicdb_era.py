"""Supportive SICdb sensitivity using a pooled calendar-era indicator."""

from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from run_additional_effects import ARCHIVE, estimate, initialize, replay, check_frozen_inputs, estimator
from run_sicdb_audit import RAW

HERE = Path(__file__).resolve().parent


def main():
    check_frozen_inputs()
    frozen = estimator.load_inputs()
    data = {key: table[table.database.eq('SICdb')].copy() for key, table in frozen.items()}
    years = pd.read_csv(RAW/'cases.csv.gz',usecols=['CaseID','AdmissionYear'])
    years['era_2020_2021'] = years.AdmissionYear.ge(2020).astype(float)
    patients = data['clones'][['CaseID','PatientID']].drop_duplicates().merge(
        years,on='CaseID',validate='one_to_one')
    assert patients.AdmissionYear.between(2017,2021).all() and patients.era_2020_2021.sum()==50
    data['hourly'] = data['hourly'].merge(years[['CaseID','era_2020_2021']].rename(columns={'CaseID':'case_id'}),
                                        on='case_id',how='left',validate='many_to_one')
    assert data['hourly'].era_2020_2021.notna().all()
    job = (data,['era_2020_2021'],None)
    label = ('SICdb','era_adjusted')
    point = estimate('SICdb',job,verify=True)
    cfg = estimator.AnalysisConfig('calendar_period')
    rng = np.random.default_rng(estimator.PRIMARY_SEED)
    for db in ('MIMIC','SICdb'):
        pool = estimator.subject_list_for_config(frozen,cfg,db)
        draws = [rng.choice(pool,len(pool),replace=True) for _ in range(1000)]
    old = pd.read_csv(ARCHIVE).query("database=='SICdb'").set_index('attempt_id').sort_index()
    np.testing.assert_array_equal(old.sampled_distinct_patients,[len(set(x)) for x in draws])
    with ProcessPoolExecutor(max_workers=3,initializer=initialize,initargs=({label:job},)) as workers:
        jobs = [workers.submit(replay,label,i+1,draws[i:i+25]) for i in range(0,1000,25)]
        rows = [row for job in as_completed(jobs) for row in job.result()[1]]
    values = pd.DataFrame(rows).sort_values('attempt')
    np.testing.assert_array_equal(values.attempt,np.arange(1,1001))
    values['paired_RD_change'] = values.RD - values.attempt.map(old.RD)
    valid = values[values.valid.eq(1)]
    point.update(patients=81,decisions=228,valid=len(valid),failed=len(values)-len(valid),
                 RD_vs_V10=point['RD']-(-.15728494830300777))
    for metric in ('RD','RR','paired_RD_change'):
        point[metric+'_lower'], point[metric+'_upper'] = valid[metric].quantile([.025,.975])
    values.to_csv(HERE/'sicdb_era_bootstrap_aggregate.csv',index=False)
    summary = pd.DataFrame([point])
    summary.to_csv(HERE/'sicdb_era_intervals_aggregate.csv',index=False)
    print(summary.to_string(index=False),flush=True)


if __name__=='__main__':
    main()
