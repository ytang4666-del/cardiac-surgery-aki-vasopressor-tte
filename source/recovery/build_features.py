"""Make result-available renal and lactate covariates at the original model cutoffs."""
import numpy as np
import pandas as pd

HOUR_NS = 3_600_000_000_000
TERMS = ['baseline_scr', 'lactate_last_24h', 'creatinine_last_24h', 'scr_change_24h']


def distinct_specimen_times(frame):
    # At a given collection time, prefer the first available version, then a stable tie rule.
    return (frame.sort_values(['measured', 'available', 'val', 'labevent_id'],
                              ascending=[True, True, False, True])
            .drop_duplicates('measured', keep='first'))


def build_features(hourly, labs):
    keys = ['subject_id','case_id','row_start']
    cutoffs = hourly[keys].drop_duplicates().copy()
    cutoffs['cutoff'] = pd.to_datetime(cutoffs.row_start, unit='s')
    case_key = labs[['subject_id','stay_id','hadm_id','intime']].drop_duplicates()
    assert not case_key.duplicated(['subject_id','stay_id']).any()
    available = labs[labs.available.notna() & labs.measured.notna() & labs.available.ge(labs.measured)].copy()
    index_labs = available[available.lab_hadm_id.eq(available.hadm_id.astype(str))]
    history = {key:distinct_specimen_times(x) for key,x in index_labs.groupby(['subject_id','stay_id','marker'])}
    scr = labs[(labs.marker.eq('creatinine'))&labs.measured.lt(labs.intime)]
    closest = (scr.sort_values(['measured','val','available','labevent_id'], ascending=[False,False,True,True])
               .drop_duplicates(['subject_id','stay_id']).set_index(['subject_id','stay_id']))
    out = []
    for (subject,stay), cut in cutoffs.groupby(['subject_id','case_id']):
        n = len(cut)
        times = cut.cutoff.to_numpy(dtype='datetime64[ns]').astype('int64')
        changes = cut[keys].copy()
        reference = closest.loc[(subject,stay)] if (subject,stay) in closest.index else None
        changes['baseline_scr'] = np.nan
        if reference is not None and pd.notna(reference.available) and reference.available >= reference.measured:
            changes['baseline_scr'] = np.where(times>reference.available.value, reference.val, np.nan)
        for marker in ('creatinine','lactate'):
            group = history.get((subject,stay,marker))
            level, prev, age, span, latest_release, count24 = [np.full(n,np.nan) for _ in range(6)]
            if group is not None:
                measured = group.measured.to_numpy(dtype='datetime64[ns]').astype('int64')
                released = group.available.to_numpy(dtype='datetime64[ns]').astype('int64')
                values = group.val.to_numpy()
                assert np.all(np.diff(measured)>0) and np.all(released>=measured)
                for j,t in enumerate(times):
                    eligible = np.flatnonzero((released<t)&(measured>=t-24*HOUR_NS))
                    count24[j] = len(eligible)
                    if len(eligible):
                        k = eligible[-1]
                        level[j], age[j] = values[k], (t-measured[k])/HOUR_NS
                        latest_release[j] = (t-released[k])/HOUR_NS
                        if len(eligible)>=2:
                            prior = eligible[-2]
                            prev[j], span[j] = values[prior], (measured[k]-measured[prior])/HOUR_NS
            assert (latest_release[~np.isnan(latest_release)]>0).all()
            assert (span[~np.isnan(span)]>0).all()
            changes[f'{marker}_last_24h'] = level
            changes[f'{marker}_age_hours'] = age
            changes[f'{marker}_span_hours'] = span
            changes[f'{marker}_release_lag_hours'] = latest_release
            if marker=='creatinine':
                changes['scr_change_24h'] = level-prev
        out.append(changes)
    result = pd.concat(out,ignore_index=True)
    assert len(result)==len(cutoffs) and not result.duplicated(keys).any()
    return hourly.merge(result,on=keys,validate='many_to_one')


def coverage_table(hourly):
    risk = hourly[hourly.risk_set_included.eq(1)].copy()
    assert {'assignment_hour','model_state'}.issubset(risk.columns)
    columns = ['baseline_scr','creatinine_last_24h','lactate_last_24h','scr_change_24h']
    rows = []

    def summarize(group, level, strategy, state):
        row = {'level':level,'strategy':strategy,'state':state,'rows':len(group),'patients':group.subject_id.nunique()}
        for col in columns:
            row[f'{col}_n'] = int(group[col].notna().sum())
        row['complete_added_covariates_n'] = int(group[TERMS].notna().all(axis=1).sum())
        row['creatinine_last_6h_n'] = int(group.creatinine_age_hours.le(6).sum())
        row['lactate_last_6h_n'] = int(group.lactate_age_hours.le(6).sum())
        row['median_creatinine_age_h'] = group.creatinine_age_hours.median()
        row['median_lactate_age_h'] = group.lactate_age_hours.median()
        row['median_creatinine_pair_interval_h'] = group.creatinine_span_hours.median()
        return row

    t0 = hourly[hourly.row_start.eq(hourly.decision_time)].drop_duplicates('trial_id')
    rows.append(summarize(t0,'decisions','both','T0'))
    for strategy, group in risk.groupby('strategy'):
        rows.append(summarize(group,'risk_rows',strategy,'all'))
        for state, x in group.groupby('model_state'):
            rows.append(summarize(x,'risk_rows',strategy,state))
    return pd.DataFrame(rows)

