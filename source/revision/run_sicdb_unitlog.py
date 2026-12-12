"""Check availability of SICdb transfers and linked premorbid variables."""
import pandas as pd
from run_mimic_audit import HERE, check_frozen_inputs, estimator
from run_sicdb_audit import RAW


def main():
    check_frozen_inputs()
    clones=estimator.load_inputs()['clones']
    trials=clones[clones.database.eq('SICdb')&clones.strategy.eq(estimator.STRATEGY_A)]
    cases=pd.read_csv(RAW/'cases.csv.gz',usecols=['CaseID','ICUOffset','TimeOfStay','DischargeUnit'])
    trials=trials.merge(cases,on='CaseID',validate='many_to_one')
    u=pd.read_csv(RAW/'unitlog.csv.gz',usecols=['CaseID','Offset','HospitalUnit','LogState'])
    u=u[u.CaseID.isin(trials.CaseID)]
    u=u.merge(cases,on='CaseID',validate='many_to_one')
    u['relative']=u.Offset-u.ICUOffset
    stats=[]
    variables={
      'unitlog_entry_for_case':u.CaseID.notna(),
      'unitlog_entry_after_first_ICU_transfer':u.relative.gt(0),
      'unitlog_has_exact_case_close_record':u.Offset.eq(u.TimeOfStay),
      'unitlog_entry_under_case_discharge_unit_code':u.HospitalUnit.eq(u.DischargeUnit),
    }
    for label,flag in variables.items():
        group=trials[trials.CaseID.isin(u.loc[flag,'CaseID'])]
        stats.append(dict(check=label,patients=group.PatientID.nunique(),decisions=group.trial_id.nunique()))
    out=pd.DataFrame(stats)
    out.to_csv(HERE/'sicdb_unitlog_aggregate.csv',index=False)
    print(out.to_string(index=False),flush=True)

    references=pd.read_csv(RAW/'d_references.csv.gz',usecols=['ReferenceGlobalID','ReferenceName','ReferenceValue'])
    fields=['PreconditionDiabetes','PreconditionArtHypertension','PreconditionRenalDysfunction']
    code=references[references.ReferenceName.isin(fields)]
    linked=pd.read_csv(RAW/'data_ref.csv.gz',usecols=['CaseID','FieldID','RefID'])
    linked=linked[linked.CaseID.isin(trials.CaseID)]
    merged=linked.merge(code,left_on='RefID',right_on='ReferenceGlobalID')
    rows=[]
    for field in fields:
        g=merged[merged.ReferenceName.eq(field)]
        if g.empty:
            rows.append(dict(field=field,cases=0,source_value='unmapped_by_reference_name'))
        else:
            for label, grp in g.groupby('ReferenceValue'):
                rows.append(dict(field=field,cases=grp.CaseID.nunique(),source_value=label))
    pd.DataFrame(rows).to_csv(HERE/'sicdb_linked_comorbidity_coverage_aggregate.csv',index=False)


if __name__=='__main__':
    main()
