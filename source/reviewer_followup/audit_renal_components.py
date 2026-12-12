"""Partition the frozen weighted first-renal-event CIF. Export four aggregate rows."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
if HERE.parent.name == 'source':
    sys.path.insert(0,str(HERE.parent/'revision'))
else:
    sys.path.insert(0,str(HERE.parents[1]/'perioperative_revision_data_audit'))
from run_mimic_audit import estimator, check_frozen_inputs, SIC_PROJECT

def main(output):
    check_frozen_inputs()
    inputs=estimator.load_inputs()
    _,_,segments,*_=estimator.run_point_analysis(inputs,estimator.AnalysisConfig('component_audit'))
    sic=pd.read_csv(SIC_PROJECT/'outputs/phaseS1_2_outcome_assignment_repair/S12_05_clone_level_dataset.csv',
                    usecols=['clone_id','first_stage2plus_time_7d_full','first_rrt_time_7d_full'])
    clones=inputs['clones'].merge(sic,on='clone_id',how='left',validate='one_to_one')
    renal=segments.loc[segments.event_cause.eq('renal')].merge(
        clones,on=['database','strategy','clone_id','trial_id'],validate='one_to_one',suffixes=('','_orig'))
    crrt=renal.mimic_first_new_crrt_time_7d_common.where(renal.database.eq('MIMIC'),renal.first_rrt_time_7d_full)
    scr=renal.mimic_first_stage2plus_time_7d.where(renal.database.eq('MIMIC'),renal.first_stage2plus_time_7d_full)
    same_rrt=np.isclose(renal.renal_event_time,crrt,atol=1e-5,rtol=0)
    same_scr=np.isclose(renal.renal_event_time,scr,atol=1e-5,rtol=0)
    assert np.all(same_rrt | same_scr)
    renal['component']=np.select([same_rrt & same_scr,same_rrt],['tied','CRRT'],default='creatinine')
    rows=[]
    for (db,arm),g in renal.groupby(['database','strategy']):
        total,curve=estimator.weighted_aj(segments[segments.database.eq(db)],arm,168)
        cif={'creatinine':0.,'CRRT':0.,'tied':0.}
        survival=1.
        for q in curve.itertuples(index=False):
            if q.time_hours==0:
                continue
            if q.risk_weight>0 and q.renal_event_weight>0:
                weights=g.loc[np.isclose(g.end,q.time_hours)].groupby('component').weight.sum()
                np.testing.assert_allclose(weights.sum(),q.renal_event_weight,atol=1e-10,rtol=0)
                for key in cif:
                    cif[key]+=survival*weights.get(key,0.)/q.risk_weight
            survival=q.survival
        np.testing.assert_allclose(sum(cif.values()),total,atol=1e-10,rtol=0)
        rows.append(dict(database=db,strategy=arm,day7_composite=total,**cif))
    pd.DataFrame(rows).to_csv(output,index=False)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    try:
        main(args.output)
    except Exception as exc:
        print('Renal component audit failed',type(exc).__name__,file=sys.stderr)
        raise SystemExit(1)
