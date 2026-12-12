"""Portable, local-only replay entry point for credentialed readers with V10 inputs."""
import argparse
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
import pandas as pd

INPUT_HASHES = {
    'S13_16_clone_outcome_dataset.csv':'ddd64695a363c79c2db0e50b5d534d3c38748c08cba313fcf66a155b473b5734',
    'S13_03_canonical_assignment_panel_mimic.csv':'cf4fc346de9d81fbc721832a890e4f98b8bb07c3b40dea6329e72fef5ad5f22d',
    'S13_04_canonical_assignment_panel_sicdb.csv':'2e90b385aabdaf6101b75b65203d5d32f2b22807493f90dda34970d28548c99c',
    'S14r3_01_dynamic_covariate_panel.csv':'003fb3f4dba910ac8f485d4e4227c6ea13bfa1e180de2caa4df675f55a2a9f7f',
    'S14r3_02_censor_model_risk_set.csv':'68e23ccfcf95e15d6939b35e77d6b64c2c00d4ea6baf81f3dbacea46490bb7f8',
    'S14r3_13_final_applied_weight_by_clone.csv':'840e09e9c3c408bbe8003b7aa12405d8980e2c2b8fa337cae10e7e0ed9b43a71',
}


def digest(path):
    with path.open('rb') as f:
        h=sha256()
        for block in iter(lambda:f.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--estimator-dir',type=Path,required=True)
    parser.add_argument('--terminal-dir',type=Path,required=True)
    parser.add_argument('--weights-dir',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--draws',type=int,default=0,choices=range(0,1001),metavar='0–1000')
    args=parser.parse_args()
    output = args.output_dir.resolve()
    if output.is_relative_to(Path(__file__).resolve().parent):
        parser.error('choose an output directory outside the source tree')
    sys.path.insert(0,str(args.estimator_dir.resolve(strict=True)))
    import s2_frozen_effect_estimation as source

    for name,valid_hash in INPUT_HASHES.items():
        folder=args.terminal_dir if name.startswith('S13') else args.weights_dir
        if digest(folder/name)!=valid_hash:
            raise ValueError('V10 input hash mismatch: '+name)
    if not (args.weights_dir / 'S14r3_16_empirical_lagged_neq_positivity.csv').is_file():
        parser.error('the frozen weights directory must also contain S14r3_16_empirical_lagged_neq_positivity.csv')
    source.S13_OUT=args.terminal_dir.resolve()
    source.S14_OUT=args.weights_dir.resolve()
    inputs=source.load_inputs()
    config=source.AnalysisConfig('V10')
    estimates,_,_,_,_=source.run_point_analysis(inputs,config)
    check=estimates.set_index('database').risk_difference
    np.testing.assert_allclose(check.loc[['MIMIC','SICdb']],[-.08112291049700973,-.15728494830300777],
                               rtol=0,atol=1e-10)
    output.mkdir(parents=False,exist_ok=False)
    estimates.to_csv(output/'point_estimates.csv',index=False)
    print('PASS: frozen V10 point estimates for both databases.',flush=True)
    if args.draws:
        config=replace(config,bootstrap_target=args.draws,max_attempts=args.draws+500)
        reps,failures=source.bootstrap_analysis(inputs,config)
        reps.to_csv(output/'bootstrap_aggregate.csv',index=False)
        counts=reps.groupby('database').valid.sum()
        assert counts.eq(args.draws).all()
        print('Valid draws per database:',counts.to_dict(),'total failures:',len(failures),flush=True)


if __name__=='__main__':
    main()
