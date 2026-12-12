#!/usr/bin/env python3
"""Wire signed-sweep populations, explicit units and real backend parity.

Finite retained-state density evidence; absolute optical normalization and
continuum convergence are outside this check.
"""
import os
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path

from verify_qw_gain_populations import verify_population_sweep
from verify_qw_optics_dense_feast import SPECTRA_FILES, _load_spectrum, _compare_spectrum


def run(exe, directory, config, env):
    directory.mkdir()
    (directory/'input.toml').write_text(config)
    result=subprocess.run([str(exe)],cwd=directory,env=env,capture_output=True,text=True,timeout=120)
    (directory/'stdout.txt').write_text(result.stdout+result.stderr)
    return result


def main():
    build,source=map(Path,sys.argv[1:3])
    exe=(build/'src/opticalProperties').resolve()
    body=(source/'tests/regression/configs/wire_gaas_gain_population.toml').read_text()
    expected=tomllib.loads(body)
    env=os.environ.copy();env.update(OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',OMP_DYNAMIC='FALSE')
    with tempfile.TemporaryDirectory(prefix='wire_gain_populations_') as directory:
        root=Path(directory); outputs={}
        for method,backend in (('DENSE','dense LAPACK'),('FEAST','FEAST')):
            cfg=body.replace('method = "DENSE"',f'method = "{method}"')
            if method=='FEAST': cfg=cfg.replace('m0 = 0','m0 = 200')
            work=root/method
            result=run(exe,work,cfg,env)
            assert result.returncode==0, result.stdout+result.stderr
            assert f'Wire optical certified backend={backend} returned=200' in result.stdout, 'backend dispatch not proved'
            output=work/'output';outputs[method]=output
            evidence=verify_population_sweep(output/'gain_population_sweep.dat',geometry='wire')
            assert evidence['target_cm1']==expected['optics']['gain_line_density']
            assert evidence['temperature_K']==expected['optics']['temperature']
            assert evidence['num_vb']==expected['bands']['num_vb'] and evidence['num_cb']==expected['bands']['num_cb']
            assert evidence['k_points']==2*expected['wave_vector']['nsteps']-1
            assert abs(evidence['kmax_Angstrom_inv']-expected['wave_vector']['max'])<1e-14
            for name in ('gain_TE.dat','gain_TM.dat'):
                header=(output/name).read_text()
                assert 'Line carrier density' in header and 'cm^-2' not in header
            print(method, evidence)
        for name in SPECTRA_FILES:
            dense=_load_spectrum(outputs['DENSE']/name);feast=_load_spectrum(outputs['FEAST']/name)
            assert dense is not None and feast is not None, 'missing '+name
            ok,error=_compare_spectrum(name,dense,feast)
            assert ok, f'{name}: parity error {error}'
        cases={
            'missing':(body.replace('gain_line_density = 1.0e6',''),'explicit gain_line_density'),
            'negative':(body.replace('gain_line_density = 1.0e6','gain_line_density = -1.0'),'gain_line_density must be >= 0'),
            'nonfinite':(body.replace('gain_line_density = 1.0e6','gain_line_density = nan'),'numeric controls must be finite'),
            'capacity':(body.replace('gain_line_density = 1.0e6','gain_line_density = 1.0e9'),'retained k-space state capacity'),
        }
        for label,(cfg,message) in cases.items():
            work=root/label;result=run(exe,work,cfg,env)
            assert result.returncode!=0 and message in result.stdout+result.stderr, label+': '+result.stdout+result.stderr
            assert not (work/'output/gain_TE.dat').exists(), label+': rejected request published gain'
    print('PASS: wire full-signed populations, seven-channel parity, native dispatch and four CLI rejections')


if __name__=='__main__': main()
