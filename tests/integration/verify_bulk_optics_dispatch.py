#!/usr/bin/env python3
"""Bulk optics honors DENSE modes/windows and rejects incomplete manifolds."""
import os
from contextlib import nullcontext
import subprocess
import sys
import tempfile
from pathlib import Path

from verify_qw_optics_dense_feast import _load_spectrum,_compare_spectrum


def main():
    build,source=map(Path,sys.argv[1:3]);exe=(build/'src/opticalProperties').resolve()
    body=(source/'tests/regression/configs/bulk_gaas_optics.toml').read_text()
    def config(mode,window='',method='DENSE'):
        return body+f'\n[solver]\nmethod = "{method}"\nmode = "{mode}"\n'+window
    env=os.environ.copy();env.update(MKL_NUM_THREADS='1',OMP_DYNAMIC='FALSE')
    # An optional evidence directory retains the same tested physical runs.
    evidence=Path(sys.argv[3]).resolve() if len(sys.argv)>3 else None
    if evidence is not None:evidence.mkdir(parents=True,exist_ok=True)
    with (nullcontext(evidence) if evidence else tempfile.TemporaryDirectory(prefix='bulk_optics_dispatch_')) as directory:
        root=Path(directory)
        def run(label,cfg,threads=2):
            work=root/label;work.mkdir();(work/'input.toml').write_text(cfg)
            current=dict(env,OMP_NUM_THREADS=str(threads))
            result=subprocess.run([str(exe)],cwd=work,env=current,capture_output=True,text=True,timeout=30)
            (work/'stdout.txt').write_text(result.stdout)
            (work/'stderr.txt').write_text(result.stderr)
            (work/'exit-code.txt').write_text(str(result.returncode)+'\n')
            return result,work/'output'
        # Regression first: the prior hardcoded INDEX route ignores this window.
        result,output=run('partial',config('ENERGY','emin = -0.2\nemax = 0.2\n'))
        assert result.returncode!=0, 'partial bulk ENERGY window silently replaced by full-spectrum INDEX'
        assert 'bulk optics k-sweep eigenpair certification failed' in result.stdout+result.stderr
        assert not (output/'absorption_TE.dat').exists(), 'uncertified bulk request published spectra'
        results={}
        for mode,window in [('FULL',''),('INDEX',''),('ENERGY','emin = -20.0\nemax = 20.0\n'),('ENERGY_AUTO','')]:
            requested=mode.replace('_AUTO','')
            result,output=run(mode,config(requested,window))
            assert result.returncode==0,result.stdout+result.stderr
            assert f'Bulk optics eigensolver: dense LAPACK mode={requested}' in result.stdout,'requested mode not proved'
            results[mode]=output
        result,serial=run('serial',config('FULL'),threads=1)
        assert result.returncode==0,result.stdout+result.stderr
        for output in list(results.values())+[serial]:
            for name in ('absorption_TE.dat','absorption_TM.dat'):
                left=_load_spectrum(results['FULL']/name);right=_load_spectrum(output/name)
                assert left is not None and right is not None,'missing spectrum '+name
                ok,error=_compare_spectrum(name,left,right);assert ok,f'{name}: {error}'
        result,output=run('FEAST',config('FULL',method='FEAST'))
        assert result.returncode!=0 and 'not supported for bulk' in result.stdout+result.stderr
        assert not (output/'absorption_TE.dat').exists()
    print('PASS: bulk optical DENSE FULL/INDEX/ENERGY, fixed auto/wide windows, OMP1/2 parity, partial/FEAST rejections')


if __name__=='__main__':main()
