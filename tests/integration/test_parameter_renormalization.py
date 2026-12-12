"""Numerical rejection only; no physical parameter/model calibration approval."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def validate(executable):
    env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    with tempfile.TemporaryDirectory(prefix='parameter-renormalization-') as directory:
        for material in ['GaAs','InAs','InSb','GaSb','HgTe','CdTe']:
            modes=['default','force'] if material in ['GaAs','InAs','InSb','GaSb'] else ['default']
            for mode in modes:
                result=subprocess.run([str(executable),material,mode],cwd=directory,env=env,capture_output=True,text=True,timeout=15)
                assert result.returncode==0,(material,mode,result.stdout,result.stderr)
                assert 'PARAMETERS_FINITE' in result.stdout,(material,mode)
        result=subprocess.run([str(executable),'CdTe','force'],cwd=directory,env=env,capture_output=True,text=True,timeout=15)
        assert result.returncode!=0,'negative derived Kane energy accepted'
        message=result.stdout+result.stderr
        assert 'CdTe' in message and 'renormalization' in message and 'negative Kane energy' in message,message
        assert 'PARAMETERS_FINITE' not in result.stdout
    print('PASS finite existing parameter paths and contextual negative-Kane-energy rejection')


if __name__=='__main__':validate(Path(sys.argv[1]).resolve())
