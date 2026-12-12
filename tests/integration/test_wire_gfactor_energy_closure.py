"""Corrected Gamma model replaces old output; unsupported finite-k fails cleanly.
The original non-eigenstate-partner rejection remains in the unit regression.
"""
from pathlib import Path
import os, subprocess, sys, tempfile
exe=Path(sys.argv[1]).resolve();config=Path(sys.argv[2]).resolve()
with tempfile.TemporaryDirectory(prefix='wire_gfactor_energy_') as tmp:
    work=Path(tmp);(work/'input.toml').write_bytes(config.read_bytes());(work/'output').mkdir()
    (work/'output/gfactor.dat').write_text('STALE-CERTIFIED-RESULT\n')
    (work/'output/gfactor_certificate.dat').write_text('status=certified\nSTALE-CERTIFICATE\n')
    res=subprocess.run([str(exe)],cwd=work,env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1'),capture_output=True,text=True,timeout=45)
    assert res.returncode==0,(res.stdout,res.stderr)
    cert=(work/'output/gfactor_certificate.dat').read_text()
    assert cert.startswith('status=certified\n') and 'STALE-CERTIFICATE' not in cert,cert
    assert 'STALE-CERTIFIED-RESULT' not in (work/'output/gfactor.dat').read_text()
    fields={k.strip():v.strip() for line in cert.splitlines() if '=' in line for k,v in [line.split('=',1)]}
    assert fields.get('g_component_definition')=='spin-projection-coefficient','missing coefficient definition'
    assert fields.get('g_splitting_definition')=='linear-response-eigenvalue-gap','missing splitting definition'
    for axis in 'xyz':
        assert float(fields[f'g_splitting_{axis}'])>=0.0
        assert float(fields[f'projected_spin_radius_{axis}'])>0.0
    gz=float(fields['g_z']);split=float(fields['g_splitting_z']);spin=float(fields['projected_spin_radius_z'])
    assert abs(split-abs(gz)*spin)<1e-10,'axial response and spin are inconsistent'
    assert 0.9<spin<1.0 and abs(split-abs(gz))>1e-6,'mixed CB doublet should distinguish coefficient and gap'
    assert len((work/'output/gfactor.dat').read_text().split())==3,'legacy output shape changed'
    text=config.read_text().replace('mode = "k0"','mode = "kz"')
    assert text!=config.read_text()
    (work/'input.toml').write_text(text)
    (work/'output/gfactor.dat').write_text('STALE-CERTIFIED-RESULT\n')
    res=subprocess.run([str(exe)],cwd=work,env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1'),capture_output=True,text=True,timeout=45)
    assert res.returncode!=0 and 'missing field model' in res.stdout+res.stderr,(res.stdout,res.stderr)
    cert=(work/'output/gfactor_certificate.dat').read_text()
    assert cert.startswith('status=expected-rejection\n') and 'STALE-CERTIFICATE' not in cert,cert
    assert not (work/'output/gfactor.dat').exists(),'rejected calculation left stale certified g-factor output'
    print('PASS: fresh Gamma output and finite-k rejection with stale output removed')
