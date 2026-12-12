"""Finite-kernel SI units, honest domain flags and native backend parity.

Finite signed-wire grid coverage is checked; no continuum, material-amplitude
or photon-rate approval.
"""
# COVERAGE: observable=absorption_spectra geometry=QW material=GaAs/AlGaAs backend=DENSE-vs-FEAST
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib

import numpy as np
from verify_qw_optics_dense_feast import QW_DENSE, QW_FEAST

FILES = ['represented_absorption_TE.dat','represented_absorption_TM.dat',
         'represented_gain_TE.dat','represented_gain_TM.dat']
ISBT_FILE='represented_absorption_ISBT.dat'
PHOTON_FILES=['reference_photon_emission_transverse.dat',
              'reference_photon_emission_longitudinal.dat',
              'reference_photon_emission_total.dat']


def read_reference_photons(path,geometry,refractive):
    meta=read_metadata(path)
    dimension={'bulk':3,'qw':2,'wire':1}[geometry]
    domain={'bulk':'axial-spherical-proxy','qw':'positive-kx-radial-proxy','wire':'signed-kz-retained'}
    components=['transverse-dipole-sum','longitudinal-dipole','three-dipole-component-sum']
    assert meta['emission_model']=='homogeneous-isotropic-electric-dipole'
    assert float(meta['refractive_index'])==refractive and np.isfinite(refractive) and refractive>0
    assert meta['quantity_units']==f'photons s^-1 eV^-1 cm^-{dimension}'
    assert meta['normalization_geometry']==geometry and meta['represented_domain']==domain[geometry]
    assert meta['dipole_component']==components[PHOTON_FILES.index(path.name)]
    assert meta['rates_evaluated_at']=='transition-energy'
    assert meta['broadening']=='post-rate-pseudo-Voigt'
    assert meta['full_signed_grid_covered']==('true' if geometry=='wire' else 'false')
    for flag in ['interfaces_included','local_field_included','photon_momentum_included',
                 'absolute_material_emission_certified','continuum_emission_certified']:
        assert meta[flag]=='false',flag
    data=np.loadtxt(path,ndmin=2)
    assert data.shape[1]==2 and len(data)>=3 and np.isfinite(data).all()
    assert np.all(np.diff(data[:,0])>0) and np.all(data[:,1]>=0)
    assert np.all(data[data[:,0]<=0,1]==0)
    return data


def validate_reference_photons(work,geometry):
    config=tomllib.loads((work/'input.toml').read_text())
    refractive=config['optics']['refractive_index']
    responses={name:read_reference_photons(work/'output'/name,geometry,refractive) for name in PHOTON_FILES}
    transverse,longitudinal,total=[responses[name] for name in PHOTON_FILES]
    assert np.array_equal(transverse[:,0],total[:,0]) and np.array_equal(longitudinal[:,0],total[:,0])
    scale=np.max(total[:,1]);assert scale>0,'native reference emission signal required'
    assert np.max(abs(total[:,1]-transverse[:,1]-longitudinal[:,1]))/scale<1e-13
    return responses


def read_response(path,geometry):
    metadata={}
    for line in path.read_text().splitlines():
        if line.startswith('# ') and '=' in line:
            k,v=line[2:].split('=',1)
            assert k not in metadata, 'duplicate represented metadata'
            metadata[k]=v
    expected_units={'bulk':'cm^-1','qw':'dimensionless','wire':'cm'}
    expected_domain={'bulk':'axial-spherical-proxy','qw':'positive-kx-radial-proxy','wire':'signed-kz-retained'}
    assert metadata['normalization_scope']=='SI-conversion-of-represented-kernel'
    assert metadata['normalization_geometry']==geometry
    assert metadata['quantity_units']==expected_units[geometry]
    assert metadata['represented_domain']==expected_domain[geometry]
    if geometry=='wire':assert metadata['full_signed_grid_covered']=='true'
    for flag in ['angular_or_signed_domain_certified','absolute_material_response_certified','continuum_optical_response_certified']:
        assert metadata[flag]=='false',flag
    data=np.loadtxt(path,ndmin=2)
    assert data.shape[1]==2 and len(data)>=3 and np.isfinite(data).all()
    assert np.all(np.diff(data[:,0])>0) and np.any(data[:,1]!=0)
    if 'absorption' in path.name:assert np.all(data[:,1]>=0)
    if path.name==ISBT_FILE:
        assert metadata['transition_scope']=='CB-CB-z'
        assert metadata['polarization']=='single-z'
    return data


def read_metadata(path):
    metadata={}
    for line in path.read_text().splitlines():
        if line.startswith('# ') and '=' in line:
            key,value=line[2:].split('=',1)
            key=key.strip();value=value.strip()
            assert key not in metadata, 'duplicate witness metadata'
            metadata[key]=value
    return metadata


def broaden(photon_energy,transition,lo,ga):
    x=photon_energy-transition
    lorentz=(lo/2)/(np.pi*(x*x+(lo/2)**2)) if lo>0 else np.zeros(len(x))
    if ga>0:
        sigma=ga/(2*np.sqrt(2*np.log(2)))
        gaussian=np.exp(-.5*(x/sigma)**2)/(sigma*np.sqrt(2*np.pi))
    else:gaussian=np.zeros(len(x))
    mix=lo/(lo+ga) if lo+ga>0 else .5
    return mix*lorentz+(1-mix)*gaussian


def validate_wire_witness(work,require_isbt=False,require_photons=False):
    """Reconstruct the finite response using SI incident-power normalization."""
    config=tomllib.loads((work/'input.toml').read_text())
    path=work/'output/represented_wire_sweep.dat'
    meta=read_metadata(path)
    assert meta['scope']=='retained-signed-wire-interband-grid'
    assert meta['continuum_optical_response_certified']=='false'
    assert meta['gain_sign']=='positive-net-absorption-negative-amplification'
    nv,nc=int(meta['num_vb']),int(meta['num_cb'])
    assert nv==config['bands']['num_vb'] and nc==config['bands']['num_cb']
    data=np.loadtxt(path,ndmin=2)
    count=2*config['wave_vector']['nsteps']-1
    assert data.shape==(count,3+nv+nc+3*nv*nc) and np.isfinite(data).all()
    data=data[np.argsort(data[:,0])]
    assert np.array_equal(data[:,0],np.arange(1,count+1)), 'missing/duplicate signed point'
    cutoff=config['wave_vector']['max'];dk=2*cutoff/(count-1)
    assert np.max(abs(data[:,1]-np.linspace(-cutoff,cutoff,count)))<1e-14
    weights=np.ones(count);weights[1:-1:2]=4;weights[2:-1:2]=2
    weights*=dk/(6*np.pi)
    assert np.max(abs(data[:,2]-weights))<1e-14*max(weights), 'signed Simpson measure'
    assert np.all(data[:,3+nv+nc:]>=0), 'negative transition magnitude'
    constants={key:float(meta[key]) for key in ['charge_C','epsilon_C_per_V_AA','speed_AA_per_s','hbar_eV_s','boltzmann_eV_per_K']}
    assert all(np.isfinite(v) and v>0 for v in constants.values())
    temperature=float(meta['temperature_K']);fermi=float(meta['fermi_level_eV'])
    assert temperature==config['optics']['temperature'] and np.isfinite(fermi)
    kbt=constants['boltzmann_eV_per_K']*temperature
    def occupation(energy,mu):
        if temperature<1e-30:return float(energy<mu)
        x=(energy-mu)/kbt
        if x>500:return 0.
        if x< -500:return 1.
        return float(1/(1+np.exp(x)))
    mu_e,mu_h=float(meta['mu_e_eV']),float(meta['mu_h_eV'])
    assert np.isfinite([mu_e,mu_h]).all()
    population=work/'output/gain_population_sweep.dat'
    if config['optics'].get('gain_enabled',False):
        pm=read_metadata(population)
        assert mu_e==float(pm['mu_e_eV']) and mu_h==float(pm['mu_h_eV'])
        pop=np.loadtxt(population,ndmin=2)
        assert pop.shape==(count,3+nv+nc)
        assert np.max(abs(pop[:,:3]-data[:,:3]))<1e-14
        assert np.max(abs(pop[:,3:]-data[:,3:3+nv+nc]))<1e-9
    lo=float(meta['linewidth_lorentzian_FWHM_eV']);ga=float(meta['linewidth_gaussian_FWHM_eV'])
    refractive=float(meta['refractive_index'])
    for key,value in [('linewidth_lorentzian',lo),('linewidth_gaussian',ga),('refractive_index',refractive)]:
        assert value==config['optics'][key] and np.isfinite(value)
    for name in FILES:
        if 'gain' in name and not config['optics'].get('gain_enabled',False):continue
        observed=read_response(work/'output'/name,'wire');energy=observed[:,0]
        kernel=np.zeros(len(energy))
        for row in data:
            eigen=row[3:3+nv+nc]
            magnitudes=row[3+nv+nc:].reshape((3,nv,nc),order='F')
            for vb in range(nv):
                for cb in range(nc):
                    transition=eigen[nv+cb]-eigen[vb]
                    if transition<1e-6:continue
                    if 'gain' in name:
                        occ=occupation(eigen[vb],mu_h)-occupation(eigen[nv+cb],mu_e)
                        if abs(occ)<1e-30:continue
                    else:
                        occ=occupation(eigen[vb],fermi)-occupation(eigen[nv+cb],fermi)
                        if occ<1e-30:continue
                    profile=broaden(energy,transition,lo,ga)
                    strength=np.mean(magnitudes[:2,vb,cb]) if 'TE' in name else magnitudes[2,vb,cb]
                    kernel+=row[2]*occ*strength*profile
        # q^2 / joules-per-eV = q with this repository's energy convention.
        prefactor=np.pi*constants['charge_C']/(refractive*constants['speed_AA_per_s']*constants['epsilon_C_per_V_AA']*constants['hbar_eV_s']*energy)*1e-8
        reconstructed=kernel*prefactor
        relative=float(np.max(abs(observed[:,1]-reconstructed))/np.max(abs(reconstructed)))
        assert relative<1e-10,(name,'SI witness reconstruction',relative)
        print(work.name,name,'signed SI reconstruction error',relative,flush=True)
    isbt_path=work/'output/represented_wire_isbt_sweep.dat'
    if require_isbt:assert isbt_path.is_file(),'missing signed ISBT witness'
    if isbt_path.exists():
        imeta=read_metadata(isbt_path)
        assert imeta['scope']=='retained-signed-wire-isbt-grid' and imeta['direction']=='z'
        isbt=np.loadtxt(isbt_path,ndmin=2)
        assert isbt.shape==(count,3+nv+nc+nc*nc) and np.isfinite(isbt).all()
        isbt=isbt[np.argsort(isbt[:,0])]
        assert np.array_equal(isbt[:,:3+nv+nc],data[:,:3+nv+nc]),'ISBT witness context mismatch'
        assert np.all(isbt[:,3+nv+nc:]>=0)
        observed=read_response(work/'output'/ISBT_FILE,'wire');energy=observed[:,0];kernel=np.zeros(len(energy))
        # Injected CB chemical potential is shared with interband gain; otherwise
        # the declared equilibrium Fermi level is used, with no spin multiplier.
        mu=mu_e if config['optics'].get('gain_enabled',False) else fermi
        for row in isbt:
            cb=row[3+nv:3+nv+nc];magnitudes=row[3+nv+nc:].reshape((nc,nc),order='F')
            for initial in range(nc):
                for final in range(initial+1,nc):
                    transition=cb[final]-cb[initial]
                    occ=occupation(cb[initial],mu)-occupation(cb[final],mu)
                    if transition<1e-6 or occ<1e-30:continue
                    kernel+=row[2]*occ*magnitudes[final,initial]*broaden(energy,transition,lo,ga)
        reconstructed=kernel*np.pi*constants['charge_C']/(refractive*constants['speed_AA_per_s']*constants['epsilon_C_per_V_AA']*constants['hbar_eV_s']*energy)*1e-8
        relative=float(np.max(abs(observed[:,1]-reconstructed))/np.max(abs(reconstructed)))
        assert relative<1e-10,('ISBT signed SI reconstruction',relative)
        print(work.name,'ISBT signed SI reconstruction error',relative,flush=True)
    if require_photons:
        observed=validate_reference_photons(work,'wire')
        energy=observed[PHOTON_FILES[0]][:,0];kernels=np.zeros((3,len(energy)))
        injected=config['optics'].get('gain_enabled',False)
        electron_mu=mu_e if injected else fermi;hole_mu=mu_h if injected else fermi
        for row in data:
            eigen=row[3:3+nv+nc]
            magnitudes=row[3+nv+nc:].reshape((3,nv,nc),order='F')
            for vb in range(nv):
                hole=occupation(-eigen[vb],-hole_mu) if temperature>=1e-30 else 1-occupation(eigen[vb],hole_mu)
                for cb in range(nc):
                    transition=eigen[nv+cb]-eigen[vb]
                    occ=occupation(eigen[nv+cb],electron_mu)*hole
                    if transition<1e-6 or occ<1e-30:continue
                    # Eq24 in length gauge, using SI lengths/epsilon/hbar independently.
                    omega=transition/constants['hbar_eV_s']
                    dipole2=constants['charge_C']**2*(1e-10/transition)**2
                    epsilon_si=constants['epsilon_C_per_V_AA']/1e-10
                    hbar_si=constants['hbar_eV_s']*constants['charge_C']
                    c_si=constants['speed_AA_per_s']*1e-10
                    gamma_per_abs2=refractive*omega**3*dipole2/(3*np.pi*epsilon_si*hbar_si*c_si**3)
                    strength=np.array([sum(magnitudes[:2,vb,cb]),magnitudes[2,vb,cb],sum(magnitudes[:,vb,cb])])
                    kernels+=strength[:,None]*(row[2]*occ*gamma_per_abs2*broaden(energy,transition,lo,ga))[None,:]
        kernels*=1e8;kernels[:,energy<=0]=0
        for i,name in enumerate(PHOTON_FILES):
            relative=float(np.max(abs(observed[name][:,1]-kernels[i]))/np.max(abs(kernels[i])))
            assert relative<1e-10,(name,'length gauge photon witness reconstruction',relative)
            print(work.name,name,'photon reconstruction error',relative,flush=True)
    return data


def validate_photon_mutations(work):
    path=work/'output'/PHOTON_FILES[0];body=path.read_text()
    refractive=tomllib.loads((work/'input.toml').read_text())['optics']['refractive_index']
    mutations=[('absolute_material_emission_certified=false','absolute_material_emission_certified=true'),
               ('continuum_emission_certified=false','continuum_emission_certified=true'),
               ('rates_evaluated_at=transition-energy','rates_evaluated_at=plotted-energy'),
               ('quantity_units=photons s^-1 eV^-1 cm^-1','quantity_units=arbitrary'),
               ('dipole_component=transverse-dipole-sum','dipole_component=TE-mean'),
               ('emission_model=homogeneous-isotropic-electric-dipole','emission_model=material-certified')]
    try:
        for old,new in mutations:
            assert old in body;path.write_text(body.replace(old,new))
            try:read_reference_photons(path,'wire',refractive)
            except AssertionError:pass
            else:raise AssertionError('invalid photon model metadata accepted')
        rows=body.splitlines()
        changed=['# refractive_index='+str(refractive*1.01) if line.startswith('# refractive_index=') else line for line in rows]
        path.write_text('\n'.join(changed)+'\n')
        try:read_reference_photons(path,'wire',refractive)
        except AssertionError:pass
        else:raise AssertionError('incorrect photon bath index accepted')
    finally:path.write_text(body)
    print('PASS photon model, index, units, component, rate-energy and certificate mutations rejected',flush=True)


def validate_isbt_mutations(work):
    witness=work/'output/represented_wire_isbt_sweep.dat'
    body=witness.read_text();rows=body.splitlines()
    first=next(i for i,line in enumerate(rows) if not line.startswith('#'))
    changed=rows.copy();fields=changed[first].split();fields[2]=str(float(fields[2])*1.01);changed[first]=' '.join(fields)
    config=tomllib.loads((work/'input.toml').read_text())
    start=3+config['bands']['num_vb']+config['bands']['num_cb']
    magnitudes=[]
    for line in rows:
        if line.startswith('#'):magnitudes.append(line);continue
        fields=line.split()
        for i in range(start,len(fields)):fields[i]=str(float(fields[i])*1.01)
        magnitudes.append(' '.join(fields))
    try:
        for mutation in [rows[:first]+rows[first+1:],changed,magnitudes]:
            witness.write_text('\n'.join(mutation)+'\n')
            try:validate_wire_witness(work,require_isbt=True)
            except AssertionError:pass
            else:raise AssertionError('invalid signed ISBT witness accepted')
    finally:witness.write_text(body)
    print('PASS ISBT missing point, context weight and magnitude mutations rejected',flush=True)


def validate_runs(build,source,root):
    exe=(build/'src/opticalProperties').resolve()
    wire=(source/'tests/regression/configs/wire_gaas_gain_population.toml').read_text()
    bulk=(source/'tests/regression/configs/bulk_gaas_optics.toml').read_text()+'\n[solver]\nmethod="DENSE"\nmode="FULL"\n'
    bulk=bulk.replace('spontaneous = false','spontaneous = true')
    cases=[('bulk','DENSE',bulk),('qw','DENSE',QW_DENSE),('qw','FEAST',QW_FEAST),
           ('wire','DENSE',wire),('wire','FEAST',wire.replace('method = "DENSE"','method = "FEAST"').replace('m0 = 0','m0 = 200'))]
    outputs={}
    env=dict(os.environ,OMP_NUM_THREADS='2',MKL_NUM_THREADS='1',OMP_DYNAMIC='FALSE')
    for geometry,method,config in cases:
        work=root/(geometry+'-'+method);work.mkdir();(work/'input.toml').write_text(config)
        result=subprocess.run([str(exe)],cwd=work,env=env,capture_output=True,text=True,timeout=180)
        (work/'stdout.txt').write_text(result.stdout+result.stderr)
        assert result.returncode==0,result.stdout+result.stderr
        if method=='FEAST':assert 'FEAST' in result.stdout
        names=FILES[:2] if geometry=='bulk' else FILES+[ISBT_FILE]
        outputs[geometry,method]={name:read_response(work/'output'/name,geometry) for name in names}
        outputs[geometry,method].update(validate_reference_photons(work,geometry))
        if geometry=='wire':validate_wire_witness(work,require_isbt=True,require_photons=True)
        print(geometry,method,'PASS units/domain/finite signal',flush=True)
    for geometry in ['qw','wire']:
        for name in FILES+[ISBT_FILE]+PHOTON_FILES:
            a=outputs[geometry,'DENSE'][name];b=outputs[geometry,'FEAST'][name]
            assert np.array_equal(a[:,0],b[:,0])
            # Scale-aware norm for dimensionless and tiny cm line responses.
            relative=float(np.max(abs(a[:,1]-b[:,1]))/np.max(abs(a[:,1])))
            assert relative<1e-6,(geometry,name,relative)
            print(geometry,name,'backend norm error',relative,flush=True)
    original=root/'wire-DENSE/output'/FILES[0]
    body=original.read_text()
    for old,new in [('quantity_units=cm','quantity_units=cm^-1'),('absolute_material_response_certified=false','absolute_material_response_certified=true'),('signed-kz-retained','positive-kz-restricted')]:
        original.write_text(body.replace(old,new))
        try:read_response(original,'wire')
        except AssertionError:pass
        else:raise AssertionError('invalid represented scope accepted')
    original.write_text(body)
    witness=root/'wire-DENSE/output/represented_wire_sweep.dat'
    witness_body=witness.read_text();rows=witness_body.splitlines()
    first=next(i for i,line in enumerate(rows) if not line.startswith('#'))
    mutations=[]
    mutations.append(rows[:first]+rows[first+1:])
    duplicate=rows.copy();duplicate.append(rows[first]);mutations.append(duplicate)
    wrong=rows.copy();fields=wrong[first].split();fields[2]=str(float(fields[2])*1.01);wrong[first]=' '.join(fields);mutations.append(wrong)
    wrong=rows.copy();fields=wrong[first].split();fields[-1]='-1';wrong[first]=' '.join(fields);mutations.append(wrong)
    try:
        for changed in mutations:
            witness.write_text('\n'.join(changed)+'\n')
            try:validate_wire_witness(root/'wire-DENSE')
            except AssertionError:pass
            else:raise AssertionError('invalid signed witness accepted')
    finally:witness.write_text(witness_body)
    validate_isbt_mutations(root/'wire-DENSE')
    validate_photon_mutations(root/'wire-DENSE')
    print('PASS scope and signed witness mutations rejected; material/continuum certification remains false',flush=True)


if __name__=='__main__':
    build,source=[Path(x).resolve() for x in sys.argv[1:3]]
    if len(sys.argv)==4:
        artifact=Path(sys.argv[3]).resolve();artifact.mkdir()
        validate_runs(build,source,artifact)
    else:
        with tempfile.TemporaryDirectory(prefix='represented-optical-response-') as work:
            validate_runs(build,source,Path(work))
