"""Sampled full-Nambu regional LDOS diagnostic; never Majorana acceptance."""
from pathlib import Path
import argparse
import math
from run_full_wire_ldos_job import atomic_json, digest


def diagnose(path, window):
    path=Path(path)
    text=path.read_text()
    if not math.isfinite(window) or window<=0:
        raise ValueError('positive finite diagnostic window required')
    for marker in ('nodal Dirichlet FD2','full_Nambu_trace_per_eV','arithmetic means per cell; no length/volume division'):
        if marker not in text:raise ValueError('missing regional trace scope')
    rows=[list(map(float,line.split())) for line in text.splitlines() if line.strip() and not line.startswith('#')]
    if not rows or any(not all(math.isfinite(x) for x in row) for row in rows):
        raise ValueError('nonfinite or missing spectrum')
    if len(rows[0])!=6:raise ValueError('invalid geometry row')
    n,length,pitch,alpha,eta,ne=rows[0]
    if n!=int(n) or n<1 or ne!=int(ne) or ne<1 or length<=0 or eta<=0 or alpha<0:
        raise ValueError('invalid geometry/energy count')
    n,ne=int(n),int(ne)
    if len(rows)!=ne+5 or not math.isclose(pitch,length/(n+1),rel_tol=1e-13):
        raise ValueError('inconsistent geometry/grid size')
    bounds=[]
    for row in rows[1:4]:
        if len(row)!=5:raise ValueError('invalid region row')
        first,last,x0,x1,count=row
        if first!=int(first) or last!=int(last) or not 1<=first<=last<=n or count!=last-first+1:
            raise ValueError('invalid region interval')
        if not (math.isclose(x0,first*pitch,rel_tol=1e-13) and math.isclose(x1,last*pitch,rel_tol=1e-13)):
            raise ValueError('region positions disagree')
        bounds.append([int(first),int(last)])
    spectrum=rows[4:-1]
    if any(len(row)!=4 or min(row[1:])<0 for row in spectrum):raise ValueError('invalid trace row')
    if len(rows[-1])!=1 or not 0<=rows[-1][0]<=1e-10:raise ValueError('invalid inverse residual')
    by_energy={row[0]:row[1:] for row in spectrum}
    if len(by_energy)!=ne or not all(e in by_energy for e in (-window,0.,window)):
        raise ValueError('unique actual samples at zero and window endpoints required')
    selected=sorted(e for e in by_energy if abs(e)<=window)
    left,center,right=by_energy[0.]
    denominator=min(left,right)
    zero_ratio=center/denominator if denominator>0 else None
    window_ratio=max(by_energy[e][1] for e in selected)/denominator if denominator>0 else None
    if any(x is not None and not math.isfinite(x) for x in (zero_ratio,window_ratio)):
        raise ValueError('nonfinite regional ratio')
    edge=max(1,n//20);width=max(1,n//40);first=max(1,max(1,(n+1)//2)-width//2)
    legacy=bounds==[[1,edge],[first,min(n,first+width-1)],[n-edge+1,n]]
    failed=(denominator<=0 or zero_ratio>=1e-4 or window_ratio>=1e-4) if legacy else None
    return dict(source_sha256=digest(path),sites=n,length_A=length,pitch_A=pitch,alpha_eVA=alpha,eta_eV=eta,
                bounds=bounds,diagnostic_window_eV=window,energies_in_window=selected,
                maximum_sample_spacing_eV=max(b-a for a,b in zip(selected,selected[1:])),
                zero_energy_center_min_end_ratio=zero_ratio,sampled_window_center_min_end_ratio=window_ratio,
                legacy_discrete_regions_match=legacy,sampled_legacy_LDOS_necessary_condition_failed=failed,
                continuous_gap_verified=False,Majorana_acceptance=False,
                scope='experimental discrete diagnostic; no physical model adoption or continuous-gap certificate')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--spectrum',required=True);p.add_argument('--window',required=True,type=float)
    p.add_argument('--output',required=True,type=Path)
    args=p.parse_args();atomic_json(args.output,diagnose(args.spectrum,args.window))
