"""Fixed-position point contrast only; no end-region Majorana gate or density conversion."""
from pathlib import Path
import argparse
import json
import math
from run_full_wire_ldos_job import digest, parse_point, probe_contacts, atomic_json


def contrast(values):
    if len(values) != 3 or not all(math.isfinite(x) and x >= 0 for x in values):
        raise ValueError('three finite nonnegative point traces required')
    edge = min(values[0], values[2])
    if edge <= 0:
        raise ValueError('positive lateral traces required for ratio')
    value = values[1]/edge
    if not math.isfinite(value):
        raise ValueError('nonfinite probe contrast')
    return value


def refinement_estimate(samples):
    """Empirical C(h)=C0+a*h**p fit; never a convergence certificate."""
    if len(samples) < 3:
        return dict(available=False, reason='three meshes required')
    coarse, middle, fine = samples[-3:]
    if not (middle['sites']+1 == 2*(coarse['sites']+1)
            and fine['sites']+1 == 2*(middle['sites']+1)):
        return dict(available=False, reason='successive pitch halving required')
    c, m, f = (sample['point_contrast'] for sample in (coarse, middle, fine))
    d0, d1 = m-c, f-m
    if d0 == 0 or d1 == 0 or (d0 > 0) != (d1 > 0) or abs(d0) <= abs(d1):
        return dict(available=False, reason='nonzero monotone shrinking differences required')
    ratio = abs(d0)/abs(d1)
    if not math.isfinite(ratio):
        return dict(available=False, reason='nonfinite refinement ratio')
    order = math.log2(ratio)
    correction = d1/(ratio-1.)
    extrapolated = f+correction
    if not math.isfinite(extrapolated) or extrapolated <= 0 or f <= 0:
        return dict(available=False, reason='positive finite contrast estimate required')
    return dict(available=True, observed_order=order, extrapolated_point_contrast=extrapolated,
                relative_fine_correction=abs(correction)/abs(f),
                assumption='single leading power of pitch; empirical three-mesh fit only')


def compare_jobs(directories):
    common = None
    positions = None
    samples = {}
    keys = ('executable_sha256', 'config_sha256', 'length_A', 'alpha_eVA', 'energy_eV', 'eta_eV', 'boundary', 'threads')
    for directory in directories:
        root = Path(directory)
        state = json.loads((root/'job.json').read_text())
        plan = state['plan']
        identity = {key: plan[key] for key in keys}
        if common is not None and common != identity:
            raise ValueError('jobs use different physical/numerical inputs')
        common = identity
        completed = [p['result']['sites'] for p in state['points']]
        if completed != plan['sites'][:len(completed)]:
            raise ValueError('inconsistent completed mesh sequence')
        for point in state['points']:
            result = point['result']; n = result['sites']
            payload = root/point['directory']/'point.dat'
            if digest(payload) != point['payload_sha256']:
                raise ValueError('point payload changed')
            parsed = parse_point(payload,n,plan['length_A'],plan['alpha_eVA'],plan['energy_eV'],plan['eta_eV'],
                                 probe_contacts(n,plan.get('probe_fractions')))
            if parsed != result:
                raise ValueError('point metadata changed')
            if positions is not None and not all(math.isclose(x,y,rel_tol=1e-13,abs_tol=1e-13)
                                                for x,y in zip(positions,result['positions_A'])):
                raise ValueError('physical probe positions differ across meshes')
            positions = result['positions_A']
            if n in samples:
                raise ValueError('duplicate mesh; select one provenance per mesh')
            samples[n] = dict(sites=n,pitch_A=result['pitch_A'],
                              point_contrast=contrast(result['electron_trace_per_eV']))
    if not samples:
        raise ValueError('no completed points')
    ordered = [samples[n] for n in sorted(samples)]
    for previous,current in zip(ordered,ordered[1:]):
        scale = max(abs(previous['point_contrast']),abs(current['point_contrast']))
        current['relative_change'] = abs(current['point_contrast']-previous['point_contrast'])/scale if scale else 0.
    return dict(inputs=common,positions_A=positions,samples=ordered,
                observable='same-position point LDOS contrast; not end-region average',
                refinement_estimate=refinement_estimate(ordered),
                convergence_established=False,Majorana_acceptance=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',nargs='+',required=True)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    atomic_json(args.output,compare_jobs(args.jobs))
