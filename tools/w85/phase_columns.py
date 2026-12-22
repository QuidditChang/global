#!/usr/bin/env python3
"""Reintegrate real W85 columns, keeping Stokes and thermal stages separate.

Only needs NumPy. All terms are nondimensional radial integral per unit area.
The in-solver GP residuals in W85_PHASE_CHECK are the global closure check.
This script estimates spatial underresolution, not a replacement heat ledger.
"""
import argparse
import csv
import math
from functools import lru_cache
from pathlib import Path
import numpy as np


def records(log):
    meta = None
    params = []
    count = 0
    with Path(log).open(errors='replace') as stream:
        for number, line in enumerate(stream, 1):
            if not line.startswith('W85_PHASE_'):
                continue
            tag, *tokens = line.split()
            args = dict(s.split('=', 1) for s in tokens)
            if tag == 'W85_PHASE_COLUMNS':
                if meta is not None:
                    raise ValueError(f'line {number}: incomplete previous phase block')
                meta, params, count = args, [], 0
            elif tag == 'W85_PHASE_PARAM':
                if meta is None or int(args.pop('phase')) != len(params):
                    raise ValueError(f'line {number}: unexpected phase parameter')
                params.append({key: float(value) for key, value in args.items()})
            elif tag == 'W85_PHASE_COLUMN':
                if meta is None or len(params) != int(meta['nphase']):
                    raise ValueError(f'line {number}: missing phase parameter')
                n = int(meta['nz'])
                width = 9 if meta['stage'] == 'heat' else 9+2*len(params)
                values = np.array([[float(v) for v in row.split(',')]
                                   for row in args['data'].split(';')])[::-1]
                if (values.shape != (n,width) or not np.isfinite(values).all()
                        or not np.all(np.diff(values[:,0]) > 0)):
                    raise ValueError(f'line {number}: invalid or incomplete radial stack')
                yield meta, params, args['id'], values
                count += 1
                if count == int(meta['ncol']):
                    meta = None
    if meta is not None:
        raise ValueError('truncated final W85 phase block')


@lru_cache(maxsize=None)
def rule(order):
    q, w = np.polynomial.legendre.leggauss(order)
    return (q+1)/2, w/2


def phase_terms(p, z, t, ref, rg, grav, rho, ur, dt, drg, offset, ds, ppv):
    loc = z - p['depth']
    def fraction(temp):
        return 0.5*(1+np.tanh((loc*rg-p['gamma']*(temp-p['transT']))*p['inv_width']))
    x = fraction(t)
    buoy = -p['Ra']*grav*(x if ppv else x-fraction(ref))
    common = rho*(t+offset)*p['entropy']*2*p['inv_width']*x*(1-x)
    pressure = -ds*common*(-rg+loc*drg)*ur
    storage = -common*p['gamma']*dt
    return x, buoy, pressure, storage


def integrals(meta, a, phase, p, order):
    """Unsmoothed vertical column, linear interpolation within each mesh layer."""
    x, w = rule(order)
    if order == 2 and meta['stage'] == 'heat':
        # Match element_definitions.h, where g_point stores float abscissas.
        x = (1+(2*x-1).astype(np.float32).astype(float))/2
    z, t, ref, rho, grav, ur, dt = a[:,:7].T
    dz = np.diff(z)
    rg = rho*grav
    def interp(y):
        return y[:-1,None]+np.diff(y)[:,None]*x
    _, buoy, pressure, storage = phase_terms(
        p, interp(z), interp(t), interp(ref), interp(rg), interp(grav),
        interp(rho), interp(ur), interp(dt), -np.diff(rg)[:,None]/dz[:,None],
        float(meta['Ttop_nd']), float(meta['ds_nd']), phase == 3)
    if meta['stage'] == 'buoy':
        # The runtime nodal body force is sampled before horizontal demeaning.
        # Compare its FE interpolant to reevaluation of X at the Gauss points.
        if order == 2:
            buoy = interp(a[:,10+2*phase])
        terms = {'force': buoy}
    else:
        terms = dict(pressure=pressure, capacity_storage=storage)
    result = {}
    for name, field in terms.items():
        contribution = field * w * dz[:,None]
        nodal = np.zeros(len(z))
        nodal[:-1] += contribution @ (1-x)
        nodal[1:] += contribution @ x
        result[name] = (nodal, np.abs(contribution).sum())
    return result


def compare(meta, params, col, a):
    z, t, ref, rho, grav, ur, dt, theta, phi = a[:,:9].T
    for j,p in enumerate(params):
        anchor = np.argmin(abs(z-p['depth']))
        common = dict(step=meta['step'], stage=meta['stage'], visit=meta['visit'],
                      column=col, phase=j, anchor_km=p['depth']*float(meta['R_km']),
                      anomaly_K=(t[anchor]-ref[anchor])*float(meta['scale_K']),
                      lat_deg=90-math.degrees(theta[anchor]),
                      lon_deg=math.degrees(phi[anchor])%360)
        if meta['stage'] == 'buoy':
            xn, bn, _, _ = phase_terms(p,z,t,ref,rho*grav,grav,rho,ur,dt,0,0,0,j==3)
            common['node_X_max_error'] = abs(xn-a[:,9+2*j]).max()
            common['node_force_max_error_nd'] = abs(bn-a[:,10+2*j]).max()
        else:
            common.update(node_X_max_error='',node_force_max_error_nd='')
        order = int(meta.get('w70_order', 2))
        if j == 3 and meta['stage'] == 'buoy':
            order = 2  # Density-only pPv still uses the cached nodal force.
        native, check, high = [integrals(meta,a,j,p,q) for q in (order,32,64)]
        for name, (hi, norm) in high.items():
            lo = native[name][0]
            delta = lo-hi
            # A vanishing reference signal gets no percentage. Raw values survive.
            def scaled(v):
                return v/norm if norm > 0 else ''
            yield dict(**common, term=name, native_nd=lo.sum(), reference_nd=hi.sum(),
                       reference_l1_nd=norm, signed_difference_nd=delta.sum(),
                       abs_error_over_ref_l1=scaled(abs(delta.sum())),
                       nodal_l1_over_ref_l1=scaled(abs(delta).sum()),
                       ref32_64_l1_nd=abs(check[name][0]-hi).sum())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('log', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    dest = args.out/'phase_columns.csv'
    writer = None
    count = 0
    with dest.open('w',newline='') as f:
        for rec in records(args.log):
            for result in compare(*rec):
                if writer is None:
                    writer = csv.DictWriter(f,fieldnames=result.keys())
                    writer.writeheader()
                writer.writerow(result)
                count += 1
    if not count:
        parser.error('No W85 phase columns. Select a completed global.log with PICES_W85_PHASE_INTERVAL > 0.')
    print(f'{count} phase integrals in {dest}')


if __name__ == '__main__':
    main()
