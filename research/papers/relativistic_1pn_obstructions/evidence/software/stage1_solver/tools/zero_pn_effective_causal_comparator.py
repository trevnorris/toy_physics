"""Exact finite-grid frozen-source gradients; proposed causal-mass diagnostics.

The frozen gradient is an exact sum on the specified odd spectral grid.
Its identification with the evolving partner field, and the algebraic self mass,
are approximations to be tested, not imposed equations of motion.
"""
import numpy as np


def frozen_gradients(points, radii, size, count):
    """Return <grad G*f_partner> with target-kernel averaging at each point.

    Reflection symmetry makes the real Fourier sum a product of cosines.
    Summation over the last axis is batched for all query points, avoiding a
    full time-by-grid array. No continuum/image-correction multiplier is used.
    """
    points = np.asarray(points)
    k = 2*np.pi*np.fft.fftfreq(count, d=size/count)
    z = 2*np.pi*np.fft.rfftfreq(count, d=size/count)
    weight = np.full(len(z), 2.); weight[0] = 1.
    cx = np.cos(points[:, 0, None]*k)
    sx = -k*np.sin(points[:, 0, None]*k)
    cy = np.cos(points[:, 1, None]*k)
    sy = -k*np.sin(points[:, 1, None]*k)
    cz = weight*np.cos(points[:, 2, None]*z)
    sz = -weight*z*np.sin(points[:, 2, None]*z)
    yz = k[:, None]**2 + z[None, :]**2
    width = np.sum(np.asarray(radii)**2)/(2*np.pi)
    result = np.zeros((len(points), 3))
    for ix, kx in enumerate(k):
        k2 = kx*kx + yz
        kernel = np.zeros_like(k2)
        np.divide(np.exp(-width*k2), k2, out=kernel, where=k2 > 0)
        zaverage = cz @ kernel.T
        result[:, 0] += sx[:, ix]*np.sum(cy*zaverage, axis=1)
        result[:, 1] += cx[:, ix]*np.sum(sy*zaverage, axis=1)
        result[:, 2] += cx[:, ix]*np.sum(cy*(sz @ kernel.T), axis=1)
    return result/size**3


def causal_records(data):
    cfg = data['config']; prep = data['rows'][0]
    states = [r for r in data['rows'] if r['test'] == 'state']
    x0 = np.asarray(states[0]['X']); radii = np.asarray(prep['held_widths'])
    rho = cfg['rho_3']; cs = cfg['c_s']; size = cfg['L']
    mb = np.asarray(prep['M_body']); q0 = np.asarray(prep['D_static_box'])/rho
    points = [np.asarray(s['X'])[i]-x0[1-i] for s in states for i in range(2)]
    gradients = frozen_gradients(points, radii, size, cfg['N']).reshape(-1, 2, 3)
    records = []
    for s, grad in zip(states, gradients):
        x = np.asarray(s['X']); D = np.asarray(s['D'])
        normal = (x[1]-x[0])/s['d']; ar = np.asarray(s['radial_acceleration'])
        force = D[:, None]*q0[::-1, None]*grad
        self_image = -D[:, None]*q0[:, None]*(x-x0)/(3*size**3)
        mass = mb + D**2/(rho*12*np.pi*radii*cs**2)
        fr = force @ normal
        fs = np.asarray(s['static_box_force_at_current_positions']) @ normal
        ratio = ar/(fr/mass)
        static_ratio = ar/(fs/mass)
        velocity = np.asarray(s['velocity'])
        records.append(dict(
            t=s['t'], nominal_pre_crossing=s['t']*cs < cfg['separation'],
            nominal_pre_cross_image=s['t']*cs < size-cfg['separation'],
            F_ret_box=force.tolist(), F_ret_box_radial=fr.tolist(),
            frozen_uniform_return_self_image=self_image.tolist(),
            M_causal=mass.tolist(), J_infinite=(1/(4*np.pi*radii)).tolist(),
            acceleration_over_causal_retarded_benchmark=ratio.tolist(),
            acceleration_over_instantaneous_causal_mass_benchmark=static_ratio.tolist(),
            acceleration_over_frozen_plus_self_image_benchmark=(ar/((force+self_image)@normal/mass)).tolist(),
            relative_speed_squared_over_cs_squared=float(np.sum((velocity[1]-velocity[0])**2)/cs**2),
            body_speed_squared_over_cs_squared=(np.sum(velocity**2,axis=1)/cs**2).tolist(),
            d_acceleration_over_cs_squared=(s['d']*np.linalg.norm(np.asarray(s['acceleration']),axis=1)/cs**2).tolist(),
            P_body=s['P_body'], P_field=s['P_field'], P_total=s['P_total']))
    return records


def window_summary(records, start, end, pre_crossing=False):
    selected = [r for r in records if start <= r['t'] <= end and
                r['nominal_pre_cross_image'] and (not pre_crossing or r['nominal_pre_crossing'])]
    if not selected:
        return None
    fields = ('acceleration_over_causal_retarded_benchmark',
              'acceleration_over_instantaneous_causal_mass_benchmark',
              'acceleration_over_frozen_plus_self_image_benchmark')
    return dict(window=[start,end], samples=len(selected),
                means={k:np.mean([r[k] for r in selected],axis=0).tolist() for k in fields},
                maximum_absolute_fractional_deviations={k:float(np.max(np.abs(np.array([r[k] for r in selected])-1))) for k in fields},
                relative_speed_squared_over_cs_squared=[r['relative_speed_squared_over_cs_squared'] for r in selected])
