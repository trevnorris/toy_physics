"""Isolate roots counted by the saved sharp finite-rectangle certificates.

This does not expand their domain: the axis strip and unbounded exterior stay
explicit exclusions. Numerical candidates are followed by outward Rouche disks.
"""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_sharp_series_jet import SharpSeries
from path_a_stage1_a1_r2_interval_census_bank import iq, lo, hi


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--census', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--resume', type=Path)
    p.add_argument('--known', type=Path)
    a = p.parse_args()
    mp.mp.dps = 110
    mp.iv.dps = 100
    iv = mp.iv
    census = json.loads(a.census.read_text())
    population = census['scope']['population']
    model = SharpSeries(dict(populations())[population])
    out = json.loads(a.resume.read_text()) if a.resume else {}
    def text(x): return mp.nstr(x, 90)
    def enc(z): return {'real': text(mp.re(z)), 'imag': text(mp.im(z))}
    def interval(z):
        return {'real': [text(lo(z.real)), text(hi(z.real))],
                'imag': [text(lo(z.imag)), text(hi(z.imag))]}
    def emit(k, v):
        out[k] = v
        a.output.write_text(json.dumps(out, indent=2) + '\n')
        print(json.dumps({'key': k, 'value': v}), flush=True)
    emit('scope', {'resume_source': str(a.resume) if a.resume else None, 'population': population, 'census': str(a.census),
         'domain': 'R=160 rectangles, |Re z|<160, .001<|Im z|<160; nested R=40,80 checked against the saved counts.',
         'isolation': 'Outward interval Taylor images and Cauchy remainder in Rouche comparison with an affine function.',
         'units': 'z/Lambda^2, residue*h*Lambda^2, omega/(c Lambda), h=hbar*c/(32*pi^2).',
         'exclusions': 'Axis strip, branch points, origin and unbounded exterior. The separate infinite-family result does not imply their emptiness.'})

    def derivative(z, ch, sheet):
        c = model.mpcoeff[ch]
        val, der = c[-1], mp.mpc(0)
        for coef in reversed(c[:-1]):
            der, val = val + z*der, coef + z*val
        der, val = val + z*der, model.mpconstants[ch] + z*val
        der += mp.diff(lambda x: model.logarithmic(x, ch, sheet), z)
        val += model.logarithmic(z, ch, sheet)
        return (1 if ch == 0 else 6)*(val + z*der)

    def expected(ch, sheet, bank, R):
        key = f'{ch}_{sheet}_bank{bank}_R{R}_assessment'
        row = census[key]
        while 'identical_to' in row: row = census[row['identical_to']]
        return row['zero_count_inside_this_contour']

    def certificate(z, ch, sheet):
        center = iv.mpc(iq(F(text(z.real))), iq(F(text(z.imag))))
        D = min(mp.mpf('.01'), abs(z.imag)/4, abs(z)/4)
        if model.mass: D = min(D, abs(z-4*mp.mpf(str(model.mass)))/4)
        D = iq(F(text(D)))
        square = center + iv.mpc(iv.mpf([-hi(D), hi(D)]), iv.mpf([-hi(D), hi(D)]))
        M = iv.mpf(hi(abs(model.H(square, ch, sheet, True))))
        h = iq(F(1, 10**30))
        value = model.H(center, ch, sheet, True)
        deriv = (model.H(center+h, ch, sheet, True)-model.H(center-h, ch, sheet, True))/(2*h)
        de = hi(M*h*h/(D**3*(1-(h/D)**2)))
        deriv += iv.mpc(iv.mpf([-de, de]), iv.mpf([-de, de]))
        r = iq(F(1, 10**20))
        rem = M*(r/D)**2/(1-r/D)
        margin = abs(deriv)*r-abs(value)-rem
        # Derivative variation follows from sum_{n>=2} n M r^(n-1)/D^n.
        variation = hi(M/D*((1-r/D)**(-2)-1))
        dbox = deriv+iv.mpc(iv.mpf([-variation, variation]), iv.mpf([-variation, variation]))
        zbox = center+iv.mpc(iv.mpf([-hi(r), hi(r)]), iv.mpf([-hi(r), hi(r)]))
        raw = {'center': enc(z), 'radius': text(hi(r)), 'analytic_radius': text(lo(D)),
               'H_center': interval(value), 'Hprime_center': interval(deriv),
               'Cauchy_modulus_bound': text(hi(M)), 'nonlinear_remainder_bound': text(hi(rem)),
               'strict_Rouche_margin': [text(lo(margin)), text(hi(margin))]}
        if lo(margin) > 0:
            raw['root_rectangle'] = interval(zbox)
            raw['residue_rectangle'] = interval(1/(zbox*dbox))
        return raw, lo(margin) > 0

    totals = []
    for ch, channel in enumerate(['FW', 'FR']):
        for sheet in [0, 1]:
            label = 'physical' if sheet == 0 else 'adjacent_plus1'
            if sheet and model.mass == 0 and sum(model.poly[ch][l]/F(2*l+1) for l in range(3)) == 0:
                emit(channel+'_'+label+'_alias', {'identical_to': channel+'_physical', 'exact_zero_monodromy': True})
                continue
            for bank in [1, -1]:
                key = channel+'_'+label+'_bank'+str(bank)
                if out.get(key+'_coverage', {}).get('all_saved_counts_accounted_for'):
                    totals.append(True)
                    emit(key+'_reused', {'source': str(a.resume), 'completed_half_plane_replayed': False})
                    continue
                target = expected(channel, label, bank, 160)
                roots = [mp.mpc(v['z']['real'], v['z']['imag']) for k,v in out.items() if k.startswith(key+'_root') and k[len(key+'_root'):].isdigit()]
                emit(key+'_target', {'saved_winding_count': target})
                # Large roots first, followed by a deterministic low-frequency grid.
                seeds = [mp.mpc(x, bank*mp.mpf(y)) for y in range(5,160,10) for x in [10,25,40,50,60,80,-5]]
                seeds += [mp.mpc(x, bank*mp.mpf(y)) for y in ['.002', '.01', '.1', '.5', 1, 3, 7, 15, 35, 60, 110, 155]
                          for x in ['.0001', '.01', '.1', 1, 3, 7, 15, 30, 60, 100, -1, -10, -50]]
                scale_mass = mp.mpf(model.mass.numerator)/model.mass.denominator if model.mass else mp.mpf('.01')
                seeds = [scale_mass*mp.mpc(x,bank*mp.mpf(y)) for x in ['-.01','-.1','-1','-3','-10','-30','.01','.1','1','3','10','30'] for y in ['.01','.1','.3','1','3','10','30']] + seeds
                reused_coordinates=[]
                if a.known and population=='Pop-S0_m0' and ch==0 and sheet==0:
                    prior=json.loads(a.known.read_text())
                    for j in range(6):
                        row=prior['root_seed_'+str(j)]['z'];reused_coordinates.append(mp.mpc(row['real'],bank*mp.mpf(row['imag'])))
                    seeds=reused_coordinates+seeds
                failures = 0
                for seed in seeds:
                    if len(roots) == target: break
                    try:
                        if seed in reused_coordinates:
                            z=seed
                            emit(key+'_reused_coordinate'+str(len(roots)),{'source':str(a.known),'z':enc(z),'Newton_search_replayed':False})
                        else:
                            def deflated(x):
                                return model.H(x, ch, sheet)/mp.fprod(x-old for old in roots)
                            candidate = scale_mass*mp.findroot(lambda y: deflated(scale_mass*y),
                                                    (seed/scale_mass,seed/scale_mass+mp.mpc('.07','.03')),
                                                    tol=mp.mpf('1e-80'), maxsteps=120)
                            z = mp.findroot(lambda x: model.H(x,ch,sheet), candidate,
                                            df=lambda x: derivative(x,ch,sheet), solver='newton',
                                            tol=mp.mpf('1e-85'), maxsteps=80)
                    except (ValueError, ZeroDivisionError):
                        failures += 1
                        continue
                    if not (-160 < z.real < 160 and mp.mpf('.001') < bank*z.imag < 160): continue
                    if any(abs(z-old) < mp.mpf('1e-18') for old in roots): continue
                    emit(key+'_candidate'+str(len(roots))+'_numerical', {'z': enc(z)})
                    raw, valid = certificate(z, ch, sheet)
                    n = len(roots)
                    emit(key+'_candidate'+str(n)+'_raw', raw)
                    emit(key+'_candidate'+str(n)+'_assessment', {'one_simple_zero_in_disk': valid})
                    if not valid: raise ArithmeticError('Candidate requires a sharper independent enclosure.')
                    roots.append(z)
                    residue = 1/(z*derivative(z, ch, sheet))
                    omega = []
                    for k in ['.01', '.1', '.5', '1', '2', '5']:
                        w = mp.sqrt(mp.mpf(k)**2+z)
                        omega.append({'kLambda': k, 'plus': enc(w), 'minus': enc(-w),
                                      'plus_Im_sign': int(mp.sign(w.imag)), 'minus_Im_sign': -int(mp.sign(w.imag))})
                    emit(key+'_root'+str(n), {'z': enc(z), 'residue': enc(residue), 'omega': omega,
                                             'sheet': label, 'half_plane': bank})
                counts = {str(R): sum(-R < z.real < R and mp.mpf('.001') < bank*z.imag < R for z in roots) for R in [40, 80, 160]}
                saved = {str(R): expected(channel, label, bank, R) for R in [40, 80, 160]}
                emit(key+'_count_operands', {'isolated': counts, 'saved_windings': saved, 'failed_Newton_seeds': failures})
                matching = counts == saved
                emit(key+'_coverage', {'all_saved_counts_accounted_for': matching, 'distinct_disks': len(roots)})
                totals.append(matching)
                if not matching: raise ArithmeticError('Counted roots remain unisolated; no completeness claim.')
    emit('coverage', {'all_nonaliased_rectangles_accounted_for': all(totals), 'channel_sheet_half_planes': len(totals)})


if __name__ == '__main__': main()
