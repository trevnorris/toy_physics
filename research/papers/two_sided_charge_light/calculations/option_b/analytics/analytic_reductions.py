#!/usr/bin/env python3
"""Explicit-input/output analytic reductions; run only inside the project guard.

No trajectory or PDE solver is imported. One scalar Love dispersion root and
closed-form arithmetic supplement the paired symbolic derivations. Raw values
are emitted and written before finite-value validation. No desired physics
answer is asserted.
"""
import argparse
import hashlib
import json
from pathlib import Path
import mpmath as mp


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', required=True, type=Path)
    ap.add_argument('--output', required=True, type=Path)
    args = ap.parse_args()
    cfg_path = args.input.resolve()
    root = cfg_path.parents[3]
    cfg = json.loads(cfg_path.read_text())
    mp.mp.dps = cfg['precision_decimal_digits']
    sources = {}
    loaded = {}
    for key, rel in cfg['frozen_inputs'].items():
        path = root / rel
        loaded[key] = json.loads(path.read_text(), parse_float=str)
        sources[key] = {'path': rel, 'sha256': digest(path)}
    guide = loaded['guide']
    C, rhos, rhob, Ib, H = map(mp.mpf, [guide['C'], guide['rho'], guide['rho'], guide['I_ref'], guide['H']])
    load = mp.sqrt(rhob * Ib)
    den = rhos * H + 2 * load
    v0 = mp.sqrt(C * H / den)
    fb = load / den
    omega0 = mp.sqrt(C / Ib)
    A2 = 2 * load / (C * H)
    K2 = rhos / C + A2
    B4 = A2 * (Ib / C + Ib * ((rhos-rhob)/C+A2)/(2*rhob)) + A2**2 * H**2 / 12
    ag = 3 * B4 * C / (2 * K2 * Ib)
    values = {}

    def add(key, val, units, formula, preparation, limitation, source_keys, kind='analytic benchmark'):
        raw = mp.nstr(val, mp.mp.dps)
        row = {'value': float(val), 'full_precision_literal': raw, 'units': units,
               'formula': formula, 'preparation': preparation, 'statistic': 'single analytic evaluation',
               'kind': kind, 'limitation': limitation, 'source_keys': source_keys}
        values[key] = row
        print(json.dumps({'key': key, **row}, allow_nan=True), flush=True)

    guide_lim = 'Low-frequency symmetric, isotropic pure-phase guide with the declared bulk reference law; independent dimensional scale remains free.'
    add('guide_v0', v0, 'guide length / substrate time', 'sqrt(C H/(rho_s H+2 sqrt(rho_b I_b)))', 'Frozen Stage 1 guide coefficients', guide_lim, ['guide'])
    add('guide_alpha_H', fb, 'dimensionless', 'sqrt(rho_b I_b)/(rho_s H+2 sqrt(rho_b I_b))', 'd log(v0)/d log(H), equal to low-frequency bulk energy fraction', guide_lim, ['guide'])
    add('guide_bulk_decay_length', mp.sqrt(Ib/rhob), 'guide length', 'sqrt(I_b/rho_b)', 'Low-frequency exponential amplitude decay length', guide_lim, ['guide'])
    add('guide_omega0', omega0, '1 / substrate time', 'sqrt(C/I_b)', 'Frozen reference resonance scale', guide_lim, ['guide'])
    add('guide_group_quadratic_coefficient', ag, 'dimensionless', 'a_g=3 B4 C/(2 K2 I_b); k^2=K2 omega^2+B4 omega^4', 'Exact analytic low-frequency dispersion expansion, not a fit', 'vg/v0=1-a_g r^2+O(r^4); small r and pure-phase fundamental branch', ['guide'])
    add('guide_damping_loss_coefficient', 2*mp.pi*fb, 'dimensionless', '2 pi f_b', 'Loss per wavelength to first order = coefficient * gamma/(I_b omega)', 'Joint small-r and weak-loss expansion; does not permit fixed nonzero damping down to omega=0', ['guide'])
    add('guide_damping_g_bound_at_r1e4', mp.mpf('0.001')*mp.mpf('0.0001')/(2*mp.pi*fb), 'dimensionless', 'g_max = loss_target r/(2 pi f_b)', 'Illustrative first-order 0.1 percent energy loss per wavelength at r=1e-4', 'Linear small-loss bound; optical-depth vs fractional-loss distinction is O(loss_target^2)', ['guide'])
    chi = mp.mpf(cfg['Love_control']['chi_B'])
    omega = mp.mpf(cfg['Love_control']['frequency_ratio']) * omega0
    Mchi = chi - C*Ib*omega**2/(C-Ib*omega**2)
    pmax2 = rhos*omega**2/C-rhob*omega**2/Mchi
    beta_asym = omega**2*H*(rhos-C*rhob/chi)/(2*chi)

    def traction(beta):
        p = mp.sqrt(pmax2-beta**2)
        return C*p*mp.tan(p*H/2)-Mchi*beta

    beta = mp.findroot(traction, (beta_asym/2, beta_asym*2), solver='secant')
    kval = mp.sqrt(beta**2+rhob*omega**2/Mchi)
    loveprep = 'chi_B=2.5, r=1e-4; one scalar root of C p tan(pH/2)=M_chi beta'
    lovelim = 'Stipulated added static-gradient term; positive-modulus slow-slab Love branch requires chi_B/rho_b>C/rho_s. This is a dispersion-root calculation, not an evolved pulse.'
    add('Love_beta', beta, '1 / guide length', 'positive traction root in beta', loveprep, lovelim, ['guide'])
    add('Love_root_traction_residual', traction(beta), 'traction per amplitude', 'C p tan(pH/2)-M_chi beta', loveprep, 'Numerical residual, not an empirical target', ['guide'], 'numerical algebra residual')
    add('Love_amplitude_decay_length', 1/beta, 'guide length', '1/beta', loveprep, lovelim, ['guide'])
    add('Love_wavelength', 2*mp.pi/kval, 'guide length', '2 pi/k', loveprep, lovelim, ['guide'])
    add('Love_decay_length_in_wavelengths', kval/(2*mp.pi*beta), 'wavelengths', 'k/(2 pi beta)', loveprep, lovelim, ['guide'])
    add('Love_phase_speed', omega/kval, 'guide length / substrate time', 'omega/k', loveprep, lovelim, ['guide'])
    for label in ['E1','E2']:
        em = loaded[label]
        for i, (q, sigma, mass) in enumerate(zip(em['charges'], em['sigmas'], em['body_masses']), 1):
            q, sigma, mass, eps, mu = map(mp.mpf,[q,sigma,mass,em['epsilon'],em['mu']])
            ee=q*q/(8*mp.pi**mp.mpf('1.5')*eps*sigma)
            mem=4*ee*eps*mu/3
            add(f'{label}_body{i}_Gaussian_EE',ee,'EM energy','q_e^2/(8 pi^(3/2) epsilon sigma)',f'{label} open Gaussian, exp[-x^2/(2 sigma^2)]', 'Open-space Gaussian analytic benchmark, not periodic self-energy', [label])
            add(f'{label}_body{i}_initial_acceleration_ratio',1+mem/mass,'dimensionless','1+4 E_E/(3 c_gamma^2 M_support)',f'{label} causal unbuilt self-inertia comparator', 'Ratio follows the imposed support mass and open Gaussian EM stress inertia, not autonomous throat structure', [label])
    obs = {k:mp.mpf(v) for k,v in cfg['observational_inputs'].items() if k != 'LHAASO_confidence'}
    cod = {k:mp.mpf(v) for k,v in cfg['CODATA2022'].items()}
    extlim='Uncalibrated illustrative physical identification; imports standard constants and does not quantize or calibrate the PDE.'
    eta_unc=mp.sqrt(obs['MICROSCOPE_sigma_stat']**2+obs['MICROSCOPE_sigma_syst']**2)
    coupling=eta_unc/obs['illustrative_PtTi_Coulomb_fraction_difference']
    add('MICROSCOPE_quadrature_uncertainty',eta_unc,'dimensionless','sqrt(sigma_stat^2+sigma_syst^2)','Statistical and systematic uncertainty quadrature','Uncertainty scale, not a formal confidence upper bound',['MICROSCOPE'],'published uncertainty reduction')
    add('WEP_EM_coupling_sensitivity',coupling,'dimensionless','sigma_eta/Delta_f_EM','Illustrative PtTi Coulomb fraction difference 0.002','Nuclear-composition estimate imposed; uncertainty scale rather than confidence bound. '+extlim,['MICROSCOPE'],'illustrative conditional target')
    add('WEP_order_one_deficit_in_sensitivity_units',1/coupling,'dimensionless','Delta_f_EM/sigma_eta','Order-one anomalous EM coupling compared with uncertainty scale',extlim,['MICROSCOPE'],'illustrative conditional target')
    wenergy=mp.sqrt(2*ag/3)*obs['LHAASO_subluminal_EQG2_GeV']
    hbar=cod['h_J_s']/(2*mp.pi)
    omega_physical=wenergy*mp.mpf('1e9')*cod['e_C']/hbar
    damping=obs['illustrative_H_cosm_per_second']/fb
    add('LHAASO_reference_energy_lower_GeV',wenergy,'GeV','sqrt(2 a_g/3) E_QG,2','2024 quadratic subluminal 95 percent lower limit 6.9e11 GeV','Requires E=hbar omega and photon identification; emission/dispersion assumptions as in source. '+extlim,['LHAASO2024','guide'],'illustrative conditional target')
    add('LHAASO_reference_omega_lower_per_second',omega_physical,'s^-1','(hbar omega0 in GeV)*1e9 e/hbar','Same subluminal bound converted with CODATA constants',extlim,['LHAASO2024','guide','CODATA2022'],'illustrative conditional target')
    add('transparency_damping_upper_per_second',damping,'s^-1','H_cosm/f_b','Imposed Gamma<=H_cosm with H_cosm=2.2e-18 s^-1','An order-unity optical-depth condition over a Hubble time, not a universal observed transparency bound. '+extlim,['guide'],'illustrative conditional target')
    add('reference_quality_factor_lower',omega_physical/damping,'dimensionless','omega0/(gamma/I_b)','Combination of LHAASO conversion and imposed transparency criterion',extlim,['LHAASO2024','guide','CODATA2022'],'illustrative conditional target')
    add('PPN_GR_thickness_coefficient',-2/fb,'dimensionless','-2/alpha_H','deltaH/H = coefficient * |Phi|/c^2 with gamma_PPN=1','Assumes guide supplies full weak-field optical index; not clock redshift. '+extlim,['guide','Cassini'],'illustrative conditional target')
    for body in ['electron','proton']:
        ratio=cod['e_C']**2/(4*mp.pi*cod['epsilon0_F_per_m']*cod['G_m3_per_kg_s2']*cod[body+'_mass_kg']**2)
        add(body+'_electric_gravity_force_ratio',ratio,'dimensionless','e^2/(4 pi epsilon0 G m^2)','CODATA 2022 central constants for two equal particles','Hierarchy lower bound also requires E_neut+E_col>=0; G uncertainty exceeds arithmetic rounding. '+extlim,['CODATA2022'],'illustrative conditional target')
    for key in ['MICROSCOPE_eta_central','MICROSCOPE_sigma_stat','MICROSCOPE_sigma_syst','illustrative_PtTi_Coulomb_fraction_difference','LHAASO_subluminal_EQG2_GeV','illustrative_H_cosm_per_second','GW170817_lower_fraction','GW170817_upper_fraction','Cassini_gamma_minus_one','Cassini_gamma_uncertainty','Toma_xi_upper_example']:
        add(key,obs[key],'GeV' if key=='LHAASO_subluminal_EQG2_GeV' else ('s^-1' if key=='illustrative_H_cosm_per_second' else 'dimensionless'),'declared input',cfg['observational_inputs'].get('LHAASO_confidence','') if key=='LHAASO_subluminal_EQG2_GeV' else 'Primary-source value or explicitly labeled imposed estimate',extlim,[],'imposed estimate' if key.startswith('illustrative') else 'published source value')
    result={'schema':'paper2-option-b-analytic-results-v1','authorship':cfg['authorship'],
            'method':'Closed-form high-precision arithmetic and one scalar dispersion root; no PDE/ODE evolution or physical-target assertions',
            'mpmath_version':mp.__version__,'precision_decimal_digits':mp.mp.dps,
            'input':str(cfg_path.relative_to(root)),'input_sha256':digest(cfg_path),
            'script':str(Path(__file__).resolve().relative_to(root)),'script_sha256':digest(Path(__file__).resolve()),
            'frozen_inputs':sources,'primary_sources':cfg['primary_sources'],'limitations':cfg['limitations'],'values':values}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=True)+'\n')
    if not all(mp.isfinite(mp.mpf(row['full_precision_literal'])) for row in values.values()):
        raise ValueError('Non-finite raw analytic diagnostic; inspect emitted output')
    print(json.dumps({'finite_scalar_count':len(values),'raw_output_written':str(args.output)}),flush=True)


if __name__=='__main__':
    main()
