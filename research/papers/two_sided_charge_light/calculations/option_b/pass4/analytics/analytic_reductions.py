#!/usr/bin/env python3
"""Declared scalar roots and arithmetic, no evolution; guarded author workload.

This is an archival analytic producer, not a default saved-package reducer.
Both roots and the passive critical-layer prescription are explicit. No fit,
physics target assertion, deadline, or implicit overwrite is permitted.
"""
import argparse
import hashlib
import json
from pathlib import Path
import mpmath as mp

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    if a.output.exists():raise SystemExit('Existing output; no implicit replay or overwrite')
    cfg=json.loads(a.input.read_text());root=(a.input.resolve().parent/cfg['paper_root']).resolve();mp.mp.dps=cfg['decimal_digits']+15
    inputs={};values={};metadata={}
    def read(rel):
        path=root/rel;inputs[rel]=sha(path);return json.loads(path.read_text(),parse_float=str)
    def num(x):return mp.mpf(str(x))
    def literal(x):return mp.nstr(x,cfg['decimal_digits'],strip_zeros=False)
    def add(key,x,units,kind,formula,selectors,limitation):
        row={'full_precision_literal':literal(x),'units':units,'kind':kind,'formula':formula,'selectors':selectors,'limitation':limitation}
        print(json.dumps({'key':key,**row}),flush=True)
        values[key]=row
    def one(data,test):
        matches=[(i,row) for i,row in enumerate(data['rows']) if row.get('test')==test]
        if len(matches)!=1:raise ValueError('Expected one '+test+' record')
        return matches[0]
    def bisect(func,lo,hi,name):
        flo,fhi=func(lo),func(hi)
        print(json.dumps({'root':name,'lo':literal(lo),'hi':literal(hi),'f_lo':literal(flo),'f_hi':literal(fhi)}),flush=True)
        if not all(mp.isfinite(v) for v in [flo,fhi]) or flo*fhi>0:raise ValueError('Root bracket invalid; raw endpoints emitted')
        for _ in range(cfg['critical_layer']['bisection_steps']):
            mid=(lo+hi)/2;fm=func(mid)
            if fm==0:return mid
            if flo*fm<=0:hi=mid
            else:lo=mid;flo=fm
        return (lo+hi)/2
    gc=read(cfg['guide_config']);C=num(gc['C']);rho=num(gc['rho']);Ib=num(gc['I_b']);H=num(gc['H0']);r=num(gc['omega_ratio']);omega=r*mp.sqrt(C/Ib)
    mb=-C*Ib*omega**2/(C-Ib*omega**2);bare=omega*mp.sqrt(rho/C)
    def matching(k):
        q=mp.sqrt(max(mp.mpf(0),k*k-rho*omega**2/C));beta=mp.sqrt(k*k-rho*omega**2/mb)
        return C*q*mp.tanh(q*H/2)+mb*beta
    k=bisect(matching,bare,4*bare,'sharp_even_guide');q=mp.sqrt(k*k-bare*bare);beta=mp.sqrt(k*k-rho*omega**2/mb);h=H/2
    As=h/mp.cosh(q*h)**2+mp.tanh(q*h)/q;Bs=q*mp.tanh(q*h)-q*q*h/mp.cosh(q*h)**2;Ab=1/beta;Bb=beta
    response=C/(C-Ib*omega**2);J=C*q*mp.tanh(q*h);P=omega*k*(C*As+mb*Ab)/2
    kinetic_norm=rho*(As+Ab)+Ib*response**2*(k*k*Ab+Bb)
    E=(rho*omega**2*As+C*(k*k*As+Bs)+rho*omega**2*Ab+(Ib*omega**2*response**2+C*(1-response)**2)*(k*k*Ab+Bb))/4
    F=lambda s:6*s**5-15*s**4+10*s**3
    star=1-r*r;sc=bisect(lambda ss:F(ss)-star,mp.mpf(0),mp.mpf(1),'quintic_critical_location');Fp=30*sc**2*(1-sc)**2
    guide_select=[cfg['guide_config']+'#/C',cfg['guide_config']+'#/rho',cfg['guide_config']+'#/I_b',cfg['guide_config']+'#/H0',cfg['guide_config']+'#/omega_ratio']
    guide_scope='Sharp lossless continuum even branch; unit face amplitude; no Cartesian grading or packet-mode identification'
    for key,value,units,formula in [
        ('sharp_omega',omega,'test_time^-1','r sqrt(C/I_b)'),('sharp_k',k,'test_length^-1','C q tanh(qH/2)+M_b beta=0'),
        ('sharp_q',q,'test_length^-1','sqrt(k^2-rho omega^2/C)'),('sharp_beta',beta,'test_length^-1','sqrt(k^2-rho omega^2/M_b)'),
        ('sharp_normal_traction',J,'test_modulus/test_length','C q tanh(qH/2), unit face amplitude'),
        ('sharp_guided_power',P,'test_power/remaining_transverse_measure','omega k (C A_s+M_b A_b)/2'),
        ('sharp_line_energy',E,'test_energy/test_length/remaining_transverse_measure','Full positive microscopic time-average energy'),
        ('sharp_energy_velocity',P/E,'test_length/test_time','P/E'),('sharp_dispersion_residual',matching(k),'test_modulus/test_length','C q tanh(qH/2)+M_b beta'),
        ('sharp_virial_energy_residual',E-omega**2*kinetic_norm/2,'test_energy/test_length/remaining_transverse_measure','E-omega^2 inertial_norm/2'),
        ('critical_profile_s',sc,'1','F(s*)=1-r^2'),('critical_profile_derivative',Fp,'1','30s*^2(1-s*)^2')]:
        add(key,value,units,'analytic benchmark',formula,guide_select,guide_scope)
    branch_valid=all(mp.isfinite(v) for v in [k,q,beta,J,P,E]) and q>0 and beta>0 and P>0 and E>0
    metadata['sharp_branch_has_real_decay_and_positive_forward_power']=bool(branch_valid)
    print(json.dumps(metadata),flush=True)
    comparisons=[]
    for rel in cfg['uniform_results']:
        dat=read(rel);ic,done=one(dat,'completed');iset,setup=one(dat,'setup');idet,det=one(dat,'optical_comparator');ie,eig=one(dat,'initial_eigenmode')
        ell=num(dat['config']['layer_width']);slope=C*Fp/(ell*(1-r*r));loss=mp.pi*omega*J*J/slope
        attenuation=loss/(2*P) if branch_valid else None;distance=num(det['detector_x'])-num(det['xstart']);T=num(done['transmitted_plane_fraction'])
        throughput=-mp.log(T)/2 if T>0 else None
        key='width_'+str(dat['config']['layer_width'])
        row={'case':key,'source':rel,'source_sha256':inputs[rel],'completed_selector':f'/rows/{ic}','setup_selector':f'/rows/{iset}','detector_selector':f'/rows/{idet}','eigenmode_selector':f'/rows/{ie}',
             'ell':literal(ell),'ell_over_H':literal(ell/H),'beta_ell':literal(beta*ell),'q_ell':literal(q*ell),'pointwise_zero_slope_abs':literal(slope),'two_face_causal_power_transfer':literal(loss),
             'alpha_amplitude_per_length':literal(attenuation) if attenuation is not None else None,'alpha_over_k':literal(attenuation/k) if attenuation is not None else None,
             'distance':literal(distance),'alpha_distance':literal(attenuation*distance) if attenuation is not None else None,'observed_detector_T_literal':str(done['transmitted_plane_fraction']),
             'minus_half_log_detector_T':literal(throughput) if throughput is not None else None,'launched_semidiscrete_group_speed_literal':str(eig['grid_cg']),
             'interpretation':'Unfitted conditional sharp-branch limiting-absorption benchmark beside finite-window throughput; different branch/normalization/averaged-coefficient effects prevent identifying them as one measured damping rate'}
        comparisons.append(row);print(json.dumps(row),flush=True)
        for suffix,val,unit,formula in [('throughput_log',throughput,'1','-log(T_detector)/2'),('conditional_alpha_distance',attenuation*distance if attenuation is not None else None,'1','D d/(2P)'),('conditional_alpha',attenuation,'test_length^-1','D/(2P)')]:
            if val is not None:add(key+'_'+suffix,val,unit,'saved-data transform' if suffix=='throughput_log' else 'conditional analytic benchmark',formula,[rel+f'#/rows/{ic}/transmitted_plane_fraction',rel+f'#/rows/{idet}',*guide_select],row['interpretation'])
    diag=read(cfg['frozen_diagnostics']);tc=read(cfg['turnon_config']);positions=[[num(v) for v in row] for row in tc['positions']];distance=mp.sqrt(sum((positions[1][i]-positions[0][i])**2 for i in range(3)));speed=num(tc['c']);variance=sum(num(v)**2 for v in tc['sigmas']);times=list(map(num,cfg['gaussian_times']));floor=[];floorselectors=[]
    for tt in times:
        matches=[(i,row) for i,row in enumerate(diag['rows']) if row.get('test')=='turnon_floor' and num(row['tmax'])==tt]
        if len(matches)!=1:raise ValueError('Turn-on window selection ambiguous')
        idx,row=matches[0];floor.append(num(row['maximum_absolute_ratio']));floorselectors.append(cfg['frozen_diagnostics']+f'#/rows/{idx}/maximum_absolute_ratio')
    gauss=mp.exp(((distance-speed*times[0])**2-(distance-speed*times[1])**2)/(2*variance));measured=floor[1]/floor[0]
    glimit='Two-window envelope compatibility only: omitted retarded prefactors, motion, torus effects and comparator changes; no amplitude fit or exact force-envelope derivation'
    for key,value,formula in [('Gaussian_tail_predicted_ratio',gauss,'exp[((d-ct1)^2-(d-ct2)^2)/(2(sigma1^2+sigma2^2))]'),('Gaussian_tail_measured_floor_ratio',measured,'max_abs_ratio(t<=10)/max_abs_ratio(t<=5)'),('Gaussian_tail_relative_ratio_difference',measured/gauss-1,'measured/predicted-1')]:
        add(key,value,'1','analytic envelope benchmark' if key.endswith('predicted_ratio') else 'saved-data transform',formula,[*floorselectors,cfg['turnon_config']+'#/positions',cfg['turnon_config']+'#/sigmas',cfg['turnon_config']+'#/c'],glimit)
    old=read(cfg['prior_analytic_config']);cc=old['CODATA2022'];hbar=num(cc['h_J_s'])/(2*mp.pi);G=num(cc['G_m3_per_kg_s2']);c=num(cc['c_m_per_s']);lpl=mp.sqrt(hbar*G/c**3);xi=num(cfg['Toma_xi_bound']);bound=2*xi*lpl
    climit='Conditional historical Toma Eq. (3) mapping, nonreduced Planck mass; physical-photon and standard-constant identification, source polarization/redshift assumptions; no PDE quantization'
    cselectors=[cfg['prior_analytic_config']+'#/CODATA2022',str(a.input.resolve().relative_to(root))+'#/Toma_xi_bound']
    for key,value,units,formula in [('Planck_length_m',lpl,'m','sqrt(hbar G/c^3)'),('chiral_lambda_bound_m',bound,'m','2 |xi|max ell_Pl'),('chiral_lambda_bound_in_Planck_lengths',2*xi,'1','2 |xi|max')]:
        add(key,value,units,'illustrative conditional observational conversion',formula,cselectors,climit)
    result={'schema':'paper2-pass4-analytic-result-v1','authorship':cfg['authorship'],'config':cfg,'source_sha256':sha(Path(__file__)),'config_sha256':sha(a.input),'input_sha256':inputs,'mpmath_version':mp.__version__,'values':values,'critical_layer_comparison':comparisons,'diagnostics':metadata,'limitations':['No fit; no PDE or CAS executed by this reduction','Scalar roots are explicit new analytic work and excluded from default reproduction','The singular coefficient assumes a causal passive limit and does not establish dissipation in finite conservative simulations','Reported arithmetic precision exceeds physical precision of observational inputs']}
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2)+'\n')
    if not all(mp.isfinite(mp.mpf(v['full_precision_literal'])) for v in values.values()):raise RuntimeError('Nonfinite arithmetic; raw output preserved')
    print(json.dumps({'scalar_count':len(values),'comparison_count':len(comparisons),'output':str(a.output)}),flush=True)
if __name__=='__main__':main()
