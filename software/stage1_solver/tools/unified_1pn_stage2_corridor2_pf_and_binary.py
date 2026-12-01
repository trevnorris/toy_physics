"""Declared Einstein-aether comparison and resolved Kepler scalar multipoles.
Published field-theory relations are inputs, not a microscopic brane derivation.
All frequencies are with respect to substrate t; no observational pass/fail tests.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import sympy as s
from scipy.special import jv
import mpmath as mp


def aether(cfg,emit):
    cs=s.symbols('c1 c2 c3 c4',real=True);c1,c2,c3,c4=cs
    c13=c1+c3;c14=c1+c4;c123=c1+c2+c3
    a1=-8*(c3*c3+c1*c4)/(2*c1-c1*c1+c3*c3)
    a2=a1/2-(c1+2*c3-c4)*(2*c1+3*c2+c3+c4)/(c123*(2-c14))
    speeds=[1/(1-c13),(2*c1-c1*c1+c3*c3)/(2*c14*(1-c13)),c123*(2-c14)/(c14*(1-c13)*(2+c13+3*c2))]
    c4zero=s.solve(s.together(a1),c4)[0];c2zero=s.solve(s.together(a2.subs(c4,c4zero)),c2)[0]
    emit('aether_relations',alpha1=str(a1),alpha2=str(a2),speed_squared=[str(q) for q in speeds],PPN_zero_c4=str(c4zero),PPN_zero_c2=str(c2zero),scope='Foster-Jacobson weak-field Einstein-aether formulas with matter universally coupled to the metric. Extra spin-0/1 modes remain. This is a declared comparator, not the minimal TT brane action.',sources=cfg['sources'][:2])
    mp.mp.dps=60;fn=s.lambdify(cs,[a1,a2,*speeds,1/(1-c14/2)],'mpmath');jac=s.lambdify(cs,s.Matrix([a1,a2]).jacobian(cs),'mpmath')
    for name,vals in cfg['aether_points'].items():
        values=[mp.mpf(x) for x in vals];obs=fn(*values);jj=jac(*values)
        emit('aether_point',name=name,ci=[str(x) for x in values],alpha1=str(obs[0]),alpha2=str(obs[1]),speeds_squared=[str(x) for x in obs[2:5]],GW_speed_minus_metric=str(mp.sqrt(obs[2])-1),GN_over_bareG=str(obs[5]),PPN_jacobian=[[str(jj[i,j]) for j in range(4)] for i in range(2)],local_single_parameter_widths=[[str(mp.mpf(cfg['alpha_limits'][i])/abs(jj[i,j])) if jj[i,j] else None for j in range(4)] for i in range(2)],scope='Widths are linearized one-parameter perturbation budgets holding other ci fixed, not a probability, confidence region or strong-field pulsar fit.')
    for delta in cfg['gw_delta_endpoints']:
        dd=mp.mpf(delta);emit('speed_lock_endpoint',delta_cgw_over_metric=str(dd),c13=str(1-1/(1+dd)**2))
    bare=mp.sqrt(mp.mpf('.5'));loaded=mp.mpf(cfg['loaded_light_speed']);alpha=mp.mpf(cfg['alpha_H'])
    emit('cross_medium_lock',bare_speed=str(bare),loaded_speed=str(loaded),unlocked_tensor_bare_over_loaded_minus1=str(bare/loaded-1),fixed_tensor_optical_thickness_fraction_for_1e15=str(mp.mpf('1e-15')/alpha),condition='delta ln c_gw - delta ln c_gamma must obey path/frequency-dependent observational constraint; common units do not lock separate constitutive laws.',scope='Using an optical cone distinct from the metric cone invalidates direct use of the standard matter-metric PPN formulas without additional matter couplings. The bare/loaded comparison diagnoses that obligation, not an allowed aether point.')


def binary(cfg,emit):
    G=cfg['G_SI'];c=cfg['c_SI'];msun=cfg['solar_mass_kg'];nh=cfg['N_harm'];n=np.arange(1,nh+1);N=cfg['quadrature_nodes']
    for b in cfg['binaries']:
        e=b['e'];m1=b['m1_Msun']*msun;m2=b['m2_Msun']*msun;M=m1+m2;mu=m1*m2/M;om=2*np.pi/(b['period_days']*86400);a=(G*M/om**2)**(1/3)
        E=(np.arange(N)+.5)*2*np.pi/N;mean=E-e*np.sin(E);weight=1-e*np.cos(E);rr=a*weight
        pos=np.array([a*(np.cos(E)-e),a*np.sqrt(1-e*e)*np.sin(E),np.zeros(N)])
        vel=np.array([-a*om*np.sin(E)/weight,a*om*np.sqrt(1-e*e)*np.cos(E)/weight,np.zeros(N)])
        acc=-G*M*pos/rr**3;jerk=-G*M*(vel/rr**3-3*pos*np.sum(pos*vel,axis=0)/rr**5)
        Ephase=np.exp(-1j*n[:,None]*mean[None]);inv_coeff=Ephase@(weight/rr)/N;v2=np.sum(vel*vel,axis=0);v2coeff=Ephase@(weight*v2)/N
        jn=jv(n,n*e);invan=jn/a;v2an=2*G*M/a*jn
        cx=(jv(n-1,n*e)-jv(n+1,n*e))/(2*n);cy=-1j*np.sqrt(1-e*e)*(jv(n-1,n*e)+jv(n+1,n*e))/(2*n)
        xn=a*cx;yn=a*cy
        # Exact Fourier/Bessel coordinates; multiply their convergent series to obtain STF quadrupole.
        xx=np.concatenate([xn[::-1].conj(),[-1.5*a*e],xn]);yy=np.concatenate([yn[::-1].conj(),[0.],yn]);zz=np.zeros_like(xx);coords=[xx,yy,zz]
        quad=np.zeros((3,3,nh),complex)
        products=np.array([[np.convolve(u,v)[2*nh+1:3*nh+1] for v in coords] for u in coords]);trace=np.trace(products,axis1=0,axis2=1)
        for i in range(3):
            for j in range(3):quad[i,j]=mu*(products[i,j]-(trace/3 if i==j else 0))
        # G_sc=G_N for these coefficient tables. Multiply each by f_sc and the declared charge factor below.
        mono=2*G**3*m1*m1*m2*m2/c**5*(n*om)**2*abs(invan)**2
        dip=2*G*mu*mu/(3*c**3)*(n*om)**4*(abs(xn)**2+abs(yn)**2)
        sq=G/(30*c**5)*2*(n*om)**6*np.sum(abs(quad)**2,axis=(0,1))
        pgr=32/5*G**4*mu**2*M**3/(c**5*a**5)*(1+73*e*e/24+37*e**4/96)/(1-e*e)**3.5
        drinv=-np.sum(pos*vel,axis=0)/rr**3
        mono_direct=G**3*m1*m1*m2*m2/c**5*np.mean(drinv**2*weight)
        dip_direct=G*mu*mu/(3*c**3)*np.mean(np.sum(acc*acc,axis=0)*weight)
        tensor3=mu*(np.einsum('it,jt->ijt',jerk,pos)+np.einsum('it,jt->ijt',pos,jerk)+3*np.einsum('it,jt->ijt',acc,vel)+3*np.einsum('it,jt->ijt',vel,acc));trace3=np.trace(tensor3,axis1=0,axis2=1)
        for i in range(3):tensor3[i,i]-=trace3/3
        gr_direct=G/(5*c**5)*np.mean(np.sum(tensor3*tensor3,axis=(0,1))*weight)
        emit('binary_harmonics',name=b['name'],inputs=b,omega=om,a_m=a,GM_over_ac2=G*M/(a*c*c),P_GR_W=pgr,n=n.tolist(),inverse_r_complex_Bessel=invan.tolist(),monopole_power_unit_coeff_W=mono.tolist(),dipole_power_unit_coeff_W=dip.tolist(),scalar_quadrupole_unit_coeff_W=sq.tolist(),monopole_over_GR_per_f_bmon2=float(sum(mono)/pgr),dipole_over_GR_per_f_delta_charge2=float(sum(dip)/pgr),scalar_quadrupole_over_GR_per_f=float(sum(sq)/pgr),inverse_r_Fourier_max_error_times_a=float(np.max(abs(inv_coeff-invan))*a),v2_Fourier_max_error_over_GM_a=float(np.max(abs(v2coeff-v2an))*a/(G*M)),monopole_sum_over_direct=float(sum(mono)/mono_direct),dipole_sum_over_direct=float(sum(dip)/dip_direct),six_scalar_quadrupole_over_PM=float(6*sum(sq)/pgr),GR_direct_over_PM=float(gr_direct/pgr),last_quarter_harmonic_power_fraction=[float(sum(pp[3*nh//4:])/sum(pp)) for pp in [mono,dip,sq]],scope='Prescribed Newtonian Kepler orbit, G_N calibration fixed. Scalar monopole is parameterized radiative mass moment Q_var=b_mon G_N m1 m2/(c^2 r); finite-wavelength trace contributions/interference must be included in b_mon for a complete model. Scalar dipole moment=mu delta_charge r. No neutron-star sensitivity is inferred from point masses.')
        for nu in cfg['mass_frequency_over_Omega']:
            threshold=np.maximum(0,1-(nu/n)**2);powers=[float(sum(pp*threshold**ex)/pgr) for pp,ex in zip([mono,dip,sq],[.5,1.5,2.5])]
            emit('screened_binary_coefficients',name=b['name'],m_phi_frequency_over_Omega=nu,ell_m=c/(nu*om) if nu else None,mono_per_f_bmon2=powers[0],dip_per_f_delta_charge2=powers[1],quad_per_f=powers[2],dominant_harmonics=[int(n[np.argmax(pp*threshold**ex)]) for pp,ex in zip([mono,dip,sq],[.5,1.5,2.5])])
            for model in cfg['scalar_states']:
                bmon=2*model['zeta']-model['kappa'] if model['model']=='T3a_retained' else model['b_mon']
                dc=model['Delta_s_EM'] if model['model']=='T3a_retained' else -2*model['Delta_s']
                components=[model['f_sc']*bmon*bmon*powers[0],model['f_sc']*dc*dc*powers[1],model['f_sc']*powers[2]]
                emit('scalar_state',binary=b['name'],state=model,mass_frequency_over_Omega=nu,b_mon=bmon,delta_charge=dc,monopole_over_GR=components[0],dipole_over_GR=components[1],universal_charge_quadrupole_reference_over_GR=components[2],scope='Channels reported separately. T3a monopole is the retained total-intake channel, not a complete PN scalar flux. T3b sensitivity convention alpha_A/alpha0=1-2s_A; b_mon is independently parameterized. Universal-charge quadrupole is a reference, not a substitute for unequal-charge multipoles or strong-field dynamics.')


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());rows=[]
    def emit(test,**kw):
        row={'test':test,**kw};rows.append(row);print(json.dumps(row),flush=True);a.output.write_text(json.dumps({'config':cfg,'rows':rows},indent=2)+'\n')
    aether(cfg,emit);binary(cfg,emit)
    a.output.write_text(json.dumps({'base_commit':cfg['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'config':cfg,'rows':rows},indent=2)+'\n')


if __name__=='__main__':main()
