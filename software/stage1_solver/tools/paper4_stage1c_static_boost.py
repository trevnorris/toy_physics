#!/usr/bin/env python3
"""Static and moving-source responses from the fixed full C1/C2 Hessians."""
import argparse,json
from pathlib import Path
import numpy as np
import sympy as s
from scipy.integrate import quad
from scipy.special import spherical_jn
from paper4_stage1c_parent import sym,PAIRS,c1_matrix,c2_matrix,parameters
from paper4_stage1c_tensor import encode

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit():args.output.write_text(json.dumps(encode(out),indent=2)+'\n');print(json.dumps(encode(out)),flush=True)
    k,r,km=s.symbols('k r k_min',positive=True);w=s.symbols('omega',real=True);p1,p2=parameters();kv=s.Matrix([0,0,k])
    H1,_,_=c1_matrix(kv,w,p1);H2,_,_=c2_matrix(kv,w,p2)
    kap,rho=s.symbols('kappa_g rho_src',real=True)
    phi=s.factor(kap*rho/H1[6,6].subs(w,0))
    y=s.symbols('y',positive=True);primitive=s.integrate(s.sin(y)/y**3,y)
    G4=s.simplify(r/(2*s.pi**2)*(s.limit(primitive,y,s.oo)-primitive.subs(y,km*r)))
    G4_series=s.series(G4,km,0,3);finite=s.limit(G4-1/(2*s.pi**2*km),km,0)
    X=s.Matrix(s.symbols('x y z',real=True));rr=s.sqrt(X.dot(X));pA=s.Matrix(s.symbols('p1x p1y p1z',real=True));pB=s.Matrix(s.symbols('p2x p2y p2z',real=True))
    dipole=-s.factor((pA.T*s.hessian(finite.subs(r,rr),list(X))*pB)[0])*kap**2/(p1['rho']*(1-p1['lam']))
    out['C1_static']={'phi_Fourier':phi,'Gauss_operator':H1[6,6].subs(w,0),'radial_primitive':primitive,'G4_IR_regulated':G4,'G4_small_kmin':G4_series,
       'pair_U_kernel':kap**2/(p1['rho']*(1-p1['lam']))*G4,'finite_separation_dependent_part_only':finite,
       'Green_Laplacian_away_origin':s.diff(r*r*s.diff(finite,r),r)/r**2,
       'Green_bilaplacian_origin_flux':s.simplify(4*s.pi*r*r*s.diff(s.diff(r*r*s.diff(finite,r),r)/r**2,r)),
       'dipole_pair_U_IR_limit':dipole,'uniform_source_flat_EL':-kap*rho,
       'IR_qualification':'Monopole interaction retains the displayed 1/k_min term. Finite part is labeled only; no subtraction is used in the recorded regulated potential.'};emit()
    # k!=0 spatial gauge h_iz=0; transverse scalar a=(hxx+hyy)/2.
    basis=s.Matrix([[1,0,0,0,1,0],[-1,0,0,0,1,0],[0,0,0,0,0,1],[0,1,0,0,0,0],[0,0,1,0,0,0],[0,0,0,1,0,0]])
    change=s.diag(basis,s.eye(4));Hb=(change.T*H2*change).applyfunc(s.factor)
    esc=s.symbols('E_source',real=True);inds=[4,8,9];j=s.Matrix([0,0,-esc]);stat=Hb.extract(inds,inds).subs(w,0)
    # Nz is a separate homogeneous/gauge component for the static zero-current source.
    stat2=stat.extract([0,2],[0,2]);response=-stat2.inv()*s.Matrix([0,-esc]);a_k,n_k=[s.factor(q) for q in response]
    b=s.symbols('b_curv',positive=True);al=p2['alpha'];bexpr=(8*p2['b1']+3*p2['b2'])/p2['UV']**2
    nk=s.factor(n_k.subs(p2['b1'],(b*p2['UV']**2-3*p2['b2'])/8)/esc)
    ak=s.factor(a_k.subs(p2['b1'],(b*p2['UV']**2-3*p2['b2'])/8)/esc)
    zz=s.symbols('k2');den=s.denom(nk).subs(k*k,zz);poles=s.solve(den,zz);mass2=-next(q for q in poles if q!=0)
    def inv3(kernel):
        A=s.limit(k*k*kernel,k,0);B=s.limit(k*k*kernel,k,s.oo)-A
        residual=s.factor(kernel-A/k**2-B/(k**2+mass2))
        return s.factor((A+B*s.exp(-s.sqrt(mass2)*r))/(4*s.pi*r)),residual,A,B
    nr,ncheck,nA,nB=inv3(nk);ar,acheck,aA,aB=inv3(ak)
    c,ms,mt,cm=s.symbols('c M_source m_test c_m',positive=True)
    GN=s.factor(-nA*c**4/(4*s.pi))
    out['C2_static']={'transverse_scalar_k':a_k,'lapse_k':n_k,'b_curv':bexpr,'Yukawa_mass_squared':mass2,
       'lapse_per_source_energy_r':nr,'isotropic_h_per_source_energy_r':ar,'partial_fraction_residuals':[ncheck,acheck],
       'spatial_lapse_ratio':s.factor(-ar/(2*nr)),'GN_for_source_and_test_rest_speed_c':GN,
       'U12_position':s.factor(ms*c**2*mt*cm**2*nr),
       'beta_zero_lapse_k':s.factor(n_k.subs({p2['b1']:0,p2['b2']:0})),
       'alpha_zero_finite_curvature_lapse_k':s.factor(nk.subs(al,0)),
       'flat_vacuum_condition':'Zero gravitational first derivatives; matter vacuum tadpoles are computed in foundations. A nonzero uniform Lambda_vac cannot be supported by flat zero fields.'};emit()
    # Isotropic static clocks and eikonal optical index using the actual probe coefficients.
    niso=nr*ms*c**2;hiso=ar*ms*c**2;delta_index=s.factor(hiso/2-niso)
    impact=s.symbols('impact',positive=True);mY=s.symbols('m_Y',positive=True)
    D0=s.factor((aA/2-nA)*ms*c**2/(4*s.pi));DY=s.factor((aB/2-nB)*ms*c**2/(4*s.pi))
    # Integrating 1/r and exp(-m r)/r along z yields log and 2 K0(m b).
    angle=s.factor(2*D0/impact+2*DY*s.sqrt(mass2)*s.besselk(1,s.sqrt(mass2)*impact))
    out['static_probes']={'clock_ratio_linear':1+niso,'light_speed_over_cgamma_linear':1-delta_index,'scalar_massless_speed_over_cpsi_linear':1-delta_index,
       'index_linear':1+delta_index,'deflection_angle_linear':angle,
       'beta_zero_deflection':s.factor(2*D0/impact),
       'time_convention':'All frequencies/speeds are in substrate t. The spatial gauges are related at linear order; isotropic h is the transverse scalar coefficient.'};emit()
    # Generate exact particle source by differentiating L_pp before the velocity series.
    ep=s.symbols('velocity_order',real=True);wx,wz=s.symbols('wx wz',real=True);vel=s.Matrix([ep*wx,0,ep*wz]);mp=s.symbols('m_particle',positive=True);amp=s.symbols('metric_amplitude',real=True)
    source=[]
    for i in range(10):
        h=sym([amp if l==i else 0 for l in range(6)]);nc=s.Matrix([amp if l+6==i else 0 for l in range(3)]);lapse=1+(amp if i==9 else 0)
        g=s.eye(3)+h;nv=g.inv()*nc
        lag=-mp*cm**2*s.sqrt(lapse*lapse-((vel+nv).T*g*(vel+nv))[0]/cm**2)
        source.append(s.simplify(s.diff(lag,amp).subs(amp,0)/mp))
    source=s.Matrix(source);J=change.T*source
    h0=Hb.subs({p2['b1']:0,p2['b2']:0,w:ep*k*wz})
    # All sourced helicities retained: TT, both transverse vectors, and constrained scalar block.
    lint=0;pieces={};solutions={}
    for name,ix in [('tensor',[0,1]),('vector',[6,7]),('scalar',[4,8,9])]:
        block=h0.extract(ix,ix);jj=J.extract(ix,[0]);sol=-block.inv()*jj
        energy=s.factor((jj.T*sol)[0]);expanded=s.factor(s.series(energy,ep,0,3).removeO())
        pieces[name]=expanded;lint+=expanded
        solutions[name]=[s.factor(s.series(v,ep,0,2).removeO()) for v in sol]
    lint=s.factor(lint);L0=s.factor(lint.subs(ep,0));corr=s.factor(s.diff(lint,ep,2).subs(ep,0)/2/L0)
    ax=s.factor(s.diff(corr,wx,2)/2);az=s.factor(s.diff(corr,wz,2)/2);aniso=s.factor(az-ax)
    position_isotropic=s.factor(ax+aniso/2);position_anisotropic=s.factor(-aniso/2)
    out['boosted_pair']={'source_per_mass_from_parent':source,'helicity_contributions_per_m1m2':pieces,'Lint_Fourier_per_m1m2':lint,
       'static_Fourier_factor':L0,'relative_kspace_w2':ax,'relative_kspace_w_dot_khat_squared':aniso,
       'relative_position_w2':position_isotropic,'relative_position_w_dot_rhat_squared':position_anisotropic,
       'fields_per_source_mass_first_order':solutions,
       'position_Lint_per_m1m2':s.factor(L0*k*k/(4*s.pi*r))*(1+position_isotropic*s.Symbol('w_squared')+position_anisotropic*s.Symbol('w_radial_squared')),
       'qualification':'Source worldlines are prescribed co-moving conserved sources. Singular parameter limits are not silently inverted; full time-gauge locus requires a time gauge and conserved source.'};emit()
    # Static spin: transverse shift equation generated from the Hessian.
    jx=s.symbols('j_transverse',real=True);shift=s.factor(-jx/Hb[6,6].subs(w,0))
    out['gravitomagnetism']={'transverse_shift_k':shift,'spin_current_definition':'j=-(1/2) J cross grad delta, giving integral x cross j = J',
       'spin_shift_coefficient_of_J_cross_r_over_r3':s.factor((shift/jx)*k*k/(8*s.pi)),
       'particle_slow_shift_coupling':s.series(source[6],ep,0,2).removeO()*s.Symbol('N_x')+s.series(source[8],ep,0,2).removeO()*s.Symbol('N_z'),
       'optical_shift_frequency':'omega=-N dot k + N_lapse c_gamma sqrt(gamma^ij k_i k_j); derived separately from the EM parent characteristic.'};emit()
    # Numeric static integral checks against both position Green functions and direct linear solves.
    checks=[]
    g4fun=s.lambdify((r,km),G4,modules=['scipy','numpy'])
    for distance in cfg['separations']:
        for cut in [0.01,0.04]:
            integral,err=quad(lambda q:1/q**3,cut,np.inf,weight='sin',wvar=distance,epsabs=1e-10,limit=400,limlst=300)
            analytic=float(g4fun(distance,cut));value=integral/(2*np.pi**2*distance)
            checks.append({'kind':'C1_IR_Fourier','r':distance,'k_min':cut,'analytic':analytic,'quadrature':value,'difference':value-analytic,'quad_error':err/(2*np.pi**2*distance)})
    sub={p2['M2']:1.2,p2['c2']:0.8,al:0.7,b:0.5}
    nfun=s.lambdify(k,nk.subs(sub),'numpy');nrf=s.lambdify(r,nr.subs(sub),'numpy')
    for distance in cfg['separations']:
        low,er=quad(lambda q:float(q*nfun(q)*np.sin(q*distance)),0,1,epsabs=1e-11)
        hi,er2=quad(lambda q:float(q*nfun(q)),1,np.inf,weight='sin',wvar=distance,epsabs=1e-11,limlst=300)
        val=(low+hi)/(2*np.pi**2*distance);truth=float(nrf(distance))
        checks.append({'kind':'C2_Yukawa_Fourier','r':distance,'analytic':truth,'quadrature':val,'difference':val-truth,'quad_error':(er+er2)/(2*np.pi**2*distance)})
    # Direct off-axis unreduced parent solve vs the derived co-moving series.
    nh=np.array([2,1,2],float)/3;ev=np.array([0.,0.,1.]);v=np.cross(ev,nh);V=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]]);O=np.eye(3)+V+V@V/(1+ev@nh)
    U=np.zeros((6,6))
    for j in range(6):
        rot=O@np.array(sym(np.eye(6)[j]),float)@O.T;U[:,j]=[rot[a,b] for a,b in PAIRS]
    C=np.zeros((10,10));C[:6,:6]=U;C[6:9,6:9]=O;C[9,9]=1;keep=[0,1,3,6,7,8,9];Pg=C[:,keep]
    pars={p2['M2']:1.2,p2['c2']:0.8,p2['UV']:1.6,p2['lam']:1.4,p2['alpha']:0.7,p2['b1']:0,p2['b2']:0}
    offH=c2_matrix(s.Matrix(list(map(s.Float,nh))),w,p2)[0];hof=s.lambdify(w,offH.subs(pars),'numpy')
    desired=s.lambdify((ep,wx,wz),lint.subs(pars).subs({k:1,cm:1.1}),'numpy')
    for speed in cfg['boost_steps']:
        wl=np.array([speed,0,0.6*speed]);wg=O@wl;gamma=1/np.sqrt(1-wg@wg/1.1**2)
        src=np.array([gamma*wg[i]*wg[j]*(0.5 if i==j else 1) for i,j in PAIRS]+list(gamma*wg)+[-1.1**2*gamma])
        hh=Pg.T@hof(nh@wg)@Pg;jj=Pg.T@src;sol=np.linalg.solve(hh,-jj);raw=float(jj@sol);pred=float(desired(1,speed,0.6*speed))
        checks.append({'kind':'off_axis_boost','speed':speed,'direct':raw,'series':pred,'difference':raw-pred,'equation_residual':float(np.max(np.abs(hh@sol+jj)))})
    # Independent damped angular Fourier integral for the anisotropic 1/k^2 term.
    for damp in [0.04,0.02]:
        distance=2.;wp=0.7;wt=0.4
        val,err=quad(lambda q:np.exp(-damp*q)*(wp**2*(spherical_jn(0,q*distance)-2*spherical_jn(2,q*distance))+wt**2*(spherical_jn(0,q*distance)+spherical_jn(2,q*distance)))/3,0,np.inf,epsabs=1e-10,limit=1000)
        val/=2*np.pi**2;limit=wt**2/(8*np.pi*distance)
        checks.append({'kind':'boost_tensor_Fourier_Abel','r':distance,'damping_length':damp,'integral':val,'undamped_limit':limit,'difference':val-limit,'quad_error':err/(2*np.pi**2)})
    out['checks']=checks;emit()
    if not all(np.isfinite(row.get('quadrature',row.get('direct',row.get('integral',0)))) for row in checks):raise RuntimeError('Nonfinite check; raw emitted.')

if __name__=='__main__':main()
