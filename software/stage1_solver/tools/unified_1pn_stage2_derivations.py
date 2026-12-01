"""New derivations from parent functionals; saved-data comparators, no Stage 1 replay.
No expected physics values are acceptance tests. All amplitudes evolve in t.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import sympy as s
from scipy import special


def symbolic(emit):
    G,T,H,alpha,c,m1,m2,r,lam=s.symbols('G T_H H0 alpha_H c m1 m2 r lambda_H',positive=True)
    # Flux integral of the linearized Euler-Lagrange equation fixes the Green coefficient.
    amp=s.symbols('A_eta');eta=-amp/r
    flux=s.simplify(4*s.pi*r*r*s.diff(eta,r))
    A=s.solve(s.Eq(T*flux,lam*m1/H),amp)[0]
    coupling=s.solve(s.Eq(alpha*(-A/r)/H,-2*G*m1/(r*c*c)),lam)[0]
    pair=s.simplify(lam*m2*(-A/r)/H);force=s.diff(pair,r)
    beta=s.symbols('beta_tension',positive=True)
    ratio=s.simplify((force/(G*m1*m2/r**2)).subs(lam,coupling))
    emit('slab_from_functional',EL_linear='-T_H laplacian eta + lambda_H rho_matter/H0',flux=str(flux),A_eta=str(A),lambda_H=str(coupling),pair_energy=str(pair),attraction_magnitude=str(force),force_ratio=str(ratio),force_ratio_beta=str(s.simplify(ratio.subs(T,beta*c**4/(4*s.pi*G*H**2)))))

    # Invert the quadratic field kernel and retain O(omega^2/c_s^2).
    K,w,cs,kap,epsilon=s.symbols('K omega c_s kappa epsilon',positive=True)
    inv=s.series(1/(K**2-epsilon*w*w/cs**2),epsilon,0,2).removeO()
    x=s.symbols('x y z',real=True);xx=s.Matrix(x);rr=s.sqrt(xx.dot(xx))
    v1=s.Matrix(s.symbols('v1x v1y v1z',real=True));v2=s.Matrix(s.symbols('v2x v2y v2z',real=True))
    green=1/(4*s.pi*rr);bih=-rr/(8*s.pi)
    kernel=-s.hessian(bih,x)
    # L_on-shell=+2pi G J K^-1 J. Two cross terms, no independent pair weights.
    j1=m1*(1+epsilon*kap*v1.dot(v1)/(2*c*c));j2=m2*(1+epsilon*kap*v2.dot(v2)/(2*c*c))
    L0=s.series(4*s.pi*G*j1*j2*green,epsilon,0,2).removeO()
    Lret=4*s.pi*G*m1*m2*(v1.T*kernel*v2)[0]/cs**2
    Lpair=s.simplify(L0+epsilon*Lret)
    speed,phi,m=s.symbols('v phi m',real=True)
    parent=-m*c*c*(1+epsilon*phi/c**2)*s.sqrt(1-epsilon*speed**2/c**2)
    expansion=s.series(parent,epsilon,0,3).removeO()
    scalar_charge=s.simplify(-s.diff(expansion,phi)/(m*epsilon))
    s1_j1=m1*(1-epsilon*v1.dot(v1)/(2*c*c));s1_j2=m2*(1-epsilon*v2.dot(v2)/(2*c*c))
    S1pair=s.series(4*s.pi*G*s1_j1*s1_j2*green,epsilon,0,2).removeO()+epsilon*Lret.subs(cs,c)
    emit('scalar_field_elimination',inverse_kernel_series=str(inv),laplacian_green=str(s.simplify(sum(s.diff(green,xi,2) for xi in x))),laplacian_biharmonic=str(s.simplify(sum(s.diff(bih,xi,2) for xi in x))),derivative_kernel=str(kernel),L_pair=str(Lpair),S1_particle_expansion=str(expansion),S1_source_weight=str(scalar_charge),S2_minus_S1=str(s.simplify(Lpair.subs({kap:-1,cs:c})-S1pair)),scope='Conservative near-zone Fokker elimination; point self terms absorbed into isolated masses, dissipative terms excluded at 1PN.')
    vx,vy,vz,wx,wy,wz=s.symbols('vx vy vz wx wy wz',real=True);v=s.Matrix([vx,vy,vz]);ww=s.Matrix([wx,wy,wz]);mass=m1+m2
    red=s.simplify((Lpair-S1pair).coeff(epsilon)) if False else s.diff(Lpair-S1pair,epsilon).subs(epsilon,0)
    subs={x[0]:0,x[1]:0,x[2]:r,**dict(zip(v1,ww+m2/mass*v)),**dict(zip(v2,ww-m1/mass*v))}
    boosted=s.expand(red.subs(subs,simultaneous=True));atrest=boosted.subs({wx:0,wy:0,wz:0})
    emit('boost_substitution',Delta_L_w=str(s.factor((boosted-atrest)*r*c*c/(G*m1*m2))),coordinate_choice='n=z; Delta is S2 minus S1 after the same velocity substitution, with its w=0 term subtracted')

    # General relative Hamiltonian, orbital averages obtained by contour residues.
    a,mu,gm,e,z=s.symbols('a mu GM e z',positive=True);j=s.symbols('j',positive=True)
    root=(1-j)/e;other=(1+j)/e
    contour=1-e*(z+1/z)/2
    residues=[s.Integer(1)]
    for order in [1,2]:
        analytic=(-2/e)**order*z**(order-1)/(z-other)**order
        residue=s.diff(analytic,z,order-1).subs(z,root)/s.factorial(order-1)
        residues.append(s.simplify(residue))
    invr=[residues[n-1]/a**n for n in [1,2,3]]
    avp4=mu**4*gm**2*(4*invr[1]-4*invr[0]/a+1/a**2)
    avp2r=mu**2*gm*(2*invr[1]-invr[0]/a)
    avpn2r=mu**2*gm*(2*invr[1]-invr[0]/a-a*j*j*invr[2])
    AA,BB,CC,DD,LD,JD=s.symbols('A B C D Lambda_D J_D',real=True)
    avH=-(AA*avp4/mu**3+BB*gm*avp2r/mu+CC*gm*avpn2r/mu+DD*gm*gm*mu*invr[1])/c**2
    hD=s.simplify(avH.subs({a:LD**2/(mu**2*gm),j:JD/LD}))
    precession=s.diff(hD,JD)*2*s.pi*LD**3/(mu**3*gm**2)
    ratio=s.simplify(precession/(6*s.pi*mu**2*gm**2/(c**2*JD**2)))
    # Relative velocity coefficients are read from the eliminated pair functional, not supplied.
    relative=Lpair.subs({x[0]:0,x[1]:0,x[2]:r,**dict(zip(v1,m2/mass*v)),**dict(zip(v2,-m1/mass*v))},simultaneous=True)
    Lrel1=s.diff(relative,epsilon).subs(epsilon,0)
    Bscalar=s.simplify(s.diff(Lrel1,vx,2)*r*c*c/(2*G*m1*m2));Cscalar=s.simplify((s.diff(Lrel1,vz,2)-s.diff(Lrel1,vx,2))*r*c*c/(2*G*m1*m2))
    free4=(m1*(m2/mass)**4+m2*(m1/mass)**4)/8/(m1*m2/mass)
    eta=s.symbols('eta',real=True);f=s.symbols('f_sc',real=True)
    scalar_ratio=s.simplify(ratio.subs({AA:free4,BB:Bscalar,CC:Cscalar,DD:0}))
    # EH and scalar-tensor PN metric coefficients are declared reference inputs.
    gamma,beta_ppn=s.symbols('gamma_PPN beta_PPN');ABCmetric={AA:(1-3*eta)/8,BB:gamma+s.Rational(1,2)+eta/2,CC:eta/2,DD:s.Rational(1,2)-beta_ppn}
    metricratio=s.simplify(ratio.subs(ABCmetric))
    emit('Delaunay_from_contour',contour_residues=[str(q) for q in residues],averaged_H=str(s.simplify(avH)),Delaunay_H=str(hD),precession_over_GR=str(ratio),scalar_A=str(s.factor(free4)),scalar_B=str(Bscalar),scalar_C=str(Cscalar),scalar_D=0,S1_ratio=str(s.simplify(scalar_ratio.subs({kap:-1,cs:c}))),S2_ratio=str(s.factor(scalar_ratio)),metric_ratio=str(metricratio),T2_EH=str(metricratio.subs({gamma:1,beta_ppn:1})),linear_beta0=str(metricratio.subs({gamma:1,beta_ppn:0})),T3b=str(s.expand(metricratio.subs({gamma:1-2*f,beta_ppn:1-f*f/2}))),scope='D=0 only in the S scalar models; beta=1/2 for their metric S1 representative. EH/PPN coefficients are declared inputs; the averaging operation is derived.')


def spin2(emit):
    # Full four-dimensional bilinear at paired Fourier momenta. Signature +---.
    w,k=s.symbols('omega k',real=True);a1,a2,a3,a4=s.symbols('a1 a2 a3 a4',real=True);m1,m2=s.symbols('m1sq m2sq',real=True)
    names='n shift q p ux zx uy zy plus cross';v=s.symbols(names,real=True);n,b,q,p,ux,zx,uy,zy,plus,cross=v
    h=s.Matrix([[n,ux,uy,b],[ux,p+plus/s.sqrt(2),cross/s.sqrt(2),zx],[uy,cross/s.sqrt(2),p-plus/s.sqrt(2),zy],[b,zx,zy,q]])
    met=s.diag(1,-1,-1,-1);hu=met*h*met;pc=s.Matrix([w,0,0,k]);p2=(pc.T*met*pc)[0];tr=s.trace(met*h);div=hu*pc
    contraction=sum(h[i,j]*hu[i,j] for i in range(4) for j in range(4))
    # Mass normalization chosen so physical tensor pole is p^2=m1sq.
    L=s.expand(a1*p2*contraction/4-a2*(div.T*met*div)[0]/2+a3*tr*pc.dot(div)/2-a4*p2*tr**2/4-m1*contraction/4+m2*tr**2/4)
    full=s.hessian(L,v);S=full[:4,:4];V=full[4:6,4:6];T=full[8:10,8:10]
    emit('spin2_unreduced_4D',basis=names.split(),L=str(L),scalar_matrix=str(S),vector_matrix=str(V),tensor_matrix=str(T),scalar_time_kinetic=str(S.diff(w,2)/2),scalar_potential=str(S.subs(w,0)),scalar_mixed_w=str(S.diff(w).subs(w,0)),vector_time_kinetic=str(V.diff(w,2)/2),vector_potential=str(V.subs(w,0)),mass_convention='L_mass=-(m1sq h_mn h^mn - m2sq h^2)/4; tensor omega^2=k^2+m1sq; derivatives paired at opposite Fourier momenta, no half factor in mixed terms.')
    fp={a1:1,a2:1,a3:1,a4:1}
    eps=s.symbols('epsilon',real=True);W=s.symbols('omega2',real=True)
    massless=S.subs({**fp,m1:0,m2:0});gauge=massless.extract([0,3],[0,3])
    emit('massless_FP_constraints',full_scalar_rank=massless.rank(),scalar_gauge_n_p=str(gauge),gauge_det=str(s.factor(gauge.det())),vector_matrix=str(V.subs({**fp,m1:0,m2:0})),tensor_matrix=str(T.subs({**fp,m1:0,m2:0})),scope='Scalar gauge shift=q=0; remaining n,p are constraints, not propagating poles. Vector constraint removes its longitudinal partner; two TT poles remain.')
    td=S.subs({**fp,a4:1+eps,m1:0,m2:0}).extract([0,1,3],[0,1,3]);tracevec=s.Matrix([1,0,-2]);tdprop=s.factor((tracevec.T*td.inv()*tracevec)[0]);res=s.simplify(s.limit((w*w-k*k)*tdprop,w,k))
    emit('TDiff_trace_from_4D',gauge='q=0 fixes the remaining scalar TDiff gauge',matrix=str(td),determinant=str(s.factor(td.det())),trace_propagator=str(tdprop),trace_residue=str(res),residue_eps_plus01=str(res.subs(eps,s.Rational(1,10))),residue_eps_minus01=str(res.subs(eps,-s.Rational(1,10))))
    va=V.subs({a1:1,a2:0,a3:1,a4:1,m1:0,m2:0})
    emit('vector_detuning_from_4D',matrix=str(va),kinetic_eigenvalues=[str(z) for z in (va.diff(w,2)/2).eigenvals()],inverse=str(va.inv()),determinant=str(s.factor(va.det())))
    massive=S.subs(fp);det=s.factor(massive.det());prop=s.factor(massive.inv()[3,3])
    emit('massive_general_from_4D',determinant=str(det),transverse_scalar_propagator=str(prop),tensor_matrix=str(T.subs(fp)))
    for mm in [s.Rational(9,10),s.Integer(1),s.Rational(11,10)]:
        matrix=massive.subs({m1:1,m2:mm,k:1});d=s.factor(matrix.det().subs(w*w,W));pr=s.factor(prop.subs({m1:1,m2:mm,k:1}).subs(w*w,W));roots=s.solve(d,W)
        emit('massive_poles',m1sq=1,m2sq=float(mm),k=1,determinant=str(d),poles=[str(z) for z in roots],numeric_poles=[float(z) for z in roots],p_scalar_propagator=str(pr),p_scalar_residues=[str(s.limit((W-z)*pr,W,z)) for z in roots],scope='Residues use p=(hxx+hyy)/2; positive healthy scalar residue, negative ghost. Negative omega^2 also denotes tachyonic growth; do not infer poles from kinetic Hessian alone.')
    # Saturate inverse operators with a conserved source at nonzero k.
    t00,txx,tyy,txy=s.symbols('T00 Txx Tyy Txy',real=True)
    ts=s.Matrix([[t00,0,0,-w*t00/k],[0,txx,txy,0],[0,txy,tyy,0],[-w*t00/k,0,0,w*w*t00/k**2]])
    J=s.Matrix([s.diff(sum(h[i,j]*ts[i,j] for i in range(4) for j in range(4)),vv) for vv in v])
    conserved=ts*pc
    gf=(div-met*pc*tr/2);Lg=L.subs({**fp,m1:0,m2:0})+(gf.T*met*gf)[0]/2
    Kg=s.hessian(Lg,v);Km=full.subs({**fp,m2:m1});sat0=s.factor((J.T*Kg.inv()*J)[0]);satm=s.factor((J.T*Km.inv()*J)[0])
    TT=sum(ts[i,j]*(met*ts*met)[i,j] for i in range(4) for j in range(4));trace=s.trace(met*ts);aa,bb=s.symbols('aa bb')
    def weights(sat,den):
        poly=s.Poly(s.expand(s.cancel(sat*den)-aa*TT-bb*trace**2),t00,txx,tyy,txy)
        return s.solve(poly.coeffs(),[aa,bb],dict=True)[0]
    w0=weights(sat0,p2);wm=weights(satm,p2-m1)
    light=s.simplify((1+w0[bb]/w0[aa])/(1+wm[bb]/wm[aa]))
    emit('conserved_propagator_contractions',conservation=[str(s.simplify(x)) for x in conserved],massless_weights={str(k):str(z) for k,z in w0.items()},massive_weights={str(k):str(z) for k,z in wm.items()},massless_trace_ratio=str(w0[bb]/w0[aa]),massive_trace_ratio=str(wm[bb]/wm[aa]),Newton_normalized_light_ratio=str(light),gamma_PPN=str(2*light-1))


def continuum(cfg,emit):
    d=json.loads(Path(cfg['stage1_quadrupole']).read_text());rows=d['rows'];get=lambda name:next(r for r in rows if r['test']==name)
    fits=get('detector_fits')['fits'];old=get('radiation_summary');r,k,sig=s.symbols('r k sigma',positive=True)
    # Exact outgoing Gaussian Helmholtz convolution (e^{-i omega t}).
    F=s.exp(-sig**2*k**2/2)/(8*s.pi*r)*(s.exp(s.I*k*r)*s.erfc((-r-s.I*k*sig**2)/(s.sqrt(2)*sig))-s.exp(-s.I*k*r)*s.erfc((r-s.I*k*sig**2)/(s.sqrt(2)*sig)))
    A=s.erf(r/(s.sqrt(2)*sig))/(4*s.pi*r)
    C=((r+sig**2/r)*s.erf(r/(s.sqrt(2)*sig))+s.sqrt(2/s.pi)*sig*s.exp(-r*r/(2*sig**2)))/(8*s.pi)
    F2=(A-F)/k**2;F4=C/k**2-F2/k**2
    radial=F-2*s.diff(F2,r)/r+s.diff(F4,r,2)/r**2-s.diff(F4,r)/r**3
    fn=s.lambdify((r,k,sig),radial,modules=[{'erfc':special.erfc,'erf':special.erf},'numpy'],cse=True)
    sigma=d['config']['sigma'];omega=d['config']['omega'];cg=d['config']['c_gw'];dt=d['config']['dt'];kk=omega/cg
    output=[]
    for radius in [64.,88.,96.,112.]:
        value=complex(fn(radius,kk,sigma));far=np.exp(-sigma*sigma*kk*kk/2)/(4*np.pi*radius)
        oldfit=next((z for z in fits if z['r']==radius),None)
        newamp=8*np.pi*d['config']['G']*d['config']['I0']*omega**2/cg**4*abs(value)
        output.append({'r':radius,'radial_kernel_real':value.real,'radial_kernel_imag':value.imag,'continuum_over_far':abs(value)/far,'polar_amplitude':newamp,'measured_over_continuum':oldfit['plus_amplitude']/newamp if radius!=96 else None})
    axis=[q for q in output if q['r']!=96];exponent=np.polyfit(np.log([q['r'] for q in axis]),np.log([q['polar_amplitude'] for q in axis]),1)[0]
    cp=next(q['continuum_over_far']**2 for q in output if q['r']==96)
    emit('continuum_TT_nearzone',radial_projection=str(radial),radial_values=output,continuum_exponent=float(exponent),saved_exponent=old['radius_amplitude_exponent'],continuum_angular_power_over_quad=cp,saved_detector_over_continuum=old['TT_detector_over_quad']/cp,scope='Exact whole-space Gaussian steady-state transverse strain contraction of the spatial TT projector; no fitting to saved amplitudes, no new PDE.')
    speeds=np.array([1,np.sqrt(1+.3/2),np.sqrt(1+2*.3/3)]);point=np.array([1,1,.5])/speeds**3;finite=point*np.exp(-sigma**2*kk**2*(1/speeds**2-1))
    kd=2/dt*np.tan(omega*dt/2)/cg
    emit('source_width_and_midpoint',point_channel_ratios=point.tolist(),point_extra_total=float(sum(point[1:])),finite_channel_ratios=finite.tolist(),midpoint_k=float(kd),fractional_k_shift=float(kd/kk-1),form_factor_power_ratio=float(np.exp(-sigma*sigma*(kd*kd-kk*kk))),scope='Form-factor shift alone is not the full midpoint power correction.')
    times=np.array([h['t'] for h in d['history']]);hp=np.array([h['plus'] for h in d['history']]);hx=np.array([h['cross'] for h in d['history']])
    for idx,radius in enumerate(d['config']['radii']):
        mask=times<radius/cg;early=times<(radius-3*sigma)/cg;norm=fits[idx]['plus_amplitude']
        emit('TT_prearrival',r=radius,max_abs_before_center_arrival=float(np.max(abs(hp[mask,idx]))),fraction_of_fitted_amplitude=float(np.max(abs(hp[mask,idx]))/norm),before_center_minus_3sigma_fraction=float(np.max(abs(hp[early,idx]))/norm),scope='Spatial TT projection is nonlocal; this field alone is not a local causal tidal observable. Gaussian source also has noncompact tails.')
    for start in [154.,160.]:
        mask=times>=start;mat=np.array([np.cos(omega*times[mask]),np.sin(omega*times[mask]),np.ones(sum(mask))]).T;amps=[]
        for fields in [hp,hx]:
            co=np.linalg.lstsq(mat,fields[mask],rcond=None)[0];amps.append(np.hypot(co[0],co[1]))
        base=np.array([[q['plus_amplitude'] for q in fits],[q['cross_amplitude'] for q in fits]])
        absolute=np.max(abs(np.array(amps)-base));fraction=np.max(abs(np.array(amps)-base)/np.maximum(base,1e-30))
        emit('saved_window_shift',start=start,end=float(times[-1]),max_amplitude_absolute_change=float(absolute),max_relative_change=float(fraction),polar_plus_relative_change=(amps[0][:3]/base[0,:3]-1).tolist(),scope='Saved-data fit only; shifted windows need not each span a cycle, and agreement is not an independent resolution study.')


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());rows=[]
    def emit(test,**kw):
        row={'test':test,**kw};rows.append(row);print(json.dumps(row),flush=True)
        a.output.write_text(json.dumps({'config':cfg,'rows':rows},indent=2)+'\n')
    symbolic(emit);spin2(emit);continuum(cfg,emit)
    out={'base_commit':cfg['base_commit'],'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'dependency_sha256':{cfg['stage1_quadrupole']:hashlib.sha256(Path(cfg['stage1_quadrupole']).read_bytes()).hexdigest()},'config':cfg,'rows':rows}
    a.output.write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':main()
