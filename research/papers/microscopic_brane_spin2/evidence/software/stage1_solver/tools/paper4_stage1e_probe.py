#!/usr/bin/env python3
"""Differentiate the supplied cavity energy and minimally coupled field actions."""
import argparse,itertools,json,functools
from pathlib import Path
import sympy as s
import numpy as np
from scipy.integrate import solve_ivp
from paper4_stage1e_foundations import enc

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit(k,v):
        out[k]=enc(v);a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    R,z,c,sg,J,al,p,q=s.symbols('R z c sigma0 J alpha_mode p q',positive=True);ss=s.symbols('s',real=True)
    E=sg*z**ss*R**p+J*al*c*z/R**q;eq=s.diff(E,R);Jbal=s.solve(eq,J)[0]
    radial=s.simplify(s.diff(E,R,2).subs(J,Jbal));rpower=s.simplify(-z*s.diff(eq,z).subs(J,Jbal)/(R*s.diff(eq,R).subs(J,Jbal)))
    alpha=s.simplify(z*s.diff(E,z).subs(J,Jbal)/E.subs(J,Jbal));om=al*c*z/R**q;clockalpha=s.simplify(z/om*(s.diff(om,z)+s.diff(om,R)*rpower*R/z))
    # Equilibrium power/amplitude follow by rearranging Jbal, which was solved from dE/dR.
    amp=s.simplify(Jbal.subs({R:1,z:1}));Req=(J/amp)**(1/(p+q))*z**rpower;Eeq=s.powsimp(E.subs(R,Req),force=True);omEq=s.powsimp(om.subs(R,Req),force=True);f=s.symbols('f')
    emit('virial_parent',{'energy':E,'dE_dR':eq,'equilibrium_J':Jbal,'radial_second_derivative_on_equilibrium':radial,'R_eq':Req,'E_rest':Eeq,'omega_clock':omEq,'radius_log_slope':rpower,'energy_log_slope':alpha,'clock_log_slope':clockalpha,'coordinate_inertia_as_stipulated':Eeq/(c*z)**2,'acceleration_coefficient_of_minus_c_local_grad_c_local':alpha,'gamma_opt':s.simplify(1/alpha-1),'gamma_eff':s.simplify((1-f)/alpha-1),'eta_clock':s.simplify((1-f)*clockalpha/alpha),'conditions':'p,q,sigma0,J,alpha_mode,c positive except s real; z=c_local/c>0; coordinate inertia is stipulated by the probe, not derived from translational dynamics of a wall.'})
    e,ph,ps,hp,hx=s.symbols('e Phi Psi h_plus h_cross',real=True);nx,ny,nz=s.symbols('N_x N_y N_z',real=True)
    et=s.diag(1,-1,-1,-1);dh=s.Matrix([[2*ph,-nx,-ny,-nz],[-nx,2*ps-hp,-hx,0],[-ny,-hx,2*ps+hp,0],[-nz,0,0,2*ps]])
    gi=et-e*et*dh*et;vol=1+e*s.trace(et*dh)/2;dt=s.Matrix(s.symbols('psi_d0:4'));Lpsi=s.series(vol*(dt.T*gi*dt)[0]/2,e,0,2).removeO()
    htt=s.Matrix([[hp,hx,0],[hx,-hp,0],[0,0,0]]);kv=s.Matrix([1,2,4]);kn=s.sqrt(kv.dot(kv));omega=s.symbols('omega');pv=s.Matrix([-omega,*kv]);Ldisp=(pv.T*gi*pv)[0]
    domega=s.simplify(-s.diff(Ldisp,e).subs({e:0,omega:kn})/s.diff(Ldisp,omega).subs({e:0,omega:kn}))
    av=s.Matrix(s.symbols('A0:4'));FF=pv*av.T-av*pv.T
    LEM=-vol*sum(gi[i,k]*gi[j,l]*FF[i,j]*FF[k,l] for i,j,k,l in itertools.product(range(4),repeat=4))/4
    LEM=s.series(LEM,e,0,2).removeO().expand();ME=s.hessian(LEM,list(av));ME0=ME.subs(e,0);ME1=s.diff(ME,e)
    trans=s.Matrix([list(v) for v in s.Matrix([list(kv)]).nullspace()]).T if False else s.Matrix.hstack(*s.Matrix([list(kv)]).nullspace())
    emb=s.zeros(4,2);emb[1:4,:]=trans
    photon_shift=(emb.T*(ME1.subs(omega,kn)+s.diff(ME0,omega).subs(omega,kn)*domega)*emb).applyfunc(s.simplify)
    emit('minimal_field_parents',{'metric_perturbation':dh,'inverse_metric_to_first_order':gi,'volume_to_first_order':vol,'scalar_expanded_parent':Lpsi,'Maxwell_expanded_parent_at_generic_k':LEM,'generic_k':kv,'scalar_frequency_shift':domega,'photon_transverse_basis':trans,'photon_two_polarization_frequency_shift_residual':photon_shift,'restoring_units':'Metric shift N has velocity units; result omega=c|k|(1+Phi+Psi-htt_nn/2)-N.k. All clocks are evaluated in substrate time t.'})
    # Exact separable cavity integrals: PEC electric mode components and Dirichlet scalar modes.
    xx=s.symbols('x',real=True)
    @functools.lru_cache(None)
    def integral(n,typ,m,ty2):
        f1=s.sin(n*s.pi*xx) if typ=='s' else s.cos(n*s.pi*xx);f2=s.sin(m*s.pi*xx) if ty2=='s' else s.cos(m*s.pi*xx)
        return s.integrate(f1*f2,(xx,0,1))
    def overlap(n,types,m,types2):return s.prod(integral(n[d],types[d],m[d],types2[d]) for d in range(3))
    ns=[(2,1,1),(1,2,1),(1,1,2)];om2=6*s.pi**2
    scalar=s.zeros(3)
    for ai,n in enumerate(ns):
        for bi,m in enumerate(ns):
            for i in range(3):
                for j in range(3):
                    ts=['s']*3;tt=['s']*3;ts[i]='c';tt[j]='c'
                    scalar[ai,bi]-=8*htt[i,j]*n[i]*m[j]*s.pi**2*overlap(n,tuple(ts),m,tuple(tt))
    scalar=scalar.applyfunc(s.simplify)
    modes=[]
    for n in ns:
        raw=s.Matrix([list(n)]).nullspace();v1=raw[0];v2=raw[1]-raw[1].dot(v1)/v1.dot(v1)*v1
        for v in [v1,v2]:modes.append((n,s.simplify(v/s.sqrt(v.dot(v))),s.Matrix(n).cross(v/s.sqrt(v.dot(v)))*s.pi))
    maxwell=s.zeros(6)
    for ai,(n,aa,ba) in enumerate(modes):
        for bi,(m,ab,bb) in enumerate(modes):
            for i in range(3):
                for j in range(3):
                    ta=tuple('c' if d==i else 's' for d in range(3));tb=tuple('c' if d==j else 's' for d in range(3));ua=tuple('s' if d==i else 'c' for d in range(3));ub=tuple('s' if d==j else 'c' for d in range(3))
                    maxwell[ai,bi]+=8*htt[i,j]*(ba[i]*bb[j]*overlap(n,ua,m,ub)+om2*aa[i]*ab[j]*overlap(n,ta,m,tb))
    maxwell=maxwell.applyfunc(s.simplify)
    emit('rigid_coordinate_cavities',{'L0_normalization':'Matrices use L0=1; all delta omega^2 scale as L0^-2. Fractional shifts are matrix/(2 omega0^2).','scalar_mode_triplet':ns,'omega0_squared':om2,'PhiPsi_fractional_shift':s.simplify(domega.subs({nx:0,ny:0,nz:0,hp:0,hx:0})/kn),'scalar_TT_delta_omega2_matrix':scalar,'Maxwell_PEC_modes':[{'n':n,'polarization':v} for n,v,b in modes],'Maxwell_TT_delta_omega2_matrix':maxwell,'scalar_plus_fractional_eigenvalues':{str(s.simplify(v/(2*om2))):m for v,m in scalar.subs({hp:1,hx:0}).eigenvals().items()},'scalar_cross_fractional_eigenvalues':{str(s.simplify(v/(2*om2))):m for v,m in scalar.subs({hp:0,hx:1}).eigenvals().items()},'Maxwell_plus_fractional_eigenvalues':{str(s.simplify(v/(2*om2))):m for v,m in maxwell.subs({hp:1,hx:0}).eigenvals().items()},'Maxwell_cross_fractional_eigenvalues':{str(s.simplify(v/(2*om2))):m for v,m in maxwell.subs({hp:0,hx:1}).eigenvals().items()},'scope':'Long GW wavelength relative to L0 and slow mode evolution; passing +/cross amplitude may be inserted as its local time-dependent value. Rigid coordinate walls are stipulated.'})
    # Shift circulation obtained by integrating the linear shift around a square.
    Om,side,pathc,cc,mode=s.symbols('Omega_N side circulation c mode',positive=True);tt=s.symbols('t',real=True);vertices=[s.Matrix([-side/2,-side/2]),s.Matrix([side/2,-side/2]),s.Matrix([side/2,side/2]),s.Matrix([-side/2,side/2])];circ=0
    for i in range(4):
        path=vertices[i]+tt*(vertices[(i+1)%4]-vertices[i]);Nv=s.Matrix([-Om*path[1],Om*path[0]]);circ+=s.integrate(Nv.dot(s.diff(path,tt)),(tt,0,1))
    length=4*side;wp=2*s.pi*mode/(length/cc+e*pathc/cc**2);wm=2*s.pi*mode/(length/cc-e*pathc/cc**2)
    emit('shift_and_Sagnac',{'linear_shift':'N=(-Omega_N*y,Omega_N*x,0)','square_circulation':s.simplify(circ),'counterprop_frequency_difference_linear':s.diff(wp-wm,e).subs(e,0),'roundtrip_time_difference_linear':2*pathc/cc**2,'constant_shift_circulation':0,'constant_shift_standing_mode':'Opposite legs cancel at first order; individual travelling waves have -N.k.','shift_dimension':'[N]=L/T; positive circulation gives longer forward coordinate transit time.'})
    # Direct Hamilton ray integration and impulses delivered to the fixed-coordinate walls.
    rows=[]
    for prep in cfg['bouncing_cases']:
        pp,qq,sss=prep['p'],prep['q'],prep['s'];R0=1.;Er=1.;Ewave=pp/qq;Et=Er+Ewave;alpha_num=(pp+sss*qq)/(pp+qq)
        for grad in cfg['gradients']:
            xcur=-R0;pc=Ewave/(1+grad*xcur);total_t=0.;impulse=0.;maxE=0.
            for leg in range(cfg['legs']):
                target=R0 if pc>0 else -R0
                def fun(t,state):return [(1+grad*state[0])*np.sign(state[1]),-grad*abs(state[1])]
                def event(t,state):return state[0]-target
                event.terminal=True;event.direction=1 if pc>0 else -1
                sol=solve_ivp(fun,(0,4*R0/(1-abs(grad)*R0)),[xcur,pc],events=event,rtol=2e-12,atol=2e-13,method='DOP853',max_step=.05)
                if not len(sol.t_events[0]):
                    emit('ray_incomplete',{'case':prep,'gradient':grad,'state':sol.y[:,-1].tolist()});raise RuntimeError('Ray wall event missing; raw state emitted.')
                xcur=float(sol.y[0,-1]);pc=float(sol.y[1,-1]);total_t+=float(sol.t[-1]);impulse+=2*pc;maxE=max(maxE,float(np.max(np.abs((1+grad*sol.y[0])*np.abs(sol.y[1])-Ewave))));pc=-pc
            force_wave=impulse/total_t;force_rim=-sss*Er*grad;acc=(force_wave+force_rim)/Et;expected=-alpha_num*grad
            rows.append({'p':pp,'q':qq,'s':sss,'gradient':grad,'legs':cfg['legs'],'wave_energy':Ewave,'rim_energy':Er,'elapsed_substrate_t':total_t,'wall_impulse':impulse,'wave_force':force_wave,'rim_force_from_parent':force_rim,'measured_acceleration_with_stipulated_inertia':acc,'parent_energy_gradient_prediction':expected,'ratio':acc/expected,'max_ray_Hamiltonian_error':maxE})
    emit('bouncing_ray_checks',rows)
    if not all(np.isfinite(r['ratio']) for r in rows):raise RuntimeError('Nonfinite raw ray result.')
if __name__=='__main__':main()
