"""M1: derive momenta from a carrier, isotropic NG strings and a neutral cavity.
No production data. Reserved M3 mouths are not evaluated here.
"""
import argparse,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_jacobi,eval_legendre
from scipy.linalg import eigh
import sympy as sp

def cavity(order):
    zr,wr=leggauss(64);r=(zr+1)/2;wr=wr/2;mu,wm=leggauss(64)
    rr=r[:,None];mm=mu[None,:];weight=(2*np.pi*rr**2*wr[:,None]*wm[None,:]).ravel()
    f=[];dr=[];dm=[]
    for ell in range(0,order+1,2):
        P=eval_legendre(ell,mm);Pd=0*mm if ell==0 else ell*(mm*P-eval_legendre(ell-1,mm))/(mm*mm-1)
        for n in range(order):
            J=eval_jacobi(n,2,ell+.5,2*rr*rr-1)
            Jd=0*rr if n==0 else 2*rr*(n+ell+3.5)*eval_jacobi(n-1,3,ell+1.5,2*rr*rr-1)
            rad=rr**ell*(1-rr*rr)*J
            rd=((ell*rr**(ell-1)*(1-rr*rr) if ell else 0)-2*rr**(ell+1))*J+rr**ell*(1-rr*rr)*Jd
            f.append((rad*P).ravel());dr.append((rd*P).ravel());dm.append((rad*Pd).ravel())
    f=np.array(f);dr=np.array(dr);dm=np.array(dm);rflat=np.broadcast_to(rr,(64,64)).ravel();mflat=np.broadcast_to(mm,(64,64)).ravel()
    dx=dr*mflat+dm*(1-mflat*mflat)/rflat
    mass=(f*weight)@f.T;K=(dr*weight)@dr.T+(dm*(weight*(1-mflat*mflat)/rflat**2))@dm.T;Kx=(dx*weight)@dx.T
    def eigen(slope):
        vals,vec=eigh(K+(slope-1)*Kx,mass,subset_by_index=[0,0]);v=vec[:,0]
        return float(vals[0]),float(v@Kx@v)
    return eigen

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();cfg=json.loads(args.input.read_text());rows=[]
    def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
    Ef,Er,Ei,cs,cg,cw,c,u,s=sp.symbols('E_f E_r E_i c_s c_gamma c_w c u s',positive=True)
    M=sp.Rational(2,3)*Ef/cs**2+sp.Rational(2,3)*Er/cw**2+sp.Rational(4,3)*Ei/cg**2
    emit(test='symbolic_mass',canonical_mass=str(M),shape_derivative=str((Ef+Er-Ei)/3),equal_speed_virial_difference=str(sp.simplify((M-(Ef+Er+Ei)/c**2).subs({cs:c,cg:c,cw:c,Ei:Ef+Er}))),unequal_speed_virial_difference=str(sp.factor((M-(Ef+Er+Ei)/c**2).subs(Ei,Ef+Er))),individual_contracted_pullback_warning='d L(u,s(u))/du includes L_s ds/du; canonical sector momentum is partial_u L at fixed shape. The chain terms cancel only in the full virial sum.')
    # Fixed-potential Gaussian two-source static energy; far-field mutual kernel is 1/(4*pi*d).
    R1,R2,d,rho,Delta=sp.symbols('R1 R2 d rho Delta',positive=True);J=sp.Matrix([[1/(4*sp.pi*R1),1/(4*sp.pi*d)],[1/(4*sp.pi*d),1/(4*sp.pi*R2)]])
    V=sp.factor(rho*Delta**2*(sp.ones(1,2)*J.inv()*sp.ones(2,1))[0]/2);z=sp.symbols('z');far=sp.series(V.subs(d,1/z),z,0,2)
    v1,v2,m1,m2=sp.symbols('v1 v2 m1 m2');force=sp.diff(V,d)
    Hdot=sp.simplify(m1*v1*(force/m1)+m2*v2*(-force/m2)+sp.diff(V,d)*(v2-v1))
    emit(test='noether',fixed_drop_pair_energy=str(V),far_expansion_variable_z_equals_1_over_d=str(far),leading_pair_Hdot_from_EL=str(Hdot),exact_identity='dH/dt=sum_A qdot_A*(d/dt L_qdot_A-L_q_A)-L_t plus field boundary flux; autonomous full action conserves global H. Source multiplier contribution to H vanishes on <phi>-Phi_b-Delta=0.',wave_equation_sign='Given +D<phi> action implies (cs^-2 partial_t^2 - laplacian) phi = +D f/rho. The requested M3B equation has the opposite sign; use the action-derived sign for inward flow v=grad(phi).')
    R=cfg['m1_radius'];aa=2*np.pi*cfg['rho_3']*cfg['delta_phi']**2;Ef0=aa*R
    zz,ww=leggauss(128);mu=(zz+1)/2;weights=ww/2
    avg=lambda f:float(weights@f)
    for order in cfg['mode_orders']:
        eigen=cavity(order);lam0,kx0=eigen(1.)
        emit(test='neutral_mode',order=order,lambda0=lam0,laplacian_ground_pi_squared=float(np.pi**2),x_gradient_fraction=kx0/lam0)
        for sigma in cfg['rim_ratios']:
            Er0=sigma*Ef0;Ei0=Ef0+Er0;E0=Ef0+Er0+Ei0
            for cs0 in cfg['sound_speeds']:
                cg0=cfg['c_gamma'];cw0=cfg['c_w'];c0=cfg['c_reference']
                def sectors(speed,shape):
                    beta= speed**2/cs0**2;A=1+(shape**2-1)*mu**2
                    j=avg(1/((1-beta*mu**2)*np.sqrt(A)));I=avg(mu**2/((1-beta*mu**2)**2*np.sqrt(A)))
                    pf=2*Ef0*I/(cs0**2*j*j);lf=-Ef0/j;hf=Ef0*avg((1+beta*mu**2)/((1-beta*mu**2)**2*np.sqrt(A)))/(j*j)
                    Q=np.sqrt(shape**2*mu**2+(1-speed**2/cw0**2)*(1-mu**2));lr=-Er0*avg(Q);pr=Er0*avg((1-mu**2)/Q)/cw0**2;hr=speed**2*pr-lr
                    Ag=1-speed**2/cg0**2;lam,kx=eigen(Ag/shape**2);ratio=np.sqrt(Ag*lam/lam0)
                    li=-Ei0*ratio;pi=Ei0*(lam+Ag*kx/shape**2)/(cg0**2*np.sqrt(Ag*lam*lam0));hi=speed**2*pi-li
                    return dict(flow=dict(L=lf,H=hf,P_over_u=pf),rim=dict(L=lr,H=hr,P_over_u=pr),internal=dict(L=li,H=hi,P_over_u=pi))
                rest=sectors(0.,1.);mass=sum(v['P_over_u'] for v in rest.values())
                stress_flow=Ef0*avg(2*mu**2-1);stress_rim=-Er0*avg(mu**2);stress_internal=Ei0*kx0/lam0
                eps=1e-5;shape_deriv=(sum(v['H'] for v in sectors(0.,1+eps).values())-sum(v['H'] for v in sectors(0.,1-eps).values()))/(2*eps)
                emit(test='rest_closure',order=order,sigma=sigma,R=R,c_s=cs0,c_gamma=cg0,c_w=cw0,c_reference=c0,E_flow=Ef0,E_rim=Er0,E_int=Ei0,E_total=E0,sectors=rest,M_canonical=mass,E_over_c2=E0/c0**2,closure_fraction=mass/(E0/c0**2)-1,shape_energy_derivative=shape_deriv,stress_flow=stress_flow,stress_rim=stress_rim,stress_internal=stress_internal,total_integrated_stress=stress_flow+stress_rim+stress_internal)
                for profile in ('uncontracted','ellipsoidal'):
                    records=[]
                    for speed in cfg['tow_speeds']:
                        shape=1. if profile=='uncontracted' else np.sqrt(1-speed**2/c0**2);parts=sectors(speed,shape);H=sum(v['H'] for v in parts.values());L=sum(v['L'] for v in parts.values());P=sum(v['P_over_u'] for v in parts.values());Me=2*(H-E0)/speed**2;Ml=2*(L+E0)/speed**2
                        rec=dict(test='boost',order=order,sigma=sigma,c_s=cs0,c_gamma=cg0,c_w=cw0,c_reference=c0,profile=profile,u=speed,shape=shape,sectors=parts,M_canonical=P,M_energy=Me,M_Lagrangian=Ml,H=H,L=L,Legendre_residual=H-(speed**2*P-L));emit(**rec);records.append(rec)
                    emit(test='zero_speed_extrapolation',order=order,sigma=sigma,c_s=cs0,profile=profile,**{key:float(np.polyfit([r['u']**2 for r in records],[r[key] for r in records],2)[-1]) for key in ('M_canonical','M_energy','M_Lagrangian')})
    D=4*np.pi*cfg['rho_3']*cfg['delta_phi']*R;U=cfg['probe_stream'];normalization=avg(np.ones_like(mu))
    # Uniform bulk reference phase is an explicit probe extension, not inferred from constant Delta.
    for Us,Ub,v in ((U,0.,0.),(0.,U,0.),(-U,-U,0.),(0.,0.,U)):
        Fbrane=D*Us*normalization;Fbulk=-D*Ub;self_force=0.
        emit(test='port_recoil',U_s=Us,U_b=Ub,mouth_velocity=v,D=D,C_brane=Fbrane/Us if Us else None,F_brane=Fbrane,F_bulk=Fbulk,F_total=Fbrane+Fbulk+self_force,steady_self_force=self_force,holding_force=-(Fbrane+Fbulk),port_law=cfg['bulk_probe_law'],balance_scope='Action derivatives; uniform self translation has an odd self-force integrand. Physical receiver is not solved.')
    emit(test='tow_superposition',v=U,F_tow=0.,F_brane_minus_v=-D*U,F_bulk_minus_v=D*U,sum=-D*U+D*U,interpretation='Requires the stated bulk reference-phase coupling. The literal constant-Delta-only action has no independent U_b probe.')
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'config':cfg,'rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
