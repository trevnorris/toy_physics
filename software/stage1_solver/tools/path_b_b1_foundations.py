#!/usr/bin/env python3
"""Literal flat-space action: independent variational and local identity calculations."""
import argparse,json,resource
from pathlib import Path
import sympy as s

def enc(x):
    if isinstance(x,s.MatrixBase): return enc(x.tolist())
    if isinstance(x,s.Basic): return str(x)
    if isinstance(x,dict): return {str(k):enc(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)): return [enc(v) for v in x]
    return x

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args()
    cfg=json.loads(ar.input.read_text());out={'base_commit':cfg['base_commit']}
    def emit(key,value):
        out[key]=enc(value);out['kernel_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
        ar.output.parent.mkdir(parents=True,exist_ok=True);ar.output.write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps({key:out[key]},sort_keys=True),flush=True)
    M,L,T,Q=[s.eye(4)[:,i] for i in range(4)];zero=s.zeros(4,1)
    field=M/2+L/2-T;hb=M+2*L-T;c=L-T;invlen=-L;mu0=M+L-2*Q;Ab=M+L-Q-T;G=3*L-M-2*T
    density=M-L-2*T;energy=M+2*L-2*T;current=2*field-L
    dims={}
    def row(name,val,target,group):dims[name]={'dimension':val,'target':target,'residual':val-target,'target_group':group}
    for name,val in [('chi_kinetic',2*(field-L)),('V',2*invlen-2*field+4*field),('Phi_kinetic',2*(field-L)),('mass_coupling',2*invlen+2*field),('Maxwell',2*(Ab-L)-mu0)]: row(name,val,density,'density')
    row('D_derivative',field-L,field-L,'operator');row('D_connection',Q-hb+Ab+field,field-L,'operator')
    row('E_integral',density+3*L,energy,'total_energy');row('energy_scale_chi02_over_m',2*field-invlen,energy,'total_energy')
    row('J',current,current,'current');row('particle_Q',current+3*L-hb-c,zero,'Noether_number')
    row('EM_charge',Q+current+3*L-hb-c,Q,'electric_charge')
    row('beta',2*field-hb-c-2*invlen,zero,'dimensionless_parameter')
    row('eta',invlen-invlen,zero,'dimensionless_parameter');row('alpha',mu0+2*Q+2*field-2*hb-2*invlen,zero,'dimensionless_parameter')
    row('kappa',G+2*field-4*c,zero,'dimensionless_parameter');row('hbar_omega_dQ',hb-T,energy,'total_energy')
    row('action_dt_L',density+3*L+T,hb,'action')
    negatives={}
    for name,val,target in [('Q_without_c',current+3*L-hb,zero),('Maxwell_without_mu0',2*(Ab-L),density),('alpha_without_m2',mu0+2*Q+2*field-2*hb,zero),('time_derivative_without_c',2*(field-T),density)]:
        negatives[name]={'dimension':val,'target':target,'residual':val-target}
    emit('dimensions',{'basis':['M','L','T','Q'],'rows':dims,'deliberately_invalid_controls':negatives})
    # Independent jet variables: fields, first derivatives, commuting second derivatives.
    names=['chi','Rp','Ip','Rm','Im','A0','A1','A2','A3'];q=s.symbols(' '.join(names),real=True)
    d={(i,j):s.Symbol(names[i]+'_'+str(j),real=True) for i in range(9) for j in range(4)}
    dd={(i,j,k):s.Symbol(names[i]+'_'+str(j)+str(k),real=True) for i in range(9) for j in range(4) for k in range(j,4)}
    def derivative(expr,k):
        return s.expand(sum(s.diff(expr,q[i])*d[i,k] for i in range(9))+sum(s.diff(expr,d[i,j])*dd[i,min(j,k),max(j,k)] for i in range(9) for j in range(4)))
    sign=[1,-1,-1,-1]; e,mu,m,v,b=s.symbols('g mu0 m chi0 mu_chi',positive=True)
    cov={}
    for i,j,charge in [(1,2,1),(3,4,-1)]:
        for k in range(4):cov[i,k]=d[i,k]-charge*e*q[5+k]*q[j];cov[j,k]=d[j,k]+charge*e*q[5+k]*q[i]
    F=s.Matrix(4,4,lambda j,k:d[5+k,j]-d[5+j,k]);Fs=sum(sign[j]*sign[k]*F[j,k]**2 for j in range(4) for k in range(4))
    potential=b*b*(q[0]**2-v*v)**2/(8*v*v)+m*m*q[0]**2*sum(x*x for x in q[1:5])/(v*v)
    lag=s.expand(sum(sign[k]*(d[0,k]**2/2+sum(cov[i,k]**2 for i in range(1,5))) for k in range(4))-potential-Fs/(4*mu))
    EL=[s.expand(sum(derivative(s.diff(lag,d[i,k]),k) for k in range(4))-s.diff(lag,q[i])) for i in range(9)]
    emit('literal_action_variation',{'g_definition':'q_e/hbar','fields':q,'density':lag,'EL_div_dL_ddfield_minus_dL_dfield':dict(zip(names,EL))})
    currents={};current_res={}
    for label,i,j in [('plus',1,2),('minus',3,4)]:
        current=[s.expand(2*sign[k]*(q[j]*cov[i,k]-q[i]*cov[j,k])) for k in range(4)]
        currents[label]=current
        current_res[label]=s.simplify(sum(derivative(current[k],k) for k in range(4))-(q[j]*EL[i]-q[i]*EL[j]))
    stress=s.Matrix(4,4,lambda j,k:s.expand(d[0,j]*d[0,k]+2*sum(cov[i,j]*cov[i,k] for i in range(1,5))-sum(sign[l]*F[j,l]*F[k,l] for l in range(4))/mu-(sign[j]*lag if j==k else 0)))
    divergence={}
    for k in range(4):
        div=sum(sign[j]*derivative(stress[j,k],j) for j in range(4))
        identity=EL[0]*d[0,k]+sum(EL[i]*cov[i,k] for i in range(1,5))+sum(F[k,j]*EL[5+j] for j in range(4))
        divergence[k]=s.simplify(div-identity)
    # Hilbert construction by varying independent inverse-metric components.
    gm=s.Matrix(4,4,lambda j,k:s.Symbol('g'+str(min(j,k))+str(max(j,k)),real=True));flat={gm[j,k]:(sign[j] if j==k else 0) for j in range(4) for k in range(4)}
    Lg=sum(gm[j,k]*(d[0,j]*d[0,k]/2+sum(cov[i,j]*cov[i,k] for i in range(1,5))) for j in range(4) for k in range(4))-potential-sum(gm[j,l]*gm[k,n]*F[j,k]*F[l,n] for j in range(4) for k in range(4) for l in range(4) for n in range(4))/(4*mu)
    metric_res={}
    for j in range(4):
        for k in range(j,4):
            metric_T=(2 if j==k else 1)*s.diff(Lg,gm[j,k]).subs(flat)-(sign[j]*lag if j==k else 0)
            metric_res[str((j,k))]=s.simplify(metric_T-stress[j,k])
    emit('Noether_and_stress',{'currents_J':currents,'current_offshell_identity_residuals':current_res,'T_covariant':stress,'metric_variation_residuals':metric_res,'stress_offshell_identity_residuals':divergence,'Q_definition':'Q_s = integral J_s^0 d^3x / (hbar*c)'})
    # Radial stationary action, varied directly including the spherical measure.
    r=s.symbols('r',positive=True); eta,al,wp,wm=s.symbols('eta alpha wp wm',positive=True)
    u,fp,fm,a=[s.Function(n)(r) for n in ['u','fp','fm','a']]
    V=(u*u-1)**2/(8*eta**2)+u*u*(fp*fp+fm*fm)
    Lr=r*r*((wp-a)**2*fp**2+(wm+a)**2*fm**2-s.diff(u,r)**2/2-s.diff(fp,r)**2-s.diff(fm,r)**2-V+s.diff(a,r)**2/(2*al))
    radial={str(z):s.simplify((s.diff(Lr,z)-s.diff(s.diff(Lr,s.diff(z,r)),r))/(r*r)) for z in [u,fp,fm,a]}
    lam,Ig,Ie,Ip,Ik=s.symbols('lambda I_grad I_E I_pot I_kin',positive=True)
    scaled=Ik/lam**3-Ig/lam-Ip/lam**3+Ie/lam
    emit('radial_and_integral_identities',{'radial_stationary_EL':radial,'scaled_L':scaled,'dL_dlambda_at_one':s.diff(scaled,lam).subs(lam,1),'integrated_trace':-Ig+Ie-3*Ip+3*Ik,'Legendre_Gauss':'sum(w_s Qhat_s)=2 I_kin+2 I_E_full; Ehat-sum(w_s Qhat_s)+Lhat=0','first_law':'dLhat_on_shell=sum(Qhat_s dw_s), so dEhat=sum(w_s dQhat_s)','scales':{'E0':'chi0^2/m_Phi','beta':'chi0^2/(hbar*c*m_Phi^2)','Q_s':'beta*Qhat_s','I_E_tail':'alpha*(Qhat_plus-Qhat_minus)^2/(8*pi*rmax)'}})
    tau=s.symbols('tau',real=True);eps=s.symbols('eps');sg=s.symbols('s',real=True);w=s.symbols('w',real=True)
    h,R,I,B=[s.Function(n)(tau,r) for n in ['h','R','I','b']];f=s.Function('f')(r)
    U=u+eps*h;Re=f+eps*R;Im=eps*I;A=a+eps*B;vv=w-sg*A
    lap=lambda z:s.diff(z,r,2)+2*s.diff(z,r)/r
    re_eq=s.diff(Re,tau,2)+2*vv*s.diff(Im,tau)+s.diff(vv,tau)*Im-vv*vv*Re-lap(Re)+U*U*Re
    im_eq=s.diff(Im,tau,2)-2*vv*s.diff(Re,tau)-s.diff(vv,tau)*Re-vv*vv*Im-lap(Im)+U*U*Im
    rho=2*sg*(vv*(Re*Re+Im*Im)+Im*s.diff(Re,tau)-Re*s.diff(Im,tau))
    emit('linearization',{'real_equation':s.simplify(s.diff(re_eq,eps).subs(eps,0)),'imaginary_equation':s.simplify(s.diff(im_eq,eps).subs(eps,0)),'delta_signed_charge_density':s.simplify(s.diff(rho,eps).subs(eps,0)),'Gauss':'(-laplacian+2 alpha sum f_s^2) b = 2 alpha sum s (2 v_s f_s R_s - f_s d_tau I_s)','u_equation':'h_tt+[-lap+(3u^2-1)/(2eta^2)+2sum f_s^2]h+4u sum f_s R_s=0'})
    emit('completion',{'all_raw_emitted':True,'physical_values_asserted':False})
if __name__=='__main__':main()
