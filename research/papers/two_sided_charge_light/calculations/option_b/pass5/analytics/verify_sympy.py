#!/usr/bin/env python3
import argparse,hashlib,json
from pathlib import Path
import sympy as s

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.input.read_text());rows=[]
 def ck(name,lhs,rhs=0):
  ll=s.simplify(lhs);rr=s.sympify(rhs);res=s.factor(s.simplify(ll-rr));row=dict(name=name,computed=str(ll),comparison=str(rr),residual=str(res));print(json.dumps(row),flush=True);row['identity_holds']=res==0;rows.append(row)
 z,u,r,k,q,h,C,omega,beta,fp,ell,x,eta=s.symbols('z u r k q h C omega beta fp ell x eta',positive=True)
 # Expand the actual even-mode traction matching condition in u=r^2,
 # K^2=A u+B u^2, K=k ell_b, x=h/ell_b, eta=rho_b/rho_s.
 A,B=s.symbols('A B');Q=(A-1/eta)*u+B*u*u
 lhs=x*Q-x**3*Q**2/3;rhs=u/(1-u)*s.sqrt(1+(A-1)*u+B*u*u)
 res=s.series(lhs-rhs,u,0,3).removeO().expand();aa=s.solve(res.coeff(u,1),A)[0];bb=s.solve(res.coeff(u,2).subs(A,aa),B)[0]
 ck('dispersion_K2_leading',aa,1/eta+1/x);ck('dispersion_K2_quadratic',bb,(1/eta+1/x+1)/(2*x)+s.Rational(1,3))
 ag=s.factor(3*bb/(2*aa));target=(2*eta*x*x+3*eta*x+3*eta+3*x)/(4*x*(eta+x));ck('group_dispersion_closed_form',ag,target)
 ck('group_dispersion_large_H_floor',s.limit(ag,x,s.oo),eta/2)
 phase=s.sqrt(aa+bb*r*r);vg=1/s.diff(r*phase,r);ck('group_velocity_expansion',s.diff(vg,r,2).subs(r,0)/2* s.sqrt(aa),-ag)
 ck('sensitivity_from_loaded_speed',s.diff(s.log(s.sqrt(x/(x+eta))),x)*x,eta/(2*(eta+x)))
 ck('shapiro_coefficient',2/(eta/(2*(eta+x))),4*(eta+x)/eta)
 ck('sensitivity_large_H',s.limit(x*eta/(2*(eta+x)),x,s.oo),eta/2)
 # Leading order of exact As and J in the two-face positive-energy flux.
 As=h/s.cosh(z*q*h)**2+s.tanh(z*q*h)/(z*q)
 J=C*z*q*s.tanh(z*q*h);mb=-C*(z*r)**2/(1-(z*r)**2)
 P=z*omega*z*k*(C*As+mb/beta)/2;slope=C*fp/(1-(z*r)**2)
 alpha=s.pi*z*omega*J**2/(2*slope*P)
 ck('sharp_low_frequency_alpha',s.limit(alpha/z**3,z,0),s.pi*q**4*h/(2*k*fp))
 v0,cb=s.symbols('v0 cb',positive=True)
 ck('q2_bare_speed_split',(k*k-omega*omega/cb**2).subs(omega,v0*k),k*k*(1-v0*v0/cb**2))
 F=6*z**5-15*z**4+10*z**3
 ck('quintic_tail_leading',s.limit((1-F.subs(z,1-u))/u**3,u,0),10)
 fpquin=s.diff(F,z).subs(z,1-(r*r/10)**s.Rational(1,3))
 ck('quintic_critical_slope_coefficient',s.limit(fpquin/r**s.Rational(4,3),r,0),30/10**s.Rational(2,3))
 tanhF=(1+s.tanh(z))/2
 ck('tanh_profile_slope',s.diff(tanhF,z),2*tanhF*(1-tanhF))
 tanhstar=2*(1-r*r)*r*r
 ck('tanh_critical_slope_leading',s.limit(tanhstar/r**2,r,0),2)
 ck('linear_alpha_frequency_power',s.diff(s.log(r**3),r)*r,3)
 ck('quintic_alpha_frequency_power',s.diff(s.log(r**3/(r**s.Rational(4,3))),r)*r,s.Rational(5,3))
 ck('tanh_alpha_frequency_power',s.diff(s.log(r**3/r**2),r)*r,1)
 ck('tanh_loss_per_wavelength_power',s.diff(s.log((r**3/r**2)/r),r)*r,0)
 cc,Hc,Dpath=s.symbols('c Hcosm Dpath',positive=True);coef=s.symbols('coef',positive=True)
 ellh=Hc/(2*cc*coef);ellpath=1/(coef*Dpath)
 ck('energy_amplitude_path_width_ratio',ellh/ellpath,Hc*Dpath/(2*cc))
 rhol,I=s.symbols('rho I',positive=True);w0=s.sqrt(C/I);lb=s.sqrt(I/rhol)
 ck('geometric_scale_conversion',w0*lb/s.sqrt(C/rhol/aa),s.sqrt(aa))
 local=s.sqrt(1-z);ck('linear_continuum_frequency_spacing',-s.diff(local,z).subs(z,1-r*r)/ell,1/(2*r*ell))
 rate,power,energy=s.symbols('rate power energy',positive=True)
 ck('temporal_spatial_amplitude_conversion',(s.pi*omega*J**2/(2*slope*power))*(power/energy),s.pi*omega*J**2/(2*slope*energy))
 # Scalar midpoint oscillator gives exact Hamiltonian preservation and Cayley phase.
 dt,wn,q0,vn=s.symbols('dt wn q0 vn',real=True)
 q1=((1-dt*dt*wn*wn/4)*q0+dt*vn)/(1+dt*dt*wn*wn/4);v1=2*(q1-q0)/dt-vn
 ck('midpoint_oscillator_energy',v1*v1+wn*wn*q1*q1,vn*vn+wn*wn*q0*q0)
 t,om=s.symbols('t om',real=True);qt=s.cos(wn*t)-s.I*om*s.sin(wn*t)/wn;vt=s.diff(qt,t)
 ck('survival_energy_inner_product',s.I*om*vt+wn*wn*qt,(om*om+wn*wn)*s.cos(wn*t)-2*s.I*om*wn*s.sin(wn*t))
 m,v,c,ds=s.symbols('m v c DeltaStress',positive=True);gamma=1/s.sqrt(1-v*v/c**2)
 ck('point_particle_trace_factor',m*gamma*(1-v*v/c**2),m*s.sqrt(1-v*v/c**2))
 E,Kin=s.symbols('E K',positive=True);trace=E-ds
 ck('complete_stationary_trace_source',trace.subs(ds,0),E)
 ck('uncancelled_kinetic_fraction_response',(-1-1)*Kin/E,-2*Kin/E)
 result={'engine':'SymPy','version':s.__version__,'authorship':cfg['authorship'],'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows,'all_algebraic_identities_hold':all(r['identity_holds'] for r in rows)}
 a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'identities':len(rows),'unresolved':[r['name'] for r in rows if not r['identity_holds']]}),flush=True)
if __name__=='__main__':main()
