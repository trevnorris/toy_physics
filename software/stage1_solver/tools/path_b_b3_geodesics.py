#!/usr/bin/env python3
"""Numerical geodesics of saved nonlinear defects; unconstrained response fits.
No point-mass dynamics replace the numerical interior. Exterior RN is the exact
vacuum continuation, cross-checked against integration of the exterior ODEs.
"""
import argparse,json,warnings
from pathlib import Path
import numpy as np
from scipy.integrate import quad,solve_ivp,cumulative_trapezoid
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from path_b_b3_common import BASE,state,saved_gravity,RadialSeed,emit,clean
class Geometry:
 def __init__(self,row):
  self.row=row;self.seed=RadialSeed(row);self.R=row['R'];self.k=row['kappa'];self.M=row['M_ADM'];self.Q=row['Qp_hat']-row['Qm_hat'];self.alpha=row['alpha'];self.m=self.k*self.M/(8*np.pi);self.q2=self.k*self.alpha*self.Q**2/(32*np.pi**2);self.es=row['integral_scales']['energy']
 def metric(self,r):
  r=np.asarray(r);yy=self.seed.sol(r);F=1-self.k*self.es*yy[8]/(4*np.pi*np.maximum(r,1e-100));A=np.exp(2*yy[9]);ext=r>self.R;RN=1-2*self.m/np.maximum(r,1e-100)+self.q2/np.maximum(r,1e-100)**2;return np.where(ext,RN,A),np.where(ext,RN,F)
 def derivative(self,r):
  if r>self.R:return 2*self.m/r**2-2*self.q2/r**3
  y=self.seed.sol(np.array([r]))[:,0];dy=self.seed.cs(np.array([r]),1)[:,0];return 2*np.exp(2*y[9])*dy[9]
 def null(self,b,outer,tol):
  def fun(r):return r/np.sqrt(self.metric(r)[0])-b
  r0=brentq(fun,.02*b,2*b,xtol=2e-13,rtol=2e-14);end=np.arccos(r0/outer)
  def integrand(th,which):
   c=np.cos(th);r=r0/c;A,F=self.metric(r);D=1/A-b*b/(r*r);jac=r0*np.sin(th)/(c*c)
   return (b/(r*r) if which=='angle' else 1/A)*jac/np.sqrt(F*D)
  with warnings.catch_warnings(record=True) as ws:
   phi,ep=quad(lambda t:integrand(t,'angle'),0,end,epsabs=tol,epsrel=tol,limit=600);time,et=quad(lambda t:integrand(t,'time'),0,end,epsabs=tol,epsrel=tol,limit=600)
  return {'b':b,'outer_R':outer,'r_turn':r0,'phi_half':phi,'time_half':time,'deflection_finite_angle':2*phi-np.pi,'deflection_subtracted_flat_finite_angle':2*phi-2*np.arccos(b/outer),'time_delay_fixed_b':2*time-2*np.sqrt(outer*outer-b*b),'quadrature_error_angle':2*ep,'quadrature_error_time':2*et,'quadrature_warnings':[str(w.message) for w in ws]}
 def endpoint_delay(self,b0,outer,tol):
  target=np.arccos(b0/outer)
  f=lambda b:self.null(b,outer,tol)['phi_half']-target
  lo=b0*.3;hi=min(outer*.9,b0*3)
  # A fixed pair of endpoints has a different conserved impact parameter.
  b=brentq(f,lo,hi,xtol=2e-10,rtol=3e-12);x=self.null(b,outer,tol);x.update({'flat_endpoint_impact':b0,'delay_fixed_endpoints':2*x['time_half']-2*np.sqrt(outer*outer-b0*b0),'endpoint_angle_residual':2*x['phi_half']-2*target});return x
 def orbit(self,p,e,tol):
  rp=p/(1+e);ra=p/(1-e);Ap,Fp=self.metric(rp);Aa,Fa=self.metric(ra);L2=(Aa-Ap)/(Ap/rp**2-Aa/ra**2);E2=Ap*(1+L2/rp**2)
  # Numerically fitted E,L are retained; factor the exterior radial polynomial
  # using its two specified roots to avoid endpoint cancellation at weak field.
  coeff=np.array([-self.q2*L2,2*self.m*L2,-(self.q2+L2),2*self.m,E2-1])
  quotient,remainder=np.polynomial.polynomial.polydiv(coeff,np.array([rp*ra,-(rp+ra),1.]))
  def func(th):
   r=(rp+ra)/2-(ra-rp)/2*np.cos(th);jac=(ra-rp)/2*np.sin(th)
   if rp>self.R:
    # r^4 (dr/ds)^2 = (r-rp)(r-ra) * quotient(r).
    val=-np.polynomial.polynomial.polyval(r,quotient);return np.sqrt(L2)/np.sqrt(val)
   A,F=self.metric(r);D=F*(E2/A-1-L2/r**2);return np.sqrt(L2)*jac/(r*r*np.sqrt(D))
  with warnings.catch_warnings(record=True) as ws:val,err=quad(func,0,np.pi,epsabs=tol,epsrel=tol,limit=600)
  return {'p_orb':p,'eccentricity':e,'r_peri':rp,'r_apo':ra,'L_squared':float(L2),'E_squared':float(E2),'advance':2*val-2*np.pi,'quadrature_error':2*err,'factorization_remainder':remainder,'quadrature_warnings':[str(w.message) for w in ws]}
 def map_and_fit(self,tol):
  R=self.R;m=self.m;q2=self.q2;rhoR=(R-m+np.sqrt(R*R-2*m*R+q2))/2;rr=np.geomspace(1e-4,R,2401)
  sol=solve_ivp(lambda r,z:[(1/np.sqrt(self.metric(r)[1])-1)/r],(R,rr[0]),[np.log(rhoR/R)],t_eval=rr[::-1],rtol=tol,atol=tol/20)
  rho=rr*np.exp(sol.y[0,::-1]);A,F=self.metric(rr);isotropic={'r':rr,'rho':rho,'g00':A,'spatial_factor':(rr/rho)**2,'coordinate_ODE_success':sol.success}
  yR=self.seed.sol(np.array([R]))[:,0];initial=[self.es*yR[8],yR[9],yR[6],yR[7],np.log(rhoR)]
  def exterior(r,y):
   mass,nu,a,da,lr=y;F=1-self.k*mass/(4*np.pi*r);em=F*np.exp(-2*nu)*da*da/(2*self.alpha);mp=4*np.pi*r*r*em;nup=self.k*(mass-4*np.pi*r**3*em)/(8*np.pi*r*r*F);lp=self.k*(r*mp-mass)/(8*np.pi*r*r*F)
   return [mp,nup,da,(-2/r+nup+lp)*da,1/(r*np.sqrt(F))]
  rout=np.geomspace(R,R*128,1001);ext=solve_ivp(exterior,(R,rout[-1]),initial,t_eval=rout,rtol=tol,atol=tol/20);ro=np.exp(ext.y[4]);a=np.exp(2*ext.y[1]);sp=(rout/ro)**2;fits=[]
  for lower in [1.,2.,4.]:
   mask=rout>=R*lower
   for order in [3,4,5]:
    X=np.array([(R/ro[mask])**i for i in range(1,order+1)]).T;ca=np.linalg.lstsq(X,a[mask]-1,rcond=None)[0]*R**np.arange(1,order+1);cb=np.linalg.lstsq(X,sp[mask]-1,rcond=None)[0]*R**np.arange(1,order+1)
    fits.append({'min_r_over_R':lower,'order':order,'g00_coefficients':ca,'spatial_coefficients':cb,'g00_fit_max_residual':float(np.max(abs(X@(ca/R**np.arange(1,order+1))-(a[mask]-1)))),'spatial_fit_max_residual':float(np.max(abs(X@(cb/R**np.arange(1,order+1))-(sp[mask]-1))))})
  return {'interior':isotropic,'exterior':{'r':rout,'rho':ro,'g00':a,'spatial_factor':sp,'RN_g00_max_discrepancy':float(np.max(abs(a-(1-2*m/rout+q2/rout**2)))),'isotropic_algebraic_map_max_discrepancy':float(np.max(abs(rout-(ro+m+(m*m-q2)/(4*ro))))),'success':ext.success},'fits':fits}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());new=json.loads(Path(cfg['source']).read_text());out={'base_commit':BASE,'config':cfg,'rows':[],'physics_target_assertions':0,'scope':'Neutral geodesic probes of actual numerical interior and exact vacuum exterior; charged material Lorentz forces are separate live-PDE calculations.'}
 for coupling in cfg['couplings']:
  row=next(x for x in new['rows'] if x['kappa']==coupling and x['status']==0);geo=Geometry(row);Rwall=row['R_wall'];result={'state':row['state_id'],'kappa':coupling,'m':geo.m,'q_squared':geo.q2,'M_ADM':geo.M,'R_wall':Rwall,'null':[],'shapiro':[],'orbits':[],'circular':[],'maps':[]};out['rows'].append(result);emit(args.output,out)
  for tol in cfg['map_tolerances']:
   result['maps'].append({'tol':tol,'result':geo.map_and_fit(tol)});emit(args.output,out)
  for mult in cfg['impact_wall_multiples']:
   for outer_factor in cfg['outer_factors']:
    for tol in cfg['quadrature_tolerances']:
     b=mult*Rwall;x=geo.null(b,outer_factor*b,tol);x.update({'impact_over_wall':mult,'outer_factor':outer_factor,'tol':tol});result['null'].append(x);emit(args.output,out)
  for mult in cfg['delay_wall_multiples']:
   for outer_factor in cfg['delay_outer_factors']:
    for tol in cfg['quadrature_tolerances']:
     b=mult*Rwall;x=geo.endpoint_delay(b,outer_factor*b,tol);x.update({'impact_over_wall':mult,'outer_factor':outer_factor,'tol':tol});result['shapiro'].append(x);emit(args.output,out)
  for e in cfg['eccentricities']:
   for mult in cfg['orbit_wall_multiples']:
    for tol in cfg['quadrature_tolerances']:
     x=geo.orbit(mult*Rwall,e,tol);x.update({'p_over_wall':mult,'tol':tol});result['orbits'].append(x);emit(args.output,out)
  for r in np.geomspace(2*Rwall,150*Rwall,81):
   A,F=geo.metric(r);dA=geo.derivative(r);den=2*A-r*dA;L2=r**3*dA/den;E2=2*A*A/den
   result['circular'].append({'r':r,'E_squared':E2,'L_squared':L2,'Omega_squared':dA/(2*r),'binding_specific':np.sqrt(E2)-1})
  emit(args.output,out);print(json.dumps({'state':row['state_id'],'kappa':coupling,'null_count':len(result['null']),'delay_count':len(result['shapiro']),'orbit_count':len(result['orbits'])}),flush=True)
if __name__=='__main__':main()
