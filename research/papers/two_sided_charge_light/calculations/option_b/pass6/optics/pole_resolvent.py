#!/usr/bin/env python3
"""Pass 6 positive-energy pole grading: conservative fixed-k sharp launch; guarded only.

Half-domain with natural zero-traction ends. Full live U, tilde theta_x, tilde theta_w. Pure-brane uncoupled zero references are omitted with zero initial data.
Full shifted-inverse eigenbasis and a separately solved sparse midpoint system.
The first dense stiffness eigensum is preserved as a conditioning control.
No damping/filters/target-answer assertion. Completed cases cannot be replayed.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from scipy import sparse,linalg
from scipy.sparse.linalg import splu
from scipy.optimize import brentq

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def continuum(c):
 C,rho,Ib,H,r=[c[k] for k in ['C','rho','I_b','H','r']];w0=np.sqrt(C/Ib);om=r*w0;h=H/2
 mb=-C*r*r/(1-r*r)
 def match(k):
  q=np.sqrt(max(0,k*k-rho*om*om/C));b=np.sqrt(k*k-rho*om*om/mb)
  return C*q*np.tanh(q*h)+mb*b
 k=brentq(match,om*np.sqrt(rho/C)*(1+1e-12),4*om*np.sqrt(rho/C),xtol=1e-15)
 q=np.sqrt(k*k-rho*om*om/C);b=np.sqrt(k*k-rho*om*om/mb)
 As=h/np.cosh(q*h)**2+np.tanh(q*h)/q;Bs=q*np.tanh(q*h)-q*q*h/np.cosh(q*h)**2
 R=1/(1-r*r);Ab=1/b;Bb=b;J=C*q*np.tanh(q*h)
 P=om*k*(C*As+mb*Ab)/2
 E=(rho*om*om*(As+Ab)+C*(k*k*As+Bs)+(Ib*om*om*R*R+C*(1-R)**2)*(k*k*Ab+Bb))/4
 return dict(omega0=w0,omega=om,k=k,q=q,beta=b,response=R,J=J,P=P,E_line=E,group_velocity=P/E,matching_residual=match(k))

def mesh(c,ell,n):
 h=c['H']/2;star=c['cluster_center_fraction'];band=c['cluster_halfwidth_fraction'];nc=int(round(n*c['cluster_fraction_of_intervals']));nl=int((n-nc)*(star-band)/(1-2*band));nr=n-nc-nl
 s=np.r_[np.linspace(0,star-band,nl+1)[:-1],np.linspace(star-band,star+band,nc+1)[:-1],np.linspace(star+band,1,nr+1)]
 ramp=h+ell*(s-.5)
 core=np.linspace(0,ramp[0],int(np.ceil(ramp[0]/c['core_spacing']))+1)
 bulk=np.linspace(ramp[-1],c['w_max'],int(np.ceil((c['w_max']-ramp[-1])/c['bulk_spacing']))+1)
 return np.r_[core[:-1],ramp,bulk[1:]],s

def matrices(c,ell,n,con):
 w,rs=mesh(c,ell,n);d=np.diff(w);nv=len(w);vw=np.r_[d[0]/2,(d[:-1]+d[1:])/2,d[-1]/2];lo=np.r_[w[0],(w[:-1]+w[1:])/2];hi=np.r_[(w[:-1]+w[1:])/2,w[-1]]
 left=c['H']/2-ell/2
 def primitive(x):
  y=x-left;return np.where(y<=0,0,np.where(y<ell,y*y/(2*ell),y-ell/2))
 fx=np.clip((primitive(hi)-primitive(lo))/(hi-lo),0,1);fw=np.clip(np.diff(primitive(w))/d,0,1)
 ix=np.flatnonzero(fx>1e-13);iw=np.flatnonzero(fw>1e-13);nt=len(ix)+len(iw)
 Ex=sparse.coo_matrix((np.ones(len(ix)),(ix,np.arange(len(ix)))),shape=(nv,nt)).tocsr()
 Ew=sparse.coo_matrix((np.ones(len(iw)),(iw,len(ix)+np.arange(len(iw)))),shape=(nv-1,nt)).tocsr()
 D=sparse.diags([-1/d,1/d],[0,1],shape=(nv-1,nv)).tocsr();C=c['C'];Ib=c['I_b'];k=con['k']
 m=np.r_[c['rho']*vw,Ib*vw[ix],Ib*d[iw]]
 Kuu=C*(k*k*sparse.diags(vw)+D.T@sparse.diags(d)@D)
 Kut=-C*(k*sparse.diags(vw*np.sqrt(fx))@Ex+D.T@sparse.diags(d*np.sqrt(fw))@Ew)
 Ktt=C*sparse.diags(np.r_[vw[ix]*fx[ix],d[iw]*fw[iw]])
 K=sparse.bmat([[Kuu,Kut],[Kut.T,Ktt]],format='csc')
 h=c['H']/2;q=con['q'];b=con['beta'];R=con['response'];mid=(w[:-1]+w[1:])/2
 def U(y):return np.where(y<=h,np.cosh(q*np.minimum(y,h))/np.cosh(q*h),np.exp(-b*np.maximum(y-h,0)))
 # Sharp-interface live references, sampled on the new ramp mesh. The carrier
 # is a displacement/velocity preparation, not an eigenvector of the ramp.
 launch=np.r_[U(w),np.where(w[ix]>h,R*k*U(w[ix]),0),np.where(mid[iw]>h,-R*b*U(mid[iw]),0)]
 return w,m,K,launch,dict(normal_nodes=nv,coordinate_count=len(m),minimum_spacing=float(d.min()),maximum_spacing=float(d.max()),ramp_intervals=n,cluster_fraction_bounds=[c['cluster_center_fraction']-c['cluster_halfwidth_fraction'],c['cluster_center_fraction']+c['cluster_halfwidth_fraction']],fx=fx.tolist(),fw=fw.tolist(),w=w.tolist())

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 if a.output.exists():raise SystemExit('Existing output: no implicit replay')
 c=json.loads(a.input.read_text());con=continuum(c);out={'status':'running','config':c,'config_sha256':sha(a.input),'source_sha256':sha(__file__),'eigensolver':'full shifted inverse (K+omega_sharp^2 M)^-1, symmetric mass scaling; no spectral truncation','authorship':c['authorship'],'continuum':con,'survival_definition':'A(t)=[v0^H M v(t)+q0^H K q(t)]/[v0^H M v0+q0^H K q0], v0=-i omega_sharp q0; S=|A|. Fit log S=-gamma t+constant; amplitude rate, energy rate is twice gamma. No spectral truncation.','cases':{}}
 def save():
  a.output.parent.mkdir(parents=True,exist_ok=True);tmp=a.output.with_suffix('.partial');tmp.write_text(json.dumps(out,indent=2)+'\n');tmp.replace(a.output)
 def emit(name,data):print(json.dumps({'test':name,**data}),flush=True);save()
 emit('continuum',con)
 for ell in c['widths']:
  slope=1/ell;gamma=np.pi*con['omega']*con['k']**2*c['C']*c['r']**2/(2*slope*con['E_line']);end=c['end_in_theory_amplitude_lifetimes']/gamma
  for n in c['ramp_resolutions']:
   name=f'ell_{ell:g}_n_{n}';w,m,K,q0,md=matrices(c,ell,n,con);om=con['omega'];v0=-1j*om*q0;massroot=np.sqrt(m)
   inv=sparse.diags(1/massroot);sigma=om*om; shifted=splu((K+sigma*sparse.diags(m)).tocsc()); inverse=massroot[:,None]*shifted.solve(np.diag(massroot)); symmetry=float(np.linalg.norm(inverse-inverse.T)/np.linalg.norm(inverse)); inverse=(inverse+inverse.T)/2; mu,V=linalg.eigh(inverse,check_finite=False,driver='evd'); vals=1/mu-sigma; order=np.argsort(vals);vals=vals[order];V=V[:,order]; coeff=V.T@(massroot*q0)
   E0=.5*(om*om*np.dot(m,q0*q0)+q0@K@q0);positive=vals>0;wn=np.sqrt(np.maximum(vals,0));den=2*E0
   rec={'status':'running','ell':ell,'n_ramp':n,'mesh':md,'gamma_theory':gamma,'alpha_theory':gamma/con['group_velocity'],'theory_fraction_slope_abs':slope,'initial_half_domain_energy':E0,'inverse_relative_antisymmetry':symmetry,'minimum_eigenvalue':float(vals.min()),'negative_eigenvalue_count':int((vals<0).sum()),'spectrum_omega':wn.tolist(),'spectral_displacement_weights':(coeff*coeff/np.dot(m,q0*q0)).tolist()};out['cases'][name]=rec
   near=np.sort(wn[(wn>om-3*gamma)&(wn<om+3*gamma)]);sp=np.diff(near);rec['near_carrier_modes_3gamma']=len(near);rec['maximum_gap_near_carrier']=float(sp.max()) if len(sp) else None;rec['recurrence_estimate_from_maximum_gap']=float(2*np.pi/sp.max()) if len(sp) else None
   rec['uniform_grid_spacing_required_for_delta_omega_lt_gamma']=2*c['r']*ell*gamma/con['omega0'];rec['uniform_grid_intervals_across_domain_at_that_spacing']=c['w_max']/rec['uniform_grid_spacing_required_for_delta_omega_lt_gamma']
   emit('spectrum_and_mesh',{'case':name,**{k:v for k,v in rec.items() if k not in ['mesh','spectrum_omega','spectral_displacement_weights']}})
   if not np.isfinite(vals).all() or vals.min() < -1e-10*max(vals.max(),1):raise RuntimeError('Invalid eigenspectrum; raw diagnostics retained')
   times=np.linspace(0,end,c['sample_count']);phase=wn[:,None]*times[None,:]
   amp=np.sum((coeff*coeff)[:,None]*((om*om+vals)[:,None]*np.cos(phase)-2j*om*wn[:,None]*np.sin(phase)),axis=0)/den
   rec['time']=times.tolist();rec['survival_amplitude']=np.abs(amp).tolist();rec['survival_complex_real']=amp.real.tolist();rec['survival_complex_imag']=amp.imag.tolist();rec['fits']=[]
   for lo,hi in c['fit_windows_in_theory_amplitude_lifetimes']:
    take=(times>=lo/gamma)&(times<=hi/gamma);x=times[take];y=np.log(np.abs(amp[take]));fit=np.polyfit(x,y,1);res=y-np.polyval(fit,x)
    rec['fits'].append({'window_theory_lifetimes':[lo,hi],'window_time':[float(x.min()),float(x.max())],'sample_count':len(x),'gamma_measured':float(-fit[0]),'gamma_ratio':float(-fit[0]/gamma),'intercept':float(fit[1]),'rms_log_residual':float(np.sqrt(np.mean(res*res))),'max_absolute_log_residual':float(abs(res).max())})
   rec['midpoint']=[]
   if n==c['midpoint_resolution']:
    for dt in c['midpoint_steps']:
     M=sparse.diags(m);B=(M+dt*dt*K/4).tocsc().astype(complex);fac=splu(B);rhsop=M-dt*dt*K/4;Q=q0.astype(complex);VV=v0.copy();total=int(np.ceil(end/dt));sample=set(np.unique(np.rint(np.linspace(0,total,c['sample_count'])).astype(int)));rows=[]
     for step in range(total+1):
      if step in sample:
       energy=.5*(np.vdot(VV,m*VV).real+np.vdot(Q,K@Q).real);surv=(np.vdot(v0,m*VV)+np.vdot(q0,K@Q))/den;ph=2*np.arctan(wn*dt/2)*step;exact=np.sum(coeff*coeff*((om*om+vals)*np.cos(ph)-2j*om*wn*np.sin(ph)))/den
       rows.append({'step':step,'t':step*dt,'energy':float(energy),'relative_energy_error':float(energy/E0-1),'survival_real':float(surv.real),'survival_imag':float(surv.imag),'absolute_difference_from_exact_midpoint_mode_sum':float(abs(surv-exact))})
      if step==total:break
      new=fac.solve(rhsop@Q+dt*m*VV);VV=2*(new-Q)/dt-VV;Q=new
     rec['midpoint'].append({'dt':dt,'steps':total,'rows':rows,'max_absolute_energy_error':max(abs(x['relative_energy_error']) for x in rows),'max_survival_difference':max(x['absolute_difference_from_exact_midpoint_mode_sum'] for x in rows)})
     emit('midpoint_completed',{'case':name,'dt':dt,**{k:v for k,v in rec['midpoint'][-1].items() if k!='rows'}})
   rec['status']='completed';emit('case_completed',{'case':name,'fits':rec['fits'],'near_carrier_modes':len(near)})
 out['status']='completed';emit('completed',{'cases':len(out['cases'])})
if __name__=='__main__':main()
