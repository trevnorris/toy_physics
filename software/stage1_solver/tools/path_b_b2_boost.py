#!/usr/bin/env python3
"""Direct equal-time 3D tensor quadrature on the immutable B1 profiles."""
import argparse,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from path_b_b2_common import BASE,state,profile,emit,SELECTION,selection_summary

def calculate(row,ninterval,nmu,nphi,speeds):
 # Composite radial Gaussian integration, full polar and azimuthal quadrature.
 R=row['R'];xi,wi=leggauss(8);edges=np.linspace(0,R,ninterval+1)
 rr=((edges[:-1,None]+edges[1:,None])/2+np.diff(edges)[:,None]*xi/2).ravel()
 rw=(np.diff(edges)[:,None]*wi/2).ravel()*rr**2
 mu,mw=leggauss(nmu);ph,pw=leggauss(nphi);phi=np.pi*(ph+1);pw=np.pi*pw
 mu=mu[:,None]+np.zeros_like(phi)[None,:];angw=mw[:,None]*pw[None,:]
 u,du,fp,dp,fm,dm,a,da=profile(row,rr);eta,alpha=row['eta'],row['alpha']
 V=(u*u-1)**2/(8*eta*eta);mass=u*u*(fp*fp+fm*fm)
 K=(row['wp']-a)**2*fp*fp+(row['wm']+a)**2*fm*fm;G=dp*dp+dm*dm
 sectors={'chi':(.5*du*du+V,.5*du*du-V,-.5*du*du-V),
  'Phi':(K+G+mass,K+G-mass,K-G-mass),
  'EM':(da*da/(2*alpha),-da*da/(2*alpha),da*da/(2*alpha))}
 tail=alpha*(row['Qp_hat']-row['Qm_hat'])**2/(8*np.pi*R)
 data=[];rest={}
 for key,(e,pr,pt) in sectors.items():
  zz=pt[:,None,None]+(pr-pt)[:,None,None]*mu[None,:,:]**2
  integ=lambda x:float(np.einsum('r,rjk,jk->',rw,np.broadcast_to(x,zz.shape),angw,optimize=True))
  rest[key]={'E_box':integ(e[:,None,None]),'stress_zz_box':integ(zz),
    'E_tail':tail if key=='EM' else 0.,'stress_zz_tail':tail/3 if key=='EM' else 0.}
  for v in speeds:
   gamma=1/np.sqrt(1-v*v)
   Ebox=integ(gamma*(e[:,None,None]+v*v*zz))
   Pbox=integ(gamma*v*(e[:,None,None]+zz))
   Et=gamma*tail*(1+v*v/3) if key=='EM' else 0.
   Pt=gamma*v*4*tail/3 if key=='EM' else 0.
   data.append({'sector':key,'v':v,'gamma':gamma,'E_box':Ebox,'E_tail':Et,'E':Ebox+Et,
    'P_box':Pbox,'P_tail':Pt,'P':Pbox+Pt,'inertia':(Pbox+Pt)/(gamma*v)})
 ratios=[]
 for v in speeds:
  rows=[x for x in data if x['v']==v];gam=rows[0]['gamma'];Et=sum(x['E'] for x in rows);Pt=sum(x['P'] for x in rows)
  em=next(x for x in rows if x['sector']=='EM')
  ratios.append({'v':v,'E_total':Et,'P_total':Pt,'E_over_gamma_Erest':Et/(gam*row['E_hat']),
   'P_over_gamma_v_Erest':Pt/(gam*v*row['E_hat']),
   'P_EM_over_gamma_v':em['inertia'],'P_matter_over_gamma_v':sum(x['inertia'] for x in rows if x['sector']!='EM')})
 # Independently transformed covariant F, sign conventions as in foundations.
 field=[]
 for v in speeds:
  gam=1/np.sqrt(1-v*v);er=-da
  Eperp=gam*er[:,None]*np.sqrt(1-mu[:,0]**2);Bphi=gam*v*er[:,None]*np.sqrt(1-mu[:,0]**2)
  field.append({'v':v,'Bphi_minus_v_Erho_max':float(np.max(np.abs(Bphi-v*Eperp))),
   'max_Bphi':float(np.max(np.abs(Bphi)))})
 return {'quadrature':[ninterval*8,nmu,nphi],'rest_sectors':rest,'boosted_sectors':data,'ratios':ratios,'field_check':field}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args()
 cfg=json.loads(Path(args.input).read_text());out={'base_commit':BASE,'rows':[],'physics_target_assertions':0}
 for name in cfg.get('states',list(SELECTION)):
  row=state(name);result={'state':selection_summary(row),'main':calculate(row,800,24,8,cfg['speeds']),
    'refinement':calculate(row,1600,36,12,cfg['speeds'])}
  out['rows'].append(result);emit(args.output,out)
  print(json.dumps({'state':name,'ratios':result['main']['ratios']}),flush=True)
  if not np.isfinite(result['main']['ratios'][0]['E_total']):raise RuntimeError('nonfinite raw quadrature')
if __name__=='__main__':main()
