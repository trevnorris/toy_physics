"""New physical-sheet complex KK kernel probes; seed searches are not a census."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.optimize import root
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations,MetricKernel
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r3_smooth_response import SmoothTower

def main():
 p=argparse.ArgumentParser();p.add_argument('--spectrum',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=55;sp=json.loads(a.spectrum.read_text());fine=np.array(sp['spectrum_N65536']['lambda_over_kappa2'],dtype=np.longdouble);coarse=np.array(sp['spectrum_N32768']['lambda_over_kappa2'],dtype=np.longdouble);lam=(4*fine-coarse)/3;tower=SmoothTower(lam,sp['scope']['epsilon']);EH=float(tower.I1(mp.mpf(0)));L=float(tower.L);out={}
 def enc(z):return {'real':str(float(np.real(z))),'imag':str(float(np.imag(z)))}
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 emit('scope',{'epsilon':sp['scope']['epsilon'],'window':'R3-smooth','sheet':'physical','spectrum_source':str(a.spectrum),'spectrum_method':'New high-mode Richardson estimate plus complete comparison-quadratic tail; all mesh and tail uncertainties remain explicit.','root_status':'Exploratory coordinate estimates only. These seeds neither provide a global count nor certify a continuum root.','selection':'Scalar spin0, Dirac spin2, Maxwell spin2 and mixed spin2 channels near successively higher KK thresholds.'})
 for pop,ch in [('Pop-S0_m0',1),('Pop-D_m0',0),('Pop-M',0),('Pop-PathB',0)]:
  species=dict(populations())[pop];zero=MetricKernel('R2b2',species);ap=0;ww=[0,0,0]
  for spin,xi,m,n in species:
   aa,w,r=beta_weights(spin,xi);multi=n*(2 if spin=='Dirac' else 1);ap+=multi*aa;ww=[v+multi*x for v,x in zip(ww,w if ch==0 else r)]
   if spin=='Maxwell':
    aa,w,r=beta_weights('scalar','0');ap+=n*aa;ww=[v+n*x for v,x in zip(ww,w if ch==0 else r)]
  wp=np.array([float(x) for x in ww],dtype=np.longdouble);Aplus=float(ap)*EH;cache={};found=[]
  def K(z):
   z=complex(z)
   if z not in cache:
    moments,error=tower.moments(mp.mpf(0),mp.mpc(z));curv=np.sum(wp*moments);cache[z]=complex(zero.lorentzian(mp.mpc(z))[ch])+z*(Aplus/2 if ch==0 else -Aplus)+(1 if ch==0 else 6)*z*z*curv
   return complex(cache[z])
  for n in [5,10,20,40]:
   center=2*np.sqrt(float(lam[n-1]));candidates=[]
   for shift in [0.,np.pi/(2*L),-np.pi/(2*L),np.pi/L]:
    for height in [.05,.15,.3,.6,1.0]:
     seed=center+shift+1j*height;scale=1+center**2
     def fun(v):
      w=complex(v[0],v[1]);value=K(w*w)/scale;return [value.real,value.imag]
     result=root(fun,[seed.real,seed.imag],method='hybr',options={'xtol':1e-10});w=complex(*result.x);z=w*w;value=K(z);h=1e-3*(1+abs(z))**.5;derivatives=[(K(z+h0)-K(z-h0))/(2*h0) for h0 in [h,h/2]];displacement=value/derivatives[-1] if derivatives[-1] else complex(np.inf);row={'KK_index_seed':n,'seed_omega_over_ckappa':enc(seed),'omega_over_ckappa':enc(w),'z_over_kappa2':enc(z),'kernel_residual':enc(value),'Newton_displacement':enc(displacement),'derivative_step_comparison':[enc(x) for x in derivatives],'residue_times_hkappa2':enc(1/derivatives[-1]) if derivatives[-1] else None,'solver_success':bool(result.success),'solver_message':str(result.message),'tail_curvature_error_bound_l0':mp.nstr(tower.tail_error(mp.mpf(0),mp.mpc(z)),40)};emit(pop+'_ch'+str(ch)+'_n'+str(n)+'_candidate'+str(len(candidates)),row);candidates.append(row)
     if w.real>0 and w.imag>0 and abs(displacement)<1e-6*(1+abs(z)) and not any(abs(z-prior)<1e-5*(1+abs(z)) for prior in found):found.append(z);break
    else:continue
    break
   emit(pop+'_ch'+str(ch)+'_n'+str(n)+'_summary',{'candidates':len(candidates),'all_found_z':[enc(z) for z in found],'claim_limit':'Coordinates are estimates; local contour and continuum-enclosure verification are separate.'})
 emit('coverage',{'populations':4,'KK_seed_indices':[5,10,20,40],'global_zero_count':'Not inferred from this probe.'})

if __name__=='__main__':main()
