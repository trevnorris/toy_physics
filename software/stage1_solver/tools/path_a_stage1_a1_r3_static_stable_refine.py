"""Refine affected static Fourier samples using the independently checked stable kernel.

All prior low-momentum samples and sign certificates are reused. The original
precision-limited outputs remain untouched. This is a new convergence leg.
"""
import argparse,json,math
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
import numpy as np
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r3_stable_euclidean import StableTower,zero_beta_integrals,stable_kernel,ld,i1_array

def main():
 p=argparse.ArgumentParser();p.add_argument('--prior',type=Path,required=True);p.add_argument('--grid',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=80;prior=json.loads(a.prior.read_text());grid=json.loads(a.grid.read_text());names=prior['scope']['populations'];mass=prior['scope'].get('base_mass_over_kappa','0');mass2=ld(mass)**2;species=dict(populations());forms={};out={}
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 def strings(v):return np.asarray(v).astype(str).tolist()
 for name in names:
  emit(name+'_reused_axis_assessment',prior[name+'_axis_assessment']);levels=[]
  for positive in [False,True]:
   aa=F(0);poly=[[F(0)]*3 for _ in range(2)]
   for spin,xi,m,n in species[name]:
    az,w,r=beta_weights(spin,xi);mult=n*(2 if positive and spin=='Dirac' else 1);aa+=az*mult
    for ch,pv in enumerate([w,r]):poly[ch]=[x+mult*y for x,y in zip(poly[ch],pv)]
    if positive and spin=='Maxwell':
     az,w,r=beta_weights('scalar','0');aa+=az*n
     for ch,pv in enumerate([w,r]):poly[ch]=[x+n*y for x,y in zip(poly[ch],pv)]
   levels.append((ld(aa.numerator)/aa.denominator,np.array([[ld(x.numerator)/x.denominator for x in row] for row in poly],dtype=ld)))
  forms[name]=levels
 emit('scope',dict(prior['scope'],prior=str(a.prior),base_mass_over_kappa=mass,method='Reuse all saved k<=0.5 interpolation samples; replace affected high-k values by positive I1 quadrature and the dual-CAS integration-by-parts identity. Degree12/24, Gauss12/24 Fourier, Euler32/64/96 and both saved spectral meshes remain explicit controls.',kernel_beta_Gauss_order=48,quadratic_tail_Gauss_order=64,precision='Long double stable quadrature, checked against an independent 100-digit logarithmic evaluator at saved pilot nodes. No rigorous total Fourier-error claim.'))
 fourier_nodes={n:tuple(np.asarray(v,dtype=ld) for v in np.polynomial.legendre.leggauss(n)) for n in [12,24]};results_mesh={};kmin=ld('1e-6')
 for mesh in [32768,65536]:
  tower=StableTower(grid[f'Richardson_N{mesh}']['positive_lambda_over_kappa2'],grid['scope']['epsilon'],64);aplus=tower.I1(np.array([mass2]))[0];azero=i1_array(np.array([mass2]))[0];As={name:levels[0][0]*azero+levels[1][0]*aplus for name,levels in forms.items()};emit(f'mesh{mesh}_Einstein',{'positive_tower_I1':str(aplus),'A':{name:str(x) for name,x in As.items()},'A_minus_prior':{name:str(x-ld(prior[f'mesh{mesh}_Einstein']['A'][name])) for name,x in As.items()},'tail_bounds':tower.tail_bounds()});approximants={};edges=[]
  for degree in [12,24]:
   coeffs=[];nn=degree+1;theta=np.pi*(np.arange(nn,dtype=ld)+ld('.5'))/nn;transform=np.cos(np.arange(nn,dtype=ld)[:,None]*theta[None,:])*ld(2)/nn;transform[0]/=2
   for seg in range(33):
    old=prior[f'mesh{mesh}_degree{degree}_segment{seg}'];left,right=map(ld,old['logk_interval']);kvals=np.asarray(old['sample_k'],dtype=ld);values=np.array(old['regular_F_samples'],dtype=ld);changed=[]
    if degree==12:edges.append(left)
    for i,k in enumerate(kvals):
     if k<=ld('.5'):continue
     q=k*k;zero=zero_beta_integrals(q,mass2,48);positive=tower.beta_integrals(q,mass2,48)
     for j,name in enumerate(names):
      ke=np.array([sum(stable_kernel(q,aa,poly[ch],mom,ch) for (aa,poly),mom in zip(forms[name],[zero,positive])) for ch in [0,1]]);A=As[name];values[i,j]=[-k/ke[0]+2/(A*k),k/ke[1]-1/(A*k)]
     changed.append(i)
    coef=np.tensordot(transform,values,axes=(1,0));coeffs.append(coef);emit(f'mesh{mesh}_degree{degree}_segment{seg}',{'logk_interval':strings([left,right]),'sample_k':strings(kvals),'regular_F_samples':strings(values),'coefficients':strings(coef),'replaced_high_k_indices':changed,'new_minus_preserved_samples':strings(values-np.asarray(old['regular_F_samples'],dtype=ld))})
   if degree==12:edges.append(right)
   approximants[degree]=coeffs
  edges=np.asarray(edges,dtype=ld)
  for ir in range(17):
   radius=ld(str(mp.power(10,-1+mp.mpf(3)*ir/16)));results={}
   for degree in [12,24]:
    def approx(k):
     x=np.log(k);j=min(len(edges)-2,max(0,int(np.searchsorted(edges,x)-1)));v=(2*x-edges[j]-edges[j+1])/(edges[j+1]-edges[j]);cs=approximants[degree][j];b1=np.zeros((len(names),2),dtype=ld);b2=b1.copy()
     for c in reversed(cs[1:]):b0=c+2*v*b1-b2;b2,b1=b1,b0
     return cs[0]+v*b1-b2
    for order in [12,24]:
     xn,wn=fourier_nodes[order];pieces=[]
     for j in range(129):
      left=max(kmin,ld(j)*ld(str(mp.pi))/radius);right=ld(j+1)*ld(str(mp.pi))/radius;cuts=[left,*[np.exp(e) for e in edges[1:-1] if left<np.exp(e)<right],right];value=np.zeros((len(names),2),dtype=ld)
      for l,r in zip(cuts[:-1],cuts[1:]):
       half=(r-l)/2;mid=(r+l)/2
       for x,w in zip(xn,wn):k=mid+half*x;value+=half*w*np.sin(k*radius)*approx(k)
      pieces.append(value)
     partial=np.cumsum(pieces,axis=0);emit(f'mesh{mesh}_r{ir}_degree{degree}_gauss{order}_raw',{'r_kappa':str(radius),'half_period_integrals':strings(pieces),'IR_interval':'The existing analytic 0<k<1e-6 correction remains separate.','largest_k':str(ld(129)*ld(str(mp.pi))/radius)})
     for prefix in [16,32]:
      for M in [32,64,96]:
       weights=np.array([ld(math.comb(M,j))/ld(2)**M for j in range(M+1)]);integral=np.tensordot(weights,partial[prefix:prefix+M+1],axes=(0,0));pj=np.array([[2/As[name],-1/As[name]] for name in names])-ld(2)/ld(str(mp.pi))*integral;pot=np.array([[As[name]*(2*v[0]+v[1])/3,As[name]*(v[0]-v[1])/3] for name,v in zip(names,pj)]);key=f'd{degree}_g{order}_N{prefix}_M{M}';results[key]=pot;emit(f'mesh{mesh}_r{ir}_{key}',{'r_kappa':str(radius),'Phi_Psi_over_minus_GM_by_r':{name:strings(v) for name,v in zip(names,pot)}})
   best=results['d24_g24_N32_M96'];comparison={'Chebyshev_degree_difference':strings(best-results['d12_g24_N32_M96']),'Gauss_order_difference':strings(best-results['d24_g12_N32_M96']),'Euler_order_difference':strings(best-results['d24_g24_N32_M64']),'Euler_prefix_difference':strings(best-results['d24_g24_N16_M96']),'stable_minus_prior':strings(best-np.array([prior[f'mesh{mesh}_r{ir}_d24_g24_N32_M96']['Phi_Psi_over_minus_GM_by_r'][name] for name in names],dtype=ld))};results_mesh[mesh,ir]=best
   if mesh==65536:comparison['spectral_mesh_difference']=strings(best-results_mesh[32768,ir])
   emit(f'mesh{mesh}_r{ir}_comparisons',comparison)
 emit('coverage',{'populations':len(names),'radii':17,'spectral_meshes':2,'new_stable_high_k_evaluations':True,'preserved_low_k_samples_reused':True,'rigorous_total_error_bound':False})
if __name__=='__main__':main()
