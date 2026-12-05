"""Locate the already-proved unique scalar spin-2 maxima with continuum bounds.

New derivative observables, not a replay of completed zero searches. Composite
trapezoid/midpoint bounds use exact concavity of t/(r+q*t) as a beta function.
"""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
import numpy as np
import sympy as sy
from scipy.optimize import brentq
from path_a_stage1_a1_r3_stable_euclidean import StableTower,zero_beta_integrals,ld
from path_a_stage1_a1_r3_smooth_enclosed_logtail import EnclosedTower
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi

def main():
 p=argparse.ArgumentParser();p.add_argument('--epsilon',required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');grid=json.loads((D/f'r3_smooth_grid_eps{a.epsilon}.json').read_text());brackets=json.loads((D/f'r3_interval_serialized8192_eps{a.epsilon}.json').read_text());out={};tower=StableTower(grid['Richardson_N65536']['positive_lambda_over_kappa2'],grid['scope']['epsilon']);species=dict(populations())
 def txt(x):return mp.nstr(x,85)
 def enc(x):return [txt(lo(x)),txt(hi(x))]
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 emit('scope',{'epsilon':grid['scope']['epsilon'],'window':'R3-smooth','channel':'spin2','xi':'1/12','physical_maximum_count_source':'euclidean_monotonicity.json','derivative':'K2_Eprime/h=(int_0^1 t E(beta) dbeta-xi I1_total)/2, t=(1-beta^2)/4.','quadrature_proof':'I1(x)=int_0^1 da db /(x+a+b). For r>=0, d2/dbeta2[t/(r+q*t)]=-r/(2(r+q*t)^2)-r*q*beta^2/(2(r+q*t)^3)<=0. Thus composite trapezoid is a lower bound and midpoint is an upper bound, including the limiting massless case.','tail':'Complete lower/upper quadratic comparison, with Jensen lower I1(lambda+x)>=1/(lambda+x+1); no finite tail substituted for the physical tower.'})
 bb,rr,qq=sy.symbols('beta r q',positive=True);tt=(1-bb**2)/4;gg=tt/(rr+qq*tt);formula=-rr/(2*(rr+qq*tt)**2)-rr*qq*bb**2/(2*(rr+qq*tt)**3);emit('quadrature_concavity_sympy',{'second_derivative':str(sy.factor(sy.diff(gg,bb,2))),'difference':str(sy.simplify(sy.diff(gg,bb,2)-formula))})
 for mass in ['0','0.1']:
  name='Pop-Sxi_xi1over12_m'+mass;m2=ld(mass)**2
  def estimate(q):
   mom=zero_beta_integrals(ld(q),m2,48)+tower.beta_integrals(ld(q),m2,48);return float((mom[2]-mom[3])/8-mom[0]/24)
  high=1.
  while estimate(high)>0:high*=2
  center=brentq(estimate,1e-8,high,xtol=1e-12,rtol=1e-14);emit(name+'_comparison_maximum',{'Q2_over_kappa2':repr(center),'comparison_spectrum':'Saved high-mesh estimate with full quadratic tail; this is a search center, not the actual continuum coordinate.'})
  model=EnclosedTower(brackets,8192,species[name],0);massiv=iq(F(mass)**2);J=model.count+2;ps=model.power_sums[2]
  def tail(x):return iv.mpf([(ps/(model.upper_quadratic+(x+1)/J**2)).a,(ps/model.lower_quadratic).b])
  def E(x):
   v=model.I1(x);low=sum(model.I1(iv.mpf(hi(r))+x) for r in model.intervals);high=sum(model.I1(iv.mpf(lo(r))+x) for r in model.intervals);tt=tail(x);return v+iv.mpf([(low+iv.mpf(lo(tt))).a,(high+iv.mpf(hi(tt))).b])
  total=E(massiv);cache={}
  def derivative(q,N):
   key=str(q);cache.setdefault(key,{})
   def point(b):
    if b not in cache[key]:
     t=(1-iq(b)**2)/4;cache[key][b]=t*E(massiv+iq(q)*t) if b!=1 else iv.mpf(0)
    return cache[key][b]
   trap=(point(F(0))/2+point(F(1))/2+sum(point(F(j,N)) for j in range(1,N)))/N;mid=sum(point(F(2*j+1,2*N)) for j in range(N))/N;integral=iv.mpf([trap.a,mid.b]);answer=(integral-iq(F(1,12))*total)/2
   emit(name+'_q'+str(q).replace('/','over')+'_N'+str(N),{'q':str(q),'trapezoid':enc(trap),'midpoint':enc(mid),'I1_total':enc(total),'derivative_enclosure':enc(answer)})
   return answer
  certified=False
  for fraction in [F(1,100),F(1,50),F(1,25),F(2,25),F(4,25)]:
   c=F(str(center));left=c*(1-fraction);right=c*(1+fraction)
   for N in [64,128,256]:
    dl=derivative(left,N);dr=derivative(right,N);valid=lo(dl)>0 and hi(dr)<0;emit(name+'_radius'+str(fraction).replace('/','over')+'_N'+str(N)+'_assessment',{'derivative_signs_certified':valid})
    if valid:
     emit(name+'_maximum_enclosure',{'Q2_over_kappa2':[str(left),str(right)],'decimal_outward_interval':enc(iv.mpf([iq(left).a,iq(right).b])),'uniqueness':'Previously independently verified strict scalar spin-2 concavity.','mesh':8192,'beta_panels':N,'full_KK_tail_retained':True});certified=True;break
   if certified:break
  if not certified:emit(name+'_unresolved',{'comparison_center':repr(center)})
 emit('coverage',{'prepared_maxima':2,'certified_maxima':sum(k.endswith('_maximum_enclosure') for k in out),'global_complex_census':False})
if __name__=='__main__':main()
