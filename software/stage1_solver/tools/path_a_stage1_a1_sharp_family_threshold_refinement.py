"""Tighten the sufficient index of established sharp pole families.

Reuse all completed spectral moments and asymptotic coefficient derivations.
Only new uniform-bound parameters are evaluated; this is not an exterior
exhaustiveness proof or a replay of completed pole searches.
"""
import json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');prior=json.loads((D/'sharp_all_domains.json').read_text());out={};chosen=[]
def txt(x):return mp.nstr(x,90)
def enc(x):return [txt(lo(x)),txt(hi(x))]
def emit(k,v):out[k]=v;(D/'sharp_family_threshold_refinement.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def interval(pair):
 a,b=map(F,pair)
 if a==b==0:return iv.mpf(0)
 pad=F(1,10**88)*(1+max(abs(a),abs(b)));return iv.mpf([iq(a-pad).a,iq(b+pad).b])
emit('scope',{'source':'sharp_all_domains.json','reuse':'All original raw moments and coefficient derivations, with explicit decimal outward padding. Only the sufficient uniform-family threshold is refined.','uniformity':'For y>=Y>=128 and Y>44|d-e|, every adverse y-dependent factor in the original bounds is bounded by its Y value; fixed-point displacement decreases because (4|d-e| log y+C)/y decreases.','exterior_exhaustiveness':False,'finite_poles_replayed':False})
for key,row in prior.items():
 if not key.endswith('_uniform_bounds'):continue
 base=key[:-len('_uniform_bounds')];op=prior[base+'_operands'];emit(base+'_operands',op);degree=op['d'];exponent=F(op['e']);P=int(exponent+F(3,2));D1=interval(op['D1']);D0=interval(op['D0']);DD=D1 if degree else D0;E=interval(op['E']);Sa=list(map(interval,op['S_absolute']));Se=list(map(interval,op['S_exp_remainder']));S=list(map(interval,op['S_signed']));alg1,alg2,alg3=map(interval,op['algebraic_remainder_coefficients']);dl=iv.mpf(lo(abs(DD)));sl=iv.mpf(lo(abs(S[P])));qq=abs(iq(F(degree)-exponent));power=iq(exponent);eta=iq(F(1,10));oldR=row['R_scaled'];candidates=sorted(set((oldR*f.numerator+f.denominator-1)//f.denominator for f in [F(1,4),F(3,8),F(1,2),F(3,4),F(1)]));trials=[];valid=None
 for y in [2**n for n in range(7,42)]:
  for R in candidates:
   if y<R or y<=44*hi(qq):continue
   yy=iq(y);rr=iq(F(R,y));zmin=yy-rr;dlo=iq(F(1,4))-qq/zmin;dhi=iq(F(1,4))+qq/zmin;leading=(1-rr/yy)**degree*(R*dlo-R**2*dhi*dhi*iv.exp(rr*dhi)/(2*yy));ex=iv.exp(rr/4)*(1-rr/yy)**(-abs(power))*(Se[P]*yy/zmin+sum(Sa[p]*yy/zmin**(P-p)+Se[p]*yy/zmin**(P-p+1) for p in range(P)))/sl;al=((abs(D0)+alg1/zmin+alg2/zmin**2+alg3/zmin**3) if degree else yy*(alg1/zmin+alg2/zmin**2+alg3/zmin**3))/dl;mar=leading-ex-al
   constant=4*iv.mpf(hi(abs(iv.log(abs(DD/E)))))+4*iv.pi;ell=4*qq*iv.log(yy)+constant+2*iv.pi*qq;disp=4*qq*ell/(yy-ell);lip=4*qq/(yy-ell-1);sector=eta*(yy-ell-1)-(4*qq*iv.log(yy)+constant+1)
   operands={'R_scaled':R,'Y_min':y,'scaled_leading_lower':enc(leading),'scaled_exponential_remainder_upper':enc(ex),'scaled_algebraic_remainder_upper':enc(al),'margin':enc(mar),'leading_fixed_point_displacement_upper':enc(disp),'leading_fixed_point_Lipschitz_upper':enc(lip),'sector_margin':enc(sector)};emit(base+'_trial'+str(len(trials))+'_raw',operands);ok=lo(mar)>0 and hi(disp)+hi(lip)<1 and lo(sector)>0;emit(base+'_trial'+str(len(trials))+'_assessment',{'uniform_family_bound':ok});trials.append((R,y))
   if ok:valid=operands;break
  if valid:break
 if valid is None:emit(base+'_unresolved',{'prior_valid_threshold':row});continue
 valid['n_min_sufficient']=int(mp.ceil(mp.mpf(valid['Y_min'])/(8*mp.pi)))+2;valid['prior_n_min_sufficient']=row['n_min_sufficient'];valid['leading_family']=row['leading_family'];valid['omega_consequence']=row['omega_consequence'];emit(base+'_uniform_bounds',valid);chosen.append(valid)
emit('coverage',{'refined_families':len(chosen),'largest_sufficient_index':max(x['n_min_sufficient'] for x in chosen),'smallest_sufficient_index':min(x['n_min_sufficient'] for x in chosen),'global_exterior_exhaustiveness':False,'remaining_finite_gap':'Any roots below these sufficient family thresholds still require the separate finite/global census.'})
