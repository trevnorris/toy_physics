"""Large-index families on the explicitly oriented +1 adjacent R1 sheet.

Physical asymptotic moments are reused. The exact threshold monodromy is
expanded independently, including its bounded remainder. This does not claim
exterior exhaustiveness or replace the remaining finite catalog.
"""
import json,math
from fractions import Fraction as F
from pathlib import Path
import sympy as sy
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;Dpath=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');old=json.loads((Dpath/'sharp_all_domains.json').read_text());out={};x=sy.symbols('x');counts=[];aliases=[]
def txt(x):return mp.nstr(x,90)
def enc(v):return [txt(lo(v)),txt(hi(v))]
def emit(k,v):out[k]=v;(Dpath/'sharp_adjacent_families.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def interval(pair):
 a,b=map(F,pair)
 if a==b==0:return iv.mpf(0)
 pad=F(1,10**88)*(1+max(abs(a),abs(b)));return iv.mpf([iq(a-pad).a,iq(b+pad).b])
def frac(v):return F(int(sy.numer(v)),int(sy.denom(v)))
emit('scope',{'regulator':'R1','sheet':'adjacent_plus1 as defined by +2*pi*i times the exact threshold primitive in sharp_series.py; conjugation gives opposite orientation.','physical_reuse':'sharp_all_domains.json','monodromy':'Delta K=scale*2*pi*i*z^2*sum_l p_l*(1-4*m^2/z)^(l+1/2)/(2*l+1)','remainder':'For |4m²/z|<1, the binomial tail after degree4 is bounded by the absolute degree5 coefficient times |1/z|^5/(1-|4m²/z|). For half-integer exponents 1/2,3/2,5/2 all subsequent coefficient ratios have magnitude below one.','exterior_exhaustiveness':False})
for name,species in populations():
 for ch,label in enumerate(['FW','FR']):
  base='R1_'+name+'_'+label;op=old[base+'_operands'];poly=[F(0)]*3;mass=F(species[0][2])**2;scale=1 if ch==0 else 6
  for spin,xi,m,n in species:
   _,w,r=beta_weights(spin,xi);poly=[a+n*b for a,b in zip(poly,[w,r][ch])]
  mon=sum(sy.Rational(p.numerator,p.denominator)*(1-4*sy.Rational(mass.numerator,mass.denominator)*x)**sy.Rational(2*l+1,2)/sy.Integer(2*l+1) for l,p in enumerate(poly));ser=sy.series(mon,x,0,6).removeO().expand();coeff=[frac(ser.coeff(x,j)) for j in range(6)];tailnorm=sum(abs(F(poly[l],2*l+1)*frac(sy.binomial(sy.Rational(2*l+1,2),5)))* (4*mass)**5 for l in range(3))
  emit(base+'_monodromy',{'mass_squared':str(mass),'beta_polynomial':list(map(str,poly)),'expression':str(mon),'inverse_z_coefficients':list(map(str,coeff)),'degree5_absolute_sum':str(tailnorm)})
  if mass==0 and coeff[0]==0:emit(base+'_alias',{'identical_to':'physical','reason':'Exact zero monodromy at this mass and channel.'});aliases.append(base);continue
  D0=iv.mpc(interval(op['D0']),2*iv.pi*scale*iq(coeff[2]));D1=iv.mpc(interval(op['D1']),2*iv.pi*scale*iq(coeff[1]));D2=iv.mpc(0,2*iv.pi*scale*iq(coeff[0]));Ds=[D0,D1,D2];degree=2 if coeff[0] else 1 if coeff[1] or any(F(v['D1_coefficient']) for v in op['levels']) else 0;DD=Ds[degree];dl=iv.mpf(lo(abs(DD)));exponent=F(op['e']);P=int(exponent+F(3,2));E=interval(op['E']);S=list(map(interval,op['S_signed']));Sa=list(map(interval,op['S_absolute']));Se=list(map(interval,op['S_exp_remainder']));sl=iv.mpf(lo(abs(S[P])));alg=list(map(interval,op['algebraic_remainder_coefficients']));alg[0]+=2*iv.pi*scale*abs(iq(coeff[3]));alg[1]+=2*iv.pi*scale*abs(iq(coeff[4]));jump5=2*iv.pi*scale*iq(tailnorm);qq=abs(iq(F(degree)-exponent));power=iq(exponent);rough=hi((sum(Se)+sum(Sa))/sl+(sum(abs(v) for v in Ds[:degree])+sum(alg)+jump5)/dl);baseR=int(mp.ceil(8*(1+rough)));choices=sorted(set([max(1,baseR//2),baseR,2*baseR]));emit(base+'_operands',{'physical_operands':op,'D_coefficients':[{'real':enc(v.real),'imag':enc(v.imag)} for v in Ds],'d':degree,'e':str(exponent),'scale':scale,'adjacent_algebraic_remainder_coefficients':list(map(enc,alg)),'additional_degree5_bound':enc(jump5),'candidate_scaled_radii':choices});valid=None;trial=0
  for y in [2**n for n in range(8,43)]:
   for R in choices:
    if y<R or y<=44*hi(qq):continue
    yy=iq(y);rr=iq(F(R,y));zmin=yy-rr;dlo=iq(F(1,4))-qq/zmin;dhi=iq(F(1,4))+qq/zmin;leading=(1-rr/yy)**degree*(R*dlo-R**2*dhi**2*iv.exp(rr*dhi)/(2*yy));ex=iv.exp(rr/4)*(1-rr/yy)**(-abs(power))*(Se[P]*yy/zmin+sum(Sa[p]*yy/zmin**(P-p)+Se[p]*yy/zmin**(P-p+1) for p in range(P)))/sl
    lowerpoly=sum(abs(Ds[j])*(1+rr/yy)**j*yy**(1+j-degree) for j in range(degree));third=alg[2]+jump5/(1-4*iq(mass)/zmin);al=(lowerpoly+yy**(1-degree)*(alg[0]/zmin+alg[1]/zmin**2+third/zmin**3))/dl;margin=leading-ex-al;constant=4*iv.mpf(hi(abs(iv.log(abs(DD/E)))))+4*iv.pi;ell=4*qq*iv.log(yy)+constant+2*iv.pi*qq;disp=4*qq*ell/(yy-ell);lip=4*qq/(yy-ell-1);sector=iq(F(1,10))*(yy-ell-1)-(4*qq*iv.log(yy)+constant+1);row={'R_scaled':R,'Y_min':y,'leading_lower':enc(leading),'exponential_remainder_upper':enc(ex),'algebraic_remainder_upper':enc(al),'margin':enc(margin),'fixed_point_displacement':enc(disp),'fixed_point_Lipschitz':enc(lip),'sector_margin':enc(sector)};emit(base+'_trial'+str(trial)+'_raw',row);ok=lo(margin)>0 and hi(disp)+hi(lip)<1 and lo(sector)>0;emit(base+'_trial'+str(trial)+'_assessment',{'adjacent_family_established':ok});trial+=1
    if ok:valid=row;break
   if valid:break
  if valid:
   valid['n_min_sufficient']=int(mp.ceil(mp.mpf(valid['Y_min'])/(8*mp.pi)))+2;valid['leading_equation']='z=4(d-e)Log(z)+4Log(-D_d/E)+8*pi*i*n';valid['full_zero_disk']='Radius R_scaled/Im(z_n) about each leading fixed point.';emit(base+'_family',valid);counts.append(base)
  else:emit(base+'_unresolved',{'reason':'No sufficient parameter pair found among the displayed raw bounds.'})
emit('coverage',{'preparation_channels':32,'new_adjacent_families':len(counts),'exact_physical_aliases':len(aliases),'unresolved':32-len(counts)-len(aliases),'global_exterior_exhaustiveness':False})
