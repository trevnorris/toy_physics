"""Enclose every sufficiently high sharp zero in the vertical sector.

This uses the completed uniform asymptotic and Rouche bounds. It proves a
converse to family existence only in |Re z| <= |Im z|/10. Real-axis sectors
and the finite intervening region remain explicit exclusions.
"""
import json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
import sympy as sy
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi

mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
physical=json.loads((D/'sharp_family_threshold_refinement.json').read_text())
adjacent=json.loads((D/'sharp_adjacent_families.json').read_text());out={}
def txt(x):return mp.nstr(x,90)
def enc(x):return [txt(lo(x)),txt(hi(x))]
def emit(k,v):
 out[k]=v;(D/'sharp_vertical_exhaustion.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({'key':k,'value':v}),flush=True)
def interval(pair):
 a,b=map(F,pair)
 if a==b==0:return iv.mpf(0)
 pad=F(1,10**86)*(1+max(abs(a),abs(b)))
 return iv.mpf([iq(a-pad).a,iq(b+pad).b])

emit('proof',{
 'sector':'y=Im z>0, |Re z|<=y/10; reflected sectors follow with conjugated sheet orientation.',
 'reused_estimate':'K=D z^d + E exp(z/4) z^e + R_a + R_e, |R_a/(D z^d)|<=Abar(Y)/y and |R_e/(E exp(z/4) z^e)|<=Bbar(Y)/y for every y>=Y.',
 'zero_constraint':'At a zero put w=-(E/D) exp(z/4) z^(e-d). Then |1-w| <= C/(y-B), C=Abar+Bbar, B=Bbar. If y>B+C this disk excludes zero and |Log w|<=C/(y-B-C).',
 'integer_label':'z=4(d-e)Log z+4Log(-D/E)+8*pi*i*n+4Log w, with principal Log z in the upper half plane. Therefore n>=(y-4|d-e|pi-4pi-4C/(y-B-C))/(8pi).',
 'fixed_point':'On the radius-delta disk about z use T(v)=4(d-e)Log v+4Log(-D/E)+8pi*i*n. Let L=4|d-e|/(Y-1), V=4C/[(1-(B+C)/Y)(1-L)], delta(y)=V/y. If L<1 and V/Y<1, T maps this disk to itself and is a contraction. Its unique fixed point is z_n and |z-z_n|<=V/y.',
 'identification':'Two fixed points with the same integer label and imaginary part >4|d-e| coincide, by integrating Tprime along their straight connecting segment in that upper half plane. The recorded family construction supplies the same fixed point for n>=n_min.',
 'coverage_test':'|z-z_n| Im(z_n) <= V(1+V/Y^2). When this is smaller than the already certified R_scaled, every such zero lies in an existing one-zero Rouche disk; no additional vertical-sector zero is possible.',
 'uniformity':'Abar and Bbar are nonincreasing in Y. All adverse rational factors and the integer-label lower bound improve when y increases. The mass-monodromy remainder uses 1/(1-4m²/Y).',
 'exclusions':'This is not a proof for |Re z|>|Im z|/10, or for |Im z| below the listed bound. No global census is declared.'})

aa,bb,cc,yy,ll,vv=sy.symbols('a b c y ell v')
epsilon=(aa+bb)/(1-bb);radius=4*cc/((1-(bb+cc)/yy)*(1-ll))
emit('algebra_sympy',{'zero_disk_bound':str(sy.factor(epsilon-aa-bb*(1+epsilon))),
 'contraction_radius':str(sy.factor(4*cc/(yy-bb-cc)+ll*radius/yy-radius/yy)),
 'uniform_distance_conversion':str(sy.expand((vv/yy)*(yy+vv/yy)-vv*(1+vv/yy**2)))})

cases=[]
for key,row in physical.items():
 if not key.endswith('_uniform_bounds'):continue
 base=key[:-len('_uniform_bounds')];op=physical[base+'_operands'];degree=op['d']
 coeff=[iv.mpc(interval(op['D0'])),iv.mpc(interval(op['D1']))]
 cases.append((base+'_physical',op,row,coeff,list(map(interval,op['algebraic_remainder_coefficients'])),iv.mpf(0),F(0)))
for key,row in adjacent.items():
 if not key.endswith('_family'):continue
 base=key[:-len('_family')];op=adjacent[base+'_operands'];p=op['physical_operands'];coeff=[iv.mpc(interval(v['real']),interval(v['imag'])) for v in op['D_coefficients']]
 cases.append((base+'_adjacent_plus1',dict(p,d=op['d']),row,coeff,list(map(interval,op['adjacent_algebraic_remainder_coefficients'])),interval(op['additional_degree5_bound']),F(adjacent[base+'_monodromy']['mass_squared'])))

completed=[]
for name,op,family,coeff,alg,jump,mass in cases:
 degree=op['d'];exponent=F(op['e']);P=int(exponent+F(3,2));qq=abs(iq(F(degree)-exponent));dl=iv.mpf(lo(abs(coeff[degree])))
 Sa=list(map(interval,op['S_absolute']));Se=list(map(interval,op['S_exp_remainder']));S=list(map(interval,op['S_signed']));sl=iv.mpf(lo(abs(S[P])));R=family['R_scaled'];nmin=family['n_min_sufficient']
 operands={'d':degree,'e':str(exponent),'D_moduli':list(map(lambda z:enc(abs(z)),coeff)),'S_leading_modulus':enc(abs(S[P])),'S_absolute':list(map(enc,Sa)),'S_exp_remainder':list(map(enc,Se)),'algebraic_remainder_coefficients':list(map(enc,alg)),'additional_degree5_bound':enc(jump),'mass_squared':str(mass),'R_scaled':R,'family_Y_min':family['Y_min'],'family_n_min':nmin}
 emit(name+'_operands',operands);accepted=None
 for power in range(8,61):
  Y=2**power
  if Y<family['Y_min'] or Y<=4*mass:continue
  y=iq(Y);third=alg[2]+jump/(1-4*iq(mass)/y)
  aa=(sum(abs(coeff[j])*y**(1+j-degree) for j in range(degree))+y**(1-degree)*(alg[0]/y+alg[1]/y**2+third/y**3))/dl
  bb=(Se[P]+sum(Sa[p]/y**(P-p-1)+Se[p]/y**(P-p) for p in range(P)))/sl
  # Use upper endpoints as constants in the scalar majorant, avoiding interval
  # dependency in the monotonicity argument.
  A=iv.mpf(hi(aa));B=iv.mpf(hi(bb));C=A+B;L=4*qq/(y-1)
  emit(name+'_Y'+str(Y)+'_majorant_raw',{'Abar':enc(aa),'Bbar':enc(bb),'C':enc(C),'contraction_L':enc(L),'denominator_margin':enc(y-B-C)})
  if lo(y-B-C)<=0 or hi(L)>=1:continue
  V=4*C/((1-(B+C)/y)*(1-L));scaled=V*(1+V/y**2);label=(y-4*qq*iv.pi-4*iv.pi-4*C/(y-B-C))/(8*iv.pi)
  raw={'Y_min':Y,'V':enc(V),'distance_at_Y_upper':enc(V/y),'scaled_distance_bound':enc(scaled),'family_disk_radius_coefficient':R,'integer_label_lower_bound':enc(label),'family_minimum_index':nmin,'identification_imaginary_lower':enc(y-V/y-4*qq)}
  emit(name+'_Y'+str(Y)+'_raw',raw)
  ok=hi(V/y)<1 and hi(scaled)<R and lo(label)>=nmin and lo(y-V/y-4*qq)>0
  emit(name+'_Y'+str(Y)+'_assessment',{'all_sector_zeros_in_existing_disks':bool(ok)})
  if ok:accepted=raw;break
 if accepted:
  emit(name+'_sector_coverage',accepted);completed.append(name)
 else:emit(name+'_unresolved',{'reason':'Displayed majorants did not give coverage inside existing certified disks.'})
emit('coverage',{'cases':len(cases),'vertical_sector_exhaustions':len(completed),'physical_reflection':'Same physical function by reality.','adjacent_reflection':'Conjugation exchanges +1 and -1 orientations. The identical modulus bounds also establish the companion upper families and hence the +1 lower families.','adjacent_aliases':[k for k in adjacent if k.endswith('_alias')],'near_real_axis_sectors_complete':False,'finite_intervening_region_complete':False,'global_exterior_complete':False})
