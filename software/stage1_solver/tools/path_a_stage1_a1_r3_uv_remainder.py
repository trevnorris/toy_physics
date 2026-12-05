"""Explicit complete-spectrum R3-smooth Euclidean UV remainder bounds.

The result supplies a uniform nonzero-axis exterior when its inequalities
resolve. It does not count zeros in the remaining finite interval or in a
complex sheet. Saved continuum eigenvalue enclosures and their full tail stay
inside every bound.
"""
import json,copy
from pathlib import Path
from fractions import Fraction as F
import sympy as sy
import mpmath as mp
from path_a_stage1_a1_r3_smooth_enclosed_logtail import EnclosedTower
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');identities=json.loads((D/'r3_resolvent_uv_identity_sympy.json').read_text());out={}
def txt(x):return mp.nstr(x,90)
def enc(x):return [txt(lo(x)),txt(hi(x))]
def emit(k,v):out[k]=v;(D/'r3_uv_remainder.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def up(x):return iv.mpf(hi(x))
def read(pair):
 a,b=map(F,pair);pad=F(1,10**80)*(1+max(abs(a),abs(b)));return iv.mpf([iq(a-pad).a,iq(b+pad).b])
def jl(r):
 def term(x):return 0 if lo(x)==hi(x)==0 else x*x*iv.log(x)
 return (term(r+2)-2*term(r+1)+term(r))/2-iq(F(3,2))
def g(poly,scale):return scale*(-4*poly[0]+4*poly[1]+12*poly[2])
def dconstant(poly,scale):return scale*(8*poly[0]-24*poly[2])
def single_error(poly,scale):return abs(scale)*(30*abs(poly[0])+18*abs(poly[1])+66*abs(poly[2]))
emit('proof',{'identity_source':'r3_resolvent_uv_identity_sympy.json and independent Wolfram verification','decomposition':'K(q)=q[ell0 I1(r)+ellPlus sum_n>=1 I1(lambda_n+r)] + Ktilde0(q,r)+sum_n>=1 KtildePlus(q,lambda_n+r). The free reference for its tilde part is one half of the full theta tower with polynomial pPlus, plus the single mode with polynomial p0-pPlus/2 at r, minus pPlus at r+a, a=(pi/L)^2.','spectral_error':'At every q>0 the difference between the actual and free positive tilde towers is at most Cmass*sum_n>=1 |log[(lambda_n+r)/(a(n+1)^2+r)]|. The finite80 intervals and entire logarithmic Pruefer tail bound this sum.','form':'For q>=q_start=4(a+r+2), K_E(q)/h = Alinear*q + Bsqrt*sqrt(q) + Clog*log(q) + Dconstant + remainder, |remainder|<=E_uniform. All Alinear,Bsqrt,Dconstant intervals enclose the same actual continuum parameters. Clog is exact rational.','exterior_logic':'After division by q, sqrt(q), or log(q), the adverse remainder ratios decrease beyond the listed q. A strict positive lower bound for the leading signed expression therefore excludes every larger positive Euclidean zero.','scope':'Both channels of all fixed R3-smooth preparations. This is a positive-axis exterior proof, not an interior or complex census. No finite KK tail is assigned zero.'})
N=512;zf=sum(iq(F(1,n**5)) for n in range(1,N+1));zeta=zf+iv.mpf([iq(F(1,4*(N+1)**4)).a,iq(F(1,4*N**4)).b]);emit('zeta5',{'interval':enc(zeta),'finite_terms':N})
resolved=[]
for eps in ['0p1','0p01','0p001']:
 source=json.loads((D/f'r3_interval_serialized8192_eps{eps}.json').read_text());epsilon=iq(F(source['continuum_operands']['epsilon']));v=iv.sqrt((1+epsilon)/epsilon);length=read(enc(2*iv.log(v+iv.sqrt(v*v+1))));aa=(iv.pi/length)**2;source=copy.deepcopy(source);source['continuum_operands']['length_interval']=enc(length);mass_cache={}
 for name,species in populations():
  mass=F(species[0][2])**2
  if mass not in mass_cache:
   model=EnclosedTower(source,8192,species,0);r=iq(mass);positive_low=sum(model.I1(iv.mpf(hi(x))+r) for x in model.intervals)+iv.mpf(lo(model.tail_I1));positive_high=sum(model.I1(iv.mpf(lo(x))+r) for x in model.intervals)+iv.mpf(hi(model.tail_I1));positive=iv.mpf([positive_low.a,positive_high.b]);finite_logs=[up(abs(iv.log((lam+r)/(aa*(n+1)**2+r)))) for n,lam in enumerate(model.intervals,1)];J=model.count+2;M=4*J;logsum=sum(iv.log(iq(F(n,J)))/n**2 for n in range(J,M+1))+(iv.log(iq(F(M,J)))+1)/M;tail=(model.phase_tail_operands['D_at_start']*model.power_sums[2]+model.phase_tail_operands['beta']*logsum)/model.lower_quadratic;logdistance=up(sum(finite_logs)+tail);mass_cache[mass]=(model.I1(r),positive,logdistance)
   emit('eps'+eps+'_mass'+str(mass).replace('/','over')+'_spectral_operands',{'mass_squared':str(mass),'length':enc(length),'free_a':enc(aa),'zero_I1':enc(model.I1(r)),'positive_I1':enc(positive),'finite_absolute_log_bounds':list(map(enc,finite_logs)),'complete_log_tail_upper':enc(tail),'total_log_distance_upper':enc(logdistance),'tail_validity_margin':enc(model.phase_tail_operands['monotonicity_margin'])})
  I1zero,I1positive,logdistance=mass_cache[mass];r=iq(mass)
  for ch,label in enumerate(['FW','FR']):
   scale=1 if ch==0 else -6;zrow=identities[name+'_zero_mode_'+label];prow=identities[name+'_positive_KK_'+label];p0=list(map(F,zrow['polynomial']));pp=list(map(F,prow['polynomial']));pc=[x-y/2 for x,y in zip(p0,pp)];ell0=F(zrow['local_q_I1_coefficient']);ellp=F(prow['local_q_I1_coefficient']);A=iq(ell0)*I1zero+iq(ellp)*I1positive;B=iq(F(scale)*(pp[1]+F(3,2)*pp[2]))*iv.pi*length;C=g(pc,scale)-g(pp,scale);constant=iq(dconstant(pc,scale)-dconstant(pp,scale))-iq(g(pc,scale))*jl(r)+iq(g(pp,scale))*jl(r+aa)
   spectral_error=iq(F(prow['mass_derivative_norm_coefficient']))*logdistance
   continuous_error=abs(scale)*iq(4*abs(pp[0])+4*abs(pp[1])+12*abs(pp[2]))*length*iv.sqrt(r+2)
   h0w=4+16*iv.sqrt(2)+6*iv.sqrt(2)*zeta/length**4;hjw=iq(F(8,3))+6*zeta/length**4;winding_error=abs(scale)*(iq(abs(pp[0]))*h0w+iq(abs(pp[1])+3*abs(pp[2]))*hjw)
   finite_error=iq(single_error(pc,scale)+single_error(pp,scale));error=up(spectral_error+continuous_error+winding_error+finite_error);qstart=4*(aa+r+2);key='eps'+eps+'_'+name+'_'+label
   raw={'mass_squared':str(mass),'length':enc(length),'a':enc(aa),'zero_polynomial':list(map(str,p0)),'positive_polynomial':list(map(str,pp)),'difference_polynomial':list(map(str,pc)),'ell0':str(ell0),'ellPlus':str(ellp),'Alinear':enc(A),'Bsqrt':enc(B),'Clog':str(C),'Dconstant':enc(constant),'spectral_error':enc(spectral_error),'theta_continuous_error':enc(continuous_error),'theta_winding_error':enc(winding_error),'single_mode_log_error':enc(finite_error),'E_uniform':enc(error),'q_start':enc(qstart)};emit(key+'_operands',raw)
   if ell0 or ellp:
    if lo(A)<=0<=hi(A):emit(key+'_unresolved',{'reason':'The actual local coefficient enclosure contains zero.'});continue
    kind='linear';sign=1 if lo(A)>0 else -1
   elif F(scale)*(pp[1]+F(3,2)*pp[2]):kind='sqrt';sign=1 if lo(B)>0 else -1
   elif C:kind='log';sign=1 if C>0 else -1
   else:emit(key+'_unresolved',{'reason':'All three displayed leading coefficients vanish.'});continue
   success=None
   for power in range(4,4097):
    q0=2**power
    if q0<hi(qstart):continue
    qq=iq(q0)
    if kind=='linear':lower=iv.mpf(lo(abs(A)))*qq-up(abs(B))*iv.sqrt(qq)-abs(iq(C))*iv.log(qq)-up(abs(constant))-error
    elif kind=='sqrt':lower=iv.mpf(lo(abs(B)))*iv.sqrt(qq)-abs(iq(C))*iv.log(qq)-up(abs(constant))-error
    else:lower=abs(iq(C))*iv.log(qq)-up(abs(constant))-error
    emit(key+'_power'+str(power)+'_raw',{'q_threshold':q0,'signed_lower_bound_at_threshold':enc(lower),'leading_kind':kind,'leading_sign':sign});good=lo(lower)>0;emit(key+'_power'+str(power)+'_assessment',{'uniform_nonzero_axis_exterior':bool(good)})
    if good:success={'q_threshold':q0,'leading_kind':kind,'kernel_sign':sign,'signed_lower_bound_at_threshold':enc(lower),'finite_axis_interval_remaining':[0,q0]};break
   if success:emit(key+'_exterior',success);resolved.append(key)
   else:emit(key+'_unresolved',{'reason':'Displayed power-of-two scan did not yield a strict exterior margin.'})
emit('coverage',{'population_channels':96,'resolved_Euclidean_exteriors':len(resolved),'finite_axis_counts_complete':False,'complex_census_complete':False})
