"""New physical-sheet outer keyholes for the complete sharp bilayer tower.

The reference leading coefficients are fixed at their interval midpoints;
their entire physical uncertainty is added to the homotopy remainder. Unknown
threshold signs remain explicit conditional counts, never guessed from a
desired number of poles. Existing inner/finite jobs are not repeated.
"""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi,arg,zero_excluded
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights
mp.mp.dps=120;mp.iv.dps=110;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
def txt(x):return mp.nstr(x,95)
def enc(x):return [txt(lo(x)),txt(hi(x))]
def cb(z):return {'real':enc(z.real),'imag':enc(z.imag)}
def interval(p):
 a,b=map(F,p)
 if a==b==0:return iv.mpf(0)
 pad=F(1,10**80)*(1+max(abs(a),abs(b)));return iv.mpf([iq(a-pad).a,iq(b+pad).b])
def upper(x):return iv.mpf(hi(x))
def asin(x):return iv.atan2(x,iv.sqrt(1-x*x))
def main():
 p=argparse.ArgumentParser();p.add_argument('--epsilon-tag',required=True);p.add_argument('--population-index',type=int,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();name,species=populations()[a.population_index];out={};journal=a.output.with_suffix('.raw.jsonl').open('x')
 def emit(k,v):
  out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
 def checkpoint():a.output.write_text(json.dumps(out,indent=2)+'\n')
 def load(n):return json.loads((D/(n+'.json')).read_text())
 real=load('r3_sharp_real_sectors');vert=load('sharp_vertical_exhaustion');phys=load('sharp_family_threshold_refinement');cut=load('r3_sharp_cut_sign');audit=load('exterior_join_assessment');brackets=load('r3_brackets_interval_eps'+a.epsilon_tag)
 emit('independent_exterior_raw',audit['r3_sharp_assessment']);ready=audit['r3_sharp_assessment']['strict_independent_exclusions'];emit('independent_exterior_assessment',{'usable':ready});checkpoint()
 if not ready:raise ArithmeticError('Independent exterior bounds remain unresolved.')
 emit('scope',{'epsilon_tag':a.epsilon_tag,'population':name,'sheet':'physical','method':'Five-arc outer homotopy plus exact strictly positive cut banks. Midpoint D,E define a single reference analytic function; all coefficient uncertainty stays in the remainder. Unknown real threshold signs are retained as conditional counts.','keyhole_formula':'N_nonzero = outer_phase(K/z)/(2*pi)+(arg H(R+)-arg H(b+))/pi-origin_order. For a cut beginning at zero the origin order is removed by the limiting inner circle. For a positive threshold it subtracts the analytic origin multiplicity from the full disk count.','origin':'A!=0 gives H=K/z of order0. The scalar conformal A=0 case has order1 in FW (with a logarithm if massless) and order2 in FR. The first nonzero coefficients are fixed by the existing exact local/IR expansions, not a numerical fit.','gap_limit':'When the threshold sign is not proved, two conditional integer counts and the unresolved possibility of a threshold zero are retained. No global census is promoted in that case.','scope_limit':'No new root coordinates or adjacent-sheet atlas. These are previously uncomputed exterior contours, not repeats of the ongoing small-box jobs.'})
 angle=iv.atan2(iq(10),iq(1));sina=iv.sin(angle);casecounts=[]
 for ch in ['FW','FR']:
  base='R3sharp_eps'+a.epsilon_tag+'_'+name+'_'+ch;op=phys[base+'_operands'];proof=real[base+'_physical_exterior'];Rold=proof['real_sector_radius'];row=real[base+'_R'+str(Rold)+'_raw'];degree=op['d'];e=F(op['e']);dc=interval(op['D1'] if degree else op['D0']);ec=interval(op['E']);dm=iq(F(txt((lo(dc)+hi(dc))/2)));em=iq(F(txt((lo(ec)+hi(ec))/2)));deltad=upper(abs(dc-dm));deltae=upper(abs(ec-em));vy=vert[base+'_physical_sector_coverage']['Y_min'];major=vert[base+'_physical_Y'+str(vy)+'_majorant_raw'];Abar=upper(interval(major['Abar']));Bbar=upper(interval(major['Bbar']));cutrow=cut[name+'_'+ch];az=F(0);ap=F(0)
  for spin,xi,m,n in species:
   av,_,_=beta_weights(spin,xi);az+=n*av;ap+=n*(2 if spin=='Dirac' else 1)*av
   if spin=='Maxwell':ap+=n*F(1,6)
  einstein=iq(az)*interval(op['levels'][0]['moments']['I1'])+iq(ap)*interval(op['levels'][1]['moments']['I1']);h0=einstein/2 if ch=='FW' else -einstein;origin_order=(1 if ch=='FW' else 2) if az==ap==0 else 0;phase_at_cut=None;reason=None
  if cutrow['first_strict_cut']=='0':
   if lo(h0)>0:phase_at_cut=0;reason='Nonzero positive origin coefficient.'
   elif hi(h0)<0:phase_at_cut=1;reason='Nonzero negative origin coefficient, approached from the positive imaginary bank.'
   elif origin_order==1 and ch=='FW':phase_at_cut=0;reason='Massless conformal scalar FW: the leading z*(-log(-z)) coefficient is positive.'
  elif cutrow['first_strict_cut']=='4*m0^2' and ch=='FW' and lo(einstein)>=0:
   phase_at_cut=0;reason='Below the first positive mass threshold, integration by parts with the positive FW primitive gives C(z)>0. H=A/2+z C is strictly positive, including A=0.'
  emit(ch+'_operands',{'D_interval':enc(dc),'E_interval':enc(ec),'D_reference':enc(dm),'E_reference':enc(em),'D_uncertainty':enc(deltad),'E_uncertainty':enc(deltae),'d':degree,'e':str(e),'Abar':enc(Abar),'Bbar':enc(Bbar),'Einstein_coefficient':enc(einstein),'origin_order':origin_order,'cut_information':cutrow,'threshold_argument_over_pi':phase_at_cut,'threshold_sign_reason':reason,'exterior_radius':proof['radius'],'vertical_Y':vy,'real_sector_radius':Rold})
  previous=0
  for multiple in [2,4]:
   accepted=False
   for offset in [0,3,7,11,17,23,31,43,59,83,127]:
    R=max(multiple*proof['radius'],previous+1)+offset;rad=iq(R);left_error=upper(interval(row['left_relative_remainder']))*Rold/rad;right_error=upper(interval(row['right_relative_remainder']))*Rold/rad;tag=ch+'_R'+str(R)
    def zv(t):return rad*iv.mpc(iv.cos(t),iv.sin(t))
    def leading(z):return dm*z**degree+em*iv.exp(z/4)*z**iq(e)
    def remainder(z):
     yy=iv.mpf(lo(abs(z.imag)));return upper((Abar*upper(abs(dc))/yy+deltad)*abs(z)**degree+(Bbar*upper(abs(ec))/yy+deltae)*abs(iv.exp(z/4)*z**iq(e)))
    emit(tag+'_domain_raw',{'radius':R,'left_relative_error':enc(left_error),'right_relative_error':enc(right_error),'minimum_vertical_y':enc(rad*sina)})
    if hi(left_error)>=1 or hi(right_error)>=1 or lo(rad*sina)<vy:continue
    analytic=2*(rad*sina/4+iq(e)*angle)+2*degree*angle;phase=analytic;phaseerror=4*asin(right_error)+2*asin(left_error);bad=False
    emit(tag+'_analytic_raw',{'reference_phase':enc(analytic),'endpoint_error':enc(phaseerror)})
    for arc,(start,end) in enumerate([(angle,iv.pi-angle),(iv.pi+angle,2*iv.pi-angle)]):
     cache={};stack=[(F(0),F(1),0)];arcphase=iv.mpf(0);segments=0
     def endpoint(t):
      if t not in cache:cache[t]=leading(zv(start+iq(t)*(end-start)))
      return cache[t]
     for t in [F(0),F(1)]:
      z=zv(start+iq(t)*(end-start));ratio=remainder(z)/abs(leading(z))
      if hi(ratio)>=1:bad=True;break
      phaseerror+=asin(upper(ratio))
     if bad:break
     while stack:
      l,r,depth=stack.pop();tl=start+iq(l)*(end-start);tr=start+iq(r)*(end-start);zz=zv(iv.mpf([tl.a,tr.b]));val=leading(zz);err=remainder(zz)
      if zero_excluded(val) and lo(abs(val))>hi(err):
       vl,vr=endpoint(l),endpoint(r);inc=arg(vr*iv.mpc(vl.real,-vl.imag))
       if hi(inc)-lo(inc)<mp.mpf('1e-40'):
        arcphase+=inc;emit(tag+'_arc'+str(arc)+'_segment'+str(segments),{'left_parameter':str(l),'right_parameter':str(r),'leading_modulus_lower':txt(lo(abs(val))),'full_kernel_remainder_upper':txt(hi(err)),'phase_increment':enc(inc)});segments+=1;continue
      if depth>=90:
       emit(tag+'_unresolved_segment',{'arc':arc,'parameter':[str(l),str(r)],'depth':depth});bad=True;break
      mid=(l+r)/2;stack.extend([(mid,r,depth+1),(l,mid,depth+1)])
     if bad:break
     phase+=arcphase;emit(tag+'_arc'+str(arc)+'_raw',{'phase':enc(arcphase),'segments':segments});checkpoint()
    if bad:continue
    outer=phase-2*iv.pi+iv.mpf([-hi(phaseerror),hi(phaseerror)]);wedge=asin(right_error);argR=iv.mpf([0,hi(wedge)]) if lo(ec)>0 else iv.pi-iv.mpf([0,hi(wedge)]);conditional=[]
    for sign in ([phase_at_cut] if phase_at_cut is not None else [0,1]):
     wind=outer/(2*iv.pi)+(argR-iq(sign)*iv.pi)/iv.pi-origin_order;lower=int(mp.ceil(lo(wind)));upperint=int(mp.floor(hi(wind)));conditional.append({'threshold_argument_over_pi':sign,'winding_interval':enc(wind),'unique_nonzero_zero_count':lower if lower==upperint else None})
    raw={'outer_H_phase':enc(outer),'total_phase_error':enc(phaseerror),'argument_H_R_upper_bank':enc(argR),'origin_order':origin_order,'conditional_counts':conditional,'threshold_zero_excluded':phase_at_cut is not None};emit(tag+'_winding_raw',raw);determined=phase_at_cut is not None and conditional[0]['unique_nonzero_zero_count'] is not None;resolved=all(v['unique_nonzero_zero_count'] is not None for v in conditional);emit(tag+'_assessment',{'physical_nonzero_count_determined':determined,'conditional_integers_resolved':resolved,'threshold_sign_still_required':phase_at_cut is None,'new_root_coordinates_complete':False})
    if resolved:accepted=True;previous=R;casecounts.append(determined);break
   if not accepted:emit(ch+'_multiple'+str(multiple)+'_unresolved',{'no_count_promoted':True});casecounts.append(False)
 emit('coverage',{'nested_contours':len(casecounts),'unconditional_counts':sum(casecounts),'physical_finite_coordinates_complete':False,'adjacent_atlas_complete':False,'Stage_A1_complete':False});checkpoint();journal.close()
if __name__=='__main__':main()
