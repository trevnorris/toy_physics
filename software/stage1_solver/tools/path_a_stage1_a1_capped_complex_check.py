"""User-capped epsilon=0.1 physical-sheet searches and local continuum checks.

This is a declared finite seed search, not an exhaustive global pole census.
Found nonreal candidates receive nested local argument-principle attempts
with the complete continuum KK uncertainty. Failed enclosures stay unresolved.
"""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
from path_a_stage1_a1_r3_smooth_enclosed_logtail import EnclosedTower,upper,symmetric
from path_a_stage1_a1_r3_complex_mass_enclosure_power import full_H_uncertainty
mp.mp.dps=100;mp.iv.dps=95;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
def txt(x):return mp.nstr(x,80)
def point(z):return iv.mpc(iq(F(txt(mp.re(z)))),iq(F(txt(mp.im(z)))))
def cb(z):return {'real':[txt(lo(z.real)),txt(hi(z.real))],'imag':[txt(lo(z.imag)),txt(hi(z.imag))]}
def cp(z):return {'real':txt(mp.re(z)),'imag':txt(mp.im(z))}
def main():
 p=argparse.ArgumentParser();p.add_argument('--population',required=True);p.add_argument('--channel',type=int,choices=[0,1],required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();data=json.loads((D/'r3_interval_serialized8192_eps0p1.json').read_text());audit=json.loads((D/'r3_closed_input_audit8192_eps0p1.json').read_text());out={};journal=a.output.with_suffix('.raw.jsonl').open('x')
 def emit(k,v):
  out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
 def checkpoint():a.output.write_text(json.dumps(out,indent=2)+'\n')
 emit('scope',{'authorization':'User Stage A1 scope cap: finite physical-sheet checks at epsilon0.1, not an unbounded R3 census.','epsilon':'0.1','population':a.population,'channel':['FW','FR'][a.channel],'sheet':'physical','search_rectangle':{'Re':[-80,200],'Im':[0.05,64]},'seed_real':[-48,-8,8,32,80,160],'seed_imaginary':['0.25','2','8','32'],'method':'Fixed complex secant seeds on the independently defined finite comparison function. Every omitted KK mode remains in its analytic comparison tail and in the separate full-continuum uncertainty. Local circles count zeros only inside those circles.','search_completeness':'No exhaustive absence claim for the search rectangle, excluded real strip, exterior or adjacent sheets.','input_audit':audit['coverage']})
 if not audit['coverage']['all_evaluated_transfer_subtractions_strictly_signed'] or not audit['coverage']['finite_cell_phase_verified']:raise ArithmeticError('Unresolved spectrum input audit.')
 model=EnclosedTower(data,8192,dict(populations())[a.population],a.channel);found=[];allattempts=[];samples=[]
 def add_sample(z):
  h=model.H(z,False);hp=mp.diff(lambda zz:model.H(zz,False),z);samples.append(dict(cp(z),H=cp(h),Hprime=cp(hp)));return h,hp
 for z in [mp.mpc(-3,2),mp.mpc(25,7),mp.mpc(100,30)]:add_sample(z)
 for re in [-48,-8,8,32,80,160]:
  for im in ['.25','2','8','32']:
   seed=mp.mpc(re,im);key='seed_'+str(len(allattempts));emit(key+'_raw',{'z':cp(seed),'H':cp(model.H(seed,False))});record={'seed':cp(seed)}
   try:
    z=mp.findroot(lambda zz:model.H(zz,False),(seed,seed+mp.mpc('.01','.013')),tol=mp.mpf('1e-65'),maxsteps=80);h=model.H(z,False);hp=mp.diff(lambda zz:model.H(zz,False),z);step=h/hp if hp else mp.mpc(mp.inf);record.update(candidate=cp(z),H=cp(h),Hprime=cp(hp),Newton_displacement=cp(step));inside=-80<z.real<200 and mp.mpf('.05')<z.imag<64;distinct=not any(abs(z-old)<mp.mpf('1e-15')*(1+abs(z)) for old in found);small=abs(step)<mp.mpf('1e-40')*(1+abs(z));record.update(inside_declared_rectangle=inside,distinct_from_saved_candidates=distinct,reference_root_resolved=small)
    emit(key+'_candidate_raw',record)
    if inside and distinct and small:found.append(z);add_sample(z)
   except (ValueError,ZeroDivisionError,OverflowError) as err:record['unresolved']=str(err);emit(key+'_unresolved',record)
   allattempts.append(record);checkpoint()
 emit('reference_search_summary',{'seeds':len(allattempts),'distinct_nonreal_reference_candidates':len(found),'candidate_centers':[cp(z) for z in found],'no_global_absence_claim':True});checkpoint()
 certified=[]
 for index,z in enumerate(found):
  center=point(z);D0=iq(F(txt(z.imag/3)));wide=center+symmetric(D0);key='candidate'+str(index);variation,Cp,Cpp=model.integral_bounds(wide,subdivisions=16);second=upper(model.scale*(2*Cp+abs(wide)*Cpp));uncertainty,parts=full_H_uncertainty(model,wide,parts=32,details=False);h=iq(F(1,10**24));hv=model.H(center);derivative=(model.H(center+h)-model.H(center-h))/(2*h);derivative+=symmetric(upper(second*h/2));small=iq(F(1,10**16));smargin=abs(derivative)*small-abs(hv)-second*small*small/2
  emit(key+'_local_operands',{'center':cp(z),'analytic_radius':txt(lo(D0)),'full_H_uncertainty':txt(hi(uncertainty)),'finite_H_error':txt(hi(parts['finite_H_error'])),'tail_A_error':txt(hi(parts['tail_A_error'])),'tail_curvature_H_error':txt(hi(parts['tail_curvature_H_error'])),'comparison_Hsecond_bound':txt(hi(second)),'comparison_H':cb(hv),'comparison_derivative':cb(derivative),'small_reference_disk_radius':txt(hi(small)),'small_reference_Rouche_margin':[txt(lo(smargin)),txt(hi(smargin))]});checkpoint()
  pole=None
  for fraction in [F(1,5),F(2,5),F(4,5)]:
   radius=D0*iq(fraction);cache={};phase=iv.mpf(0);minimum=None;pieces=[];bad=[];tag=key+'_fraction'+str(fraction).replace('/','_')
   def circle(t):return center+radius*iv.mpc(iv.cos(2*iv.pi*iq(t)),iv.sin(2*iv.pi*iq(t)))
   def value(t):
    if t not in cache:cache[t]=model.H(circle(t))
    return cache[t]
   stack=[(F(j,16),F(j+1,16),0) for j in reversed(range(16))]
   while stack:
    left,right,depth=stack.pop();mid=(left+right)/2;cc=circle(mid);value0=value(mid)
    if hi(abs(value0))<=lo(uncertainty):bad.append({'reason':'Continuum uncertainty reaches the comparison value.','parameter':str(mid),'H':cb(value0)});break
    slope=(model.H(cc+h)-model.H(cc-h))/(2*h);angle=iv.mpf([(2*iv.pi*iq(left)).a,(2*iv.pi*iq(right)).b]);delta=center+radius*iv.mpc(iv.cos(angle),iv.sin(angle))-cc;image=value0+slope*delta+symmetric(upper(second*(abs(delta)**2+h*abs(delta))/2));lower=lo(abs(image))
    if lower>hi(uncertainty):
     lv,rv=value(left),value(right);prod=rv*iv.mpc(lv.real,-lv.imag);change=iv.atan2(prod.imag,prod.real)
     if hi(change)-lo(change)<mp.mpf('1e-30'):
      phase+=change;minimum=lower if minimum is None else min(minimum,lower);pieces.append({'left':str(left),'right':str(right),'modulus_lower':txt(lower),'phase_increment':[txt(lo(change)),txt(hi(change))]});continue
    if depth>=50:bad.append({'reason':'Local image enclosure remains inconclusive.','parameter':[str(left),str(right)]});break
    middle=(left+right)/2;stack.extend([(middle,right,depth+1),(left,middle,depth+1)])
   winding=phase/(2*iv.pi);emit(tag+'_raw',{'radius':txt(hi(radius)),'winding_interval':[txt(lo(winding)),txt(hi(winding))],'comparison_modulus_lower':None if minimum is None else txt(minimum),'segments':pieces,'unresolved':bad});low,high=mp.ceil(lo(winding)),mp.floor(hi(winding));count=int(low) if not bad and low==high else None;emit(tag+'_assessment',{'full_continuum_H_zero_count':count,'full_KK_uncertainty_retained':True});checkpoint()
   if count==1 and lo(smargin)>0:
    box=center+symmetric(radius);base_residue=1/((center+symmetric(small))*(derivative+symmetric(upper(second*small))));minH=iv.mpf(minimum);minz=iv.mpf(lo(abs(box)));err=upper(radius*uncertainty/(minz*minH*(minH-uncertainty)));residue=base_residue+symmetric(err);omegas=[]
    for k in ['.01','.1','.5','1','2','5']:
     w=(box+iq(F(k)**2))**iq(F(1,2));omegas.append({'k_over_kappa':k,'plus':cb(w),'minus':cb(-w),'plus_Im_sign':1 if lo(w.imag)>0 else None})
    row={'center_estimate':cp(z),'root_rectangle':cb(box),'circle_radius':txt(hi(radius)),'residue_times_hkappa2_rectangle':cb(residue),'residue_error_bound':txt(hi(err)),'omega_over_ckappa':omegas,'sheet':'physical','conjugate_partner':'Conjugate rectangle and residue follow from real coefficients.'};emit(tag+'_certified_pole',row)
    if pole is None or hi(err)<pole[0]:pole=(hi(err),row)
  if pole:certified.append(pole[1]);emit(key+'_best_pole',pole[1])
 verification={'A':txt((lo(model.A)+hi(model.A))/2),'mass_squared':str(model.mass),'finite_positive_midpoints':[txt((lo(x)+hi(x))/2) for x in model.mid],'zero_polynomial':list(map(str,model.pzero)),'positive_polynomial':list(map(str,model.pplus)),'tail_coefficients':[txt((lo(x*w)+hi(x*w))/2) for x,w in zip(model.tail_mid,model.weight_moments)],'scale':model.scale,'sample_points':samples};emit('independent_verification_inputs',verification)
 emit('coverage',{'seed_search_complete':True,'reference_candidates':len(found),'locally_certified_nonreal_poles_upper':len(certified),'certified_poles':certified,'independent_Wolfram_check_pending':True,'finite_rectangle_exhaustive':False,'axis_strip_excluded':'|Im z|<=0.05; Euclidean information is summarized from preserved axis results.','exterior_and_adjacent_sheets_checked':False,'scope_capped_by_user':True});checkpoint();journal.close()
if __name__=='__main__':main()
