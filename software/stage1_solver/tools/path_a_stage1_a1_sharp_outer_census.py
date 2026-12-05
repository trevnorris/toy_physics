"""Extend the saved R=160 R1 counts using verified exterior majorants.

Each new contour uses homotopy to the asymptotic functions on five arcs.
All local Log increments and endpoint phase-error bounds are retained. The
saved inner count and bank paths are reused. This does not isolate new roots.
"""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_sharp_series_jet import SharpSeries
from path_a_stage1_a1_sharp_keyhole import SharpBank
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi,arg,zero_excluded

def main():
 p=argparse.ArgumentParser();p.add_argument('--population-index',type=int,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=120;mp.iv.dps=110;iv=mp.iv
 D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');real=json.loads((D/'sharp_real_sector_bounds.json').read_text());vertical=json.loads((D/'sharp_vertical_exhaustion.json').read_text());phys=json.loads((D/'sharp_all_domains.json').read_text());adj=json.loads((D/'sharp_adjacent_families.json').read_text());oldpath=D/f'sharp_keyhole_pop{a.population_index:02d}.json';old=json.loads(oldpath.read_text());name,species=populations()[a.population_index];model=SharpSeries(species);out={}
 def txt(x):return mp.nstr(x,95)
 def enc(x):return [txt(lo(x)),txt(hi(x))]
 def cb(z):return {'real':enc(z.real),'imag':enc(z.imag)}
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 def interval(pair):
  l,u=map(F,pair);pad=F(1,10**80)*(1+max(abs(l),abs(u)));return iv.mpf([iq(l-pad).a,iq(u+pad).b])
 def positive_upper(v):return iv.mpf(hi(v))
 def asin_positive(v):return iv.atan2(v,iv.sqrt(1-v*v))
 emit('scope',{'population':name,'inner_census':str(oldpath),'method':'Five-arc homotopy. Left/right polynomial or exponential phases are analytic. On each vertical arc exact local Log increments of L=D z^d+E exp(z/4)z^e are enclosed, with uniform |K-L|<|L| on every segment. Endpoint phase corrections are bounded by asin(relative error).','reuse':'Old R=160 counts, full old outer phase, all old bank paths and origin exclusions retained. Only the two bank endpoints at R=160 are evaluated for the new annular path.','bank_extension':'Above160 every nonentire R1 channel has strictly signed threshold primitive. Thus its bank stays in one open half plane, and its argument change is the principal endpoint difference. Entire channels use a full circle.','scope_limit':'New finite counts plus the separately proved family exhaustion outside the recorded radius; newly counted finite coordinates still need isolation.'})
 angle=iv.atan2(iq(10),iq(1));sin_angle=iv.sin(angle);totals=[]
 for ch,label in enumerate(['FW','FR']):
  for sh,sheet in [(0,'physical'),(1,'adjacent_plus1')]:
   prefix=label+'_'+sheet;base='R1_'+name+'_'+label;key=base+'_'+sheet
   if prefix+'_alias' in old:emit(prefix+'_alias',old[prefix+'_alias']);continue
   if key+'_exterior_partition' not in real:emit(prefix+'_unresolved',{'reason':'No preceding exterior partition for this case.'});continue
   op=phys[base+'_operands'];degree=op['d'];exponent=F(op['e']);E=interval(op['E'])
   if sh:
    ao=adj[base+'_operands'];degree=ao['d'];zrow=ao['D_coefficients'][degree];DD=iv.mpc(interval(zrow['real']),interval(zrow['imag']))
   else:DD=iv.mpc(interval(op['D1'] if degree else op['D0']))
   vy=vertical[key+'_sector_coverage']['Y_min'];major=vertical[key+'_Y'+str(vy)+'_majorant_raw'];Abar=positive_upper(interval(major['Abar']));Bbar=positive_upper(interval(major['Bbar']));realrow=real[key+'_sector_exclusions'];Rold=realrow['radius'];rl=positive_upper(interval(realrow['left_relative_remainder']));rr=positive_upper(interval(realrow['right_relative_remainder']));Rbase=real[key+'_exterior_partition']['radius'];bank=SharpBank(model,ch,sh);entire=bank.b.first_cut(ch,bank.crossed) is None
   endpoints={}
   if not entire:
    for b in [1,-1]:endpoints[b]=bank.endpoint(F(160),b)
    emit(prefix+'_bridge_endpoints',{'upper':cb(endpoints[1]),'lower':cb(endpoints[-1]),'threshold_primitive':list(map(str,model.poly[ch])),'sign_reason':'The exact scalar primitive is beta*(beta²+12xi-3)²/288; Dirac beta³*(1-beta²)/72; Maxwell massless FR is identically zero. Spin2 primitives are strictly positive. For the fixed populations a nonentire sum is strictly positive at every finite s>=160. Its bank multiplier is bank+2*sheet.'})
   previous=160
   for multiple in [2,4]:
    completed=False
    for offset in [0,3,7,11,17,23,31,Rbase,2*Rbase,4*Rbase,8*Rbase,16*Rbase]:
     R=max(multiple*Rbase,previous+1)+offset;tag=prefix+'_R'+str(R);radius=iq(R);left_error=rl*Rold/radius;right_error=rr*Rold/radius
     emit(tag+'_input_majorants',{'radius':R,'vertical_Y':vy,'Abar':enc(Abar),'Bbar':enc(Bbar),'D':cb(DD),'E':enc(E),'d':degree,'e':str(exponent),'left_relative_error':enc(left_error),'right_relative_error':enc(right_error),'uniform_scaling_reason':'Every displayed real-sector normalized remainder decreases at least as 1/R beyond its certified radius: algebraic powers are negative, and the polynomial-exponential factors have t-r>8 while their maximum polynomial degree is4.'})
     if hi(left_error)>=1 or hi(right_error)>=1 or lo(radius*sin_angle)<vy:continue
     def zv(theta):return radius*iv.mpc(iv.cos(theta),iv.sin(theta))
     def leading(z):return DD*z**degree+E*iv.exp(z/4)*z**iq(exponent)
     def remainder(z):
      y=iv.mpf(lo(abs(z.imag)));return positive_upper(Abar*abs(DD*z**degree)/y+Bbar*abs(E*iv.exp(z/4)*z**iq(exponent))/y)
     # This numerical pilot selects a contour, never supplies its certificate.
     dm=(lo(DD.real)+hi(DD.real))/2+1j*(lo(DD.imag)+hi(DD.imag))/2;em=(lo(E)+hi(E))/2;critical=4*((degree-mp.mpf(exponent.numerator)/exponent.denominator)*mp.log(R)+mp.log(abs(dm/em)))
     if abs(critical)>=R:emit(tag+'_preselection',{'unresolved':'Leading balance is outside the selected circle.'});continue
     th=mp.acos(critical/R);pilot=[]
     for th0 in [th,2*mp.pi-th]:
      z=zv(iq(F(mp.nstr(th0,100))));L=leading(z);er=remainder(z);pilot.append(lo(abs(L))-hi(er))
     emit(tag+'_preselection',{'critical_angle_comparison_margins':list(map(txt,pilot)),'role':'Numerical contour selection only; all accepted arcs are independently enclosed below.'})
     if any(v<=0 for v in pilot):continue
     phase=iv.mpf(0);phase_error=iv.mpf(0);arcrows=[];failed=False
     # Right upper arc, left arc, right lower arc: their reference phases.
     analytic=2*(radius*sin_angle/4+iq(exponent)*angle)+2*degree*angle
     phase+=analytic;phase_error+=4*asin_positive(right_error)+2*asin_positive(left_error)
     emit(tag+'_analytic_arcs',{'total_reference_phase':enc(analytic),'total_endpoint_phase_error':enc(phase_error)})
     for arc,(start,end) in enumerate([(angle,iv.pi-angle),(iv.pi+angle,2*iv.pi-angle)]):
      arcphase=iv.mpf(0);cache={};pieces=[]
      def endpoint(t):
       if t not in cache:cache[t]=leading(zv(start+iq(t)*(end-start)))
       return cache[t]
      for t in [F(0),F(1)]:
       z=zv(start+iq(t)*(end-start));L=leading(z);ratio=remainder(z)/abs(L)
       if hi(ratio)>=1:failed=True;break
       phase_error+=asin_positive(positive_upper(ratio))
      if failed:break
      stack=[(F(0),F(1),0)]
      while stack:
       l,r,depth=stack.pop();tl=start+iq(l)*(end-start);tr=start+iq(r)*(end-start);theta=iv.mpf([tl.a,tr.b]);z=zv(theta);L=leading(z);error=remainder(z);good=zero_excluded(L) and lo(abs(L))>hi(error)
       if good:
        x0,x1=endpoint(l),endpoint(r);change=arg(x1*iv.mpc(x0.real,-x0.imag))
        if hi(change)-lo(change)<mp.mpf('1e-40'):
         arcphase+=change;row={'left_parameter':str(l),'right_parameter':str(r),'leading_modulus_lower':txt(lo(abs(L))),'kernel_remainder_upper':txt(hi(error)),'phase_increment':enc(change)};pieces.append(row);emit(tag+'_arc'+str(arc)+'_segment'+str(len(pieces)),row);continue
       if depth>=100:
        emit(tag+'_arc'+str(arc)+'_unresolved',{'parameter':[str(l),str(r)],'depth':depth});failed=True;break
       mid=(l+r)/2;stack.extend([(mid,r,depth+1),(l,mid,depth+1)])
      if failed:break
      phase+=arcphase;arcrows.append({'arc':arc,'phase':enc(arcphase),'segments':len(pieces)})
     if failed:continue
     new_outer=phase-2*iv.pi+iv.mpf([-hi(phase_error),hi(phase_error)]);old_outer=interval(old[prefix+'_R160_outer_raw']['phase_enclosure']);bridge=iv.mpf(0)
     if not entire:
      wedge=asin_positive(right_error);positiveE=lo(E)>0
      for b in [1,-1]:
       sign=1 if b+2*sh>0 else -1
       if positiveE:newarg=iv.mpf([0,hi(wedge)]) if sign>0 else iv.mpf([-hi(wedge),0])
       else:newarg=iv.pi-iv.mpf([0,hi(wedge)]) if sign>0 else -iv.pi+iv.mpf([0,hi(wedge)])
       oldarg=arg(endpoints[b]);increment=newarg-oldarg;bridge+=b*increment;emit(tag+'_bank'+str(b)+'_extension',{'principal_argument_at_160':enc(oldarg),'principal_argument_at_new_radius':enc(newarg),'phase_increment':enc(increment),'strict_half_plane_sign':sign})
     difference=(new_outer-old_outer+bridge)/(2*iv.pi);oldcount=old[prefix+'_R160_assessment']['finite_nonzero_H_zero_count'];raw={'new_outer_H_phase':enc(new_outer),'old_outer_H_phase':enc(old_outer),'bank_extension_phase':enc(bridge),'additional_zero_count_interval':enc(difference),'old_finite_count':oldcount,'vertical_arcs':arcrows,'endpoint_phase_error':enc(phase_error)};emit(tag+'_raw_winding',raw)
     low=mp.ceil(lo(difference));high=mp.floor(hi(difference));unique=low==high;emit(tag+'_assessment',{'unique_annular_integer':int(low) if unique else None,'finite_nonzero_H_zero_count':oldcount+int(low) if unique else None,'new_root_coordinates_complete':False,'exterior_family_exhaustion_source':'sharp_real_sector_bounds.json'})
     if unique:completed=True;totals.append(True);previous=R;break
    if not completed:totals.append(False);emit(prefix+'_multiple'+str(multiple)+'_unresolved',{'attempted_contours_only':True})
 emit('coverage',{'new_nested_counts':len(totals),'resolved_counts':sum(totals),'new_finite_coordinates_complete':False,'global_pole_catalog_complete':False})
if __name__=='__main__':main()
