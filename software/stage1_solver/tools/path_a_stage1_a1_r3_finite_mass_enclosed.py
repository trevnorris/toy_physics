"""Finite physical-sheet argument counts using centered analytic enclosures.

This extends the continuum census to other preparations. It does not replay
its original running pilot and does not claim coverage of excluded strips or
of the unbounded exterior. All continuum KK uncertainty is retained.
"""
import argparse,json,re
import sympy as sy
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
from path_a_stage1_a1_r3_smooth_enclosed_logtail import EnclosedTower,upper,symmetric
from path_a_stage1_a1_r3_complex_mass_enclosure_power import full_H_uncertainty

def main():
 p=argparse.ArgumentParser();p.add_argument('--brackets',type=Path,required=True);p.add_argument('--audit',type=Path,required=True);p.add_argument('--population',required=True);p.add_argument('--channel',type=int,choices=[0,1],required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;data=json.loads(a.brackets.read_text());audit=json.loads(a.audit.read_text());out={};journal=a.output.with_suffix('.raw.jsonl').open('x')
 def txt(x):return mp.nstr(x,85)
 def enc(x):return [txt(lo(x)),txt(hi(x))]
 def emit(k,v):
  out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
  if not '_segment_' in k or len(out)%25==0:a.output.write_text(json.dumps(out,indent=2)+'\n')
 emit('scope',{'epsilon':data['continuum_operands']['epsilon'],'population':a.population,'channel':['FW','FR'][a.channel],'sheet':'physical','mesh':8192,'radii':[50,100,200],'domain':'-R<=Re z<=R, 1<=Im z<=R; conjugate rectangle also follows. No axis strip or exterior claim.','method':'Centered H(c)+Hprime(c)(z-c) with analytic second-derivative remainder; derivative bounded by the symmetric secant plus B*h/2. Exact local Log endpoint argument increments and full continuum Rouche inequalities.','input_audit':audit['coverage'],'continuum_error':'Exact beta-integrated micro mass derivative, triangular Schwinger-square interval bound, and the entire original KK tail. New distinct contours R50,100,200.','error_proof':'If |Hsecond|<=B on the convex expanded rectangle, the central secant error is <=B*h/2 and the Taylor remainder is <=B*|z-c|^2/2. Cauchy estimates are unnecessary.'})
 if not audit['coverage']['all_evaluated_transfer_subtractions_strictly_signed'] or not audit['coverage']['finite_cell_phase_verified']:raise ArithmeticError('Unresolved continuum input audit.')
 verification=json.loads(Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/r3_complex_mass_wolfram.json').read_text());literal=[]
 for stream in ['stdout','stderr']:literal += [line for line in (Path('_scratch/s11c/path_a_stage1_a1_r3_complex_mass_wolfram')/stream).read_text().splitlines() if '::' in line]
 margins=[mp.mpf(str(sy.N(sy.sympify(re.sub(r'`+[0-9.]*','',v['margin']).replace('*^','e')),100))) for k,v in verification.items() if k.endswith('_raw')]
 emit('micro_derivative_verification_raw',{'kernel_messages':verification['kernel_messages'],'literal_lines':literal,'margins':list(map(txt,margins)),'identity':verification['derivative_identity']})
 valid=not literal and str(verification['kernel_messages']['count'])=='0' and verification['derivative_identity']['residual']=='0' and bool(margins) and all(x>0 for x in margins)
 emit('micro_derivative_verification_assessment',{'strict_independent_bounds':valid})
 if not valid:raise ArithmeticError('Micro derivative verification needs attention.')
 model=EnclosedTower(data,8192,dict(populations())[a.population],a.channel);allcounts=[];h=iq(F(1,10**24));cache={}
 def point(z):return iv.mpc(iq(z[0]),iq(z[1]))
 def value(z):
  if z not in cache:cache[z]=model.H(point(z))
  return cache[z]
 for R in [50,100,200]:
  vertices=[(-F(R),F(1)),(F(R),F(1)),(F(R),F(R)),(-F(R),F(R)),(-F(R),F(1))];phase=iv.mpf(0);pieces=[];bad=[]
  for edge in range(4):
   stack=[(vertices[edge],vertices[edge+1],0)]
   while stack:
    left,right,depth=stack.pop();mid=((left[0]+right[0])/2,(left[1]+right[1])/2);cp=point(mid);z=iv.mpc(iv.mpf([iq(min(left[0],right[0])).a,iq(max(left[0],right[0])).b]),iv.mpf([iq(min(left[1],right[1])).a,iq(max(left[1],right[1])).b]));expanded=z+iv.mpc(iv.mpf([-hi(h),hi(h)]),0)
    variation,first,second=model.integral_bounds(expanded,subdivisions=8);B=upper(model.scale*(2*first+abs(expanded)*second));error,_=full_H_uncertainty(model,z,parts=32,details=False);hv=value(mid);slope=(model.H(cp+h)-model.H(cp-h))/(2*h);delta=z-cp;image=hv+slope*delta+symmetric(upper(B*(abs(delta)**2+h*abs(delta))/2));margin=lo(abs(image))-hi(error)
    if margin>0:
     lv,rv=value(left),value(right);product=rv*iv.mpc(lv.real,-lv.imag);change=iv.atan2(product.imag,product.real)
     if hi(change)-lo(change)<mp.mpf('1e-30'):
      phase+=change;piece={'edge':edge,'left':list(map(str,left)),'right':list(map(str,right)),'comparison_modulus_lower':txt(lo(abs(image))),'complete_H_error_upper':txt(hi(error)),'comparison_second_derivative_upper':txt(hi(B)),'phase_increment':enc(change)};pieces.append(piece);emit(f'R{R}_segment_{len(pieces)-1}',piece);continue
    # Inconclusive continuum uncertainty is saved, not converted into a count.
    if depth>=55:
     row={'edge':edge,'left':list(map(str,left)),'right':list(map(str,right)),'comparison_image':{'real':enc(image.real),'imag':enc(image.imag)},'full_H_error':enc(error)};bad.append(row);emit(f'R{R}_unresolved_{len(bad)}',row);break
    stack.extend([(mid,right,depth+1),(left,mid,depth+1)])
   if bad:break
  winding=phase/(2*iv.pi);emit(f'R{R}_raw',{'winding_interval':enc(winding),'segments':len(pieces),'unresolved':bad});low,high=mp.ceil(lo(winding)),mp.floor(hi(winding));count=int(low) if not bad and low==high else None;emit(f'R{R}_assessment',{'full_continuum_zero_count':count,'domain':{'Re':[-R,R],'Im':[1,R]},'full_KK_uncertainty_retained':True});allcounts.append(count)
 journal.flush()
 emit('coverage',{'finite_counts':allcounts,'all_three_counts_enclosed':all(x is not None for x in allcounts),'global_census':False,'axis_strip_excluded':'0<|Im z|<1'})
if __name__=='__main__':main()
