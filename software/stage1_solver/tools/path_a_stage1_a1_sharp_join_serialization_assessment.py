"""Account explicitly for decimal serialization of completed tail intervals.

No physics run is repeated or output changed. One decimal unit in the last
printed place encloses the nstr rounding of each saved interval endpoint.
The independent mathematical tail margin is kept separate from this display
comparison; a negative display residual is not a negative physical margin.
"""
import json,re
from pathlib import Path
from decimal import Decimal
import mpmath as mp
import sympy as sy
mp.mp.dps=180;mp.iv.dps=160
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');old=json.loads((D/'exterior_join_assessment.json').read_text());wl=json.loads((D/'sharp_global_match_numeric_wolfram_pop01.json').read_text());py=json.loads((D/'sharp_global_match_membership_pop01.json').read_text());out={};journal=(D/'sharp_join_serialization_assessment.raw.jsonl').open('x')
def num(x):return mp.mpf(str(sy.N(sy.sympify(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e'),rational=True),180)))
def txt(x):return mp.nstr(x,150)
def quantum(t):return mp.mpf(10)**Decimal(str(t)).as_tuple().exponent
def emit(k,v):
 out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
emit('prior_assessment_raw',old['sharp_join_assessment']);margins=[];excess=[];exactdist=[]
for key,row in wl.items():
 if not key.endswith('_tail_raw'):continue
 tag=key[:-len('_tail_raw')];op=py[tag+'_operands'];v=num(row['independent_margin']);a,b=map(mp.mpf,row['saved_interval']);qa,qb=map(quantum,row['saved_interval']);margins.append(v);excess.extend([max(a-qa-v,mp.mpf(0)),max(v-b-qb,mp.mpf(0))])
 q=mp.iv.mpf(op['q']) if '/' not in op['q'] else mp.iv.mpf(op['q'].split('/')[0])/mp.iv.mpf(op['q'].split('/')[1]);ivv=8*mp.iv.pi*op['tail_index']-(2*mp.iv.pi*abs(q)+4*mp.iv.pi+1)-mp.iv.mpf(op['R_scaled'])/op['family_Y_min']-op['finite_circle_radius'];lo=mp.mpf(ivv._mpi_[0]);hi=mp.mpf(ivv._mpi_[1]);printed=txt(v);qv=mp.mpf('1e-138')*(1+abs(v));distance=max(lo-v-qv,v-hi-qv,mp.mpf(0));exactdist.append(distance)
 emit(tag+'_raw',{'independent_tail_margin':row['independent_margin'],'original_saved_interval':row['saved_interval'],'decimal_quanta':[txt(qa),txt(qb)],'outward_serialized_interval':[txt(a-qa),txt(b+qb)],'original_lower_comparison':row['lower_margin'],'original_upper_comparison':row['upper_margin'],'fresh_interval_formula':[txt(lo),txt(hi)],'independent_printed_value_padding':txt(qv),'distance_outside_fresh_formula_after_print_padding':txt(distance)})
prior=old['sharp_join_assessment'];good=prior['zero_messages'] and mp.mpf(prior['maximum_distance_outside_saved_box'])==0 and mp.mpf(prior['minimum_containment_margin'])>0 and min(margins)>0 and max(excess)==0 and max(exactdist)==0
emit('assessment',{'minimum_independent_physical_tail_margin':txt(min(margins)),'maximum_distance_outside_outward_serialized_interval':txt(max(excess)),'maximum_distance_outside_independent_formula':txt(max(exactdist)),'minimum_finite_family_containment_margin':prior['minimum_containment_margin'],'leading_points':prior['independent_leading_points'],'independent_geometric_checks_resolved':good,'qualification':'Endpoint serialization is now outward by one decimal quantum. Original raw intervals and the earlier derived assessment are preserved; no physical pole or coefficient changed.','Stage_A1_complete':False});(D/'sharp_join_serialization_assessment.json').write_text(json.dumps(out,indent=2)+'\n');journal.close()
