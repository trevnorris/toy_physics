"""Glue saved finite sharp catalogs to proved infinite families, without replay.

Integer family labels and geometric containment are new bookkeeping proofs.
No full-kernel zero is searched. Existing finite counts, root disks, residues,
and independent Wolfram certificates remain the numerical source records.
"""
import argparse,json,math
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
def txt(x):return mp.nstr(x,90)
def enc(x):return [txt(lo(x)),txt(hi(x))]
def cb(z):return {'real':enc(z.real),'imag':enc(z.imag)}
def interval(pair):
 a,b=map(F,pair)
 if a==b==0:return iv.mpf(0)
 pad=F(1,10**82)*(1+max(abs(a),abs(b)));return iv.mpf([iq(a-pad).a,iq(b+pad).b])
def box(row):return iv.mpc(interval(row['real']),interval(row['imag']))
def main():
 p=argparse.ArgumentParser();p.add_argument('--population-index',type=int,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--prior-raw',type=Path);args=p.parse_args();idx=args.population_index;name=populations()[idx][0]
 out={};prior={}
 if args.prior_raw:
  for line in args.prior_raw.read_text().splitlines():
   saved=json.loads(line);prior[saved['key']]=saved['value']
 journal=args.output.with_suffix('.raw.jsonl').open('x')
 def emit(k,v):
  out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
 def checkpoint():args.output.write_text(json.dumps(out,indent=2)+'\n')
 def load(n):return json.loads((D/(n+'.json')).read_text())
 physical=load('sharp_family_threshold_refinement');adj=load('sharp_adjacent_families');res=load('sharp_family_residue_bounds');real=load('sharp_real_sector_bounds');cat=load(f'sharp_annular_catalog_pop{idx:02d}');wl=load(f'sharp_annular_catalog_wolfram_pop{idx:02d}')
 lines=[]
 for s in ['stdout','stderr']:
  lines += [t for t in (Path(f'_scratch/s11c/path_a_stage1_a1_sharp_annular_catalog_wolfram_pop{idx:02d}')/s).read_text().splitlines() if '::' in t]
 checks=[v['one_full_kernel_pole_in_disk'] for k,v in wl.items() if k.endswith('_assessment')]
 emit('prior_certificate_raw',{'finite_coverage':cat['coverage'],'Wolfram_messages':wl['kernel_messages'],'literal_messages':lines,'Wolfram_one_pole_assessments':checks})
 ready=cat['coverage']['all_first_exterior_counts_reconciled'] and not lines and int(wl['kernel_messages']['count'])==0 and all(v=='True' for v in checks)
 emit('prior_certificate_assessment',{'ready_for_geometric_matching':ready});checkpoint()
 if not ready:raise ArithmeticError('Saved independent finite certificates need attention.')
 emit('scope',{'population':name,'finite_source':f'sharp_annular_catalog_pop{idx:02d}.json','inner_source':cat['scope']['old_catalog'],'construction':'Match saved full-kernel pole rectangles to analytic family disks by strict geometric containment. Every asymptotic leading fixed point is enclosed using the previously proved contraction, with coefficient intervals retained. This is not a replay of a root search.','reflection':'Signed-sheet +1 upper and signed-sheet -1 upper reflected give the two banks of the chosen adjacent sheet. Physical upper roots have conjugate physical partners.','origin':'Origin multiplicities and real-axis poles stay in the original canonical finite catalog.','qualification':'Global completeness is recorded only if all displayed finite/exterior/bridge set checks succeed. No gate verdict is assigned.'})
 allgood=[];families=[]
 for ch in ['FW','FR']:
  base='R1_'+name+'_'+ch;op=physical[base+'_operands'];E=interval(op['E']);ex=F(op['e'])
  for sheet in [0,1,-1]:
   label='physical' if sheet==0 else 'adjacent_plus1';prefix=ch+'_'+label;familykey=base+'_'+label
   if prefix not in cat['targets']:
    emit(ch+'_sheet'+str(sheet)+'_alias',{'source':'Saved physical/adjacent alias in the finite census.'});continue
   R=cat['targets'][prefix]['radius'];exterior=real[familykey+'_exterior_partition'];fam=physical[base+'_uniform_bounds'] if sheet==0 else adj[base+'_family'];rproof=res[familykey+'_residue_family'];degree=op['d'] if sheet==0 else adj[base+'_operands']['d'];q=iq(F(degree)-ex);qabs=abs(q)
   if sheet==0:
    DD=iv.mpc(interval(op['D1'] if degree else op['D0']));logDE=iv.mpc(iv.log(abs(DD/E)),iv.pi if hi(-DD.real/E)<0 else 0)
   else:
    row=adj[base+'_operands']['D_coefficients'][degree];DD=iv.mpc(interval(row['real']),sheet*interval(row['imag']));logDE=iv.log(-DD/E)
   nmin=fam['n_min_sufficient'];nres=rproof['n_min'];scaled=fam['R_scaled'];Y=fam['Y_min'];imagC=2*iv.pi*qabs+4*iv.pi+1;uniformrad=iq(scaled)/iq(Y)
   ntail=int(mp.ceil(hi((iq(R)+imagC+uniformrad)/(8*iv.pi))))+2;tailmargin=8*iv.pi*ntail-imagC-uniformrad-iq(R)
   tag=ch+'_sheet'+str(sheet);rows=[(j,r) for j,r in enumerate(cat['catalog']) if r['channel']==ch and r['signed_sheet']==sheet];mapped={};unmatched=[];familyrows=[]
   emit(tag+'_operands',{'D':cb(DD),'E':enc(E),'q':str(F(degree)-ex),'log_minus_D_over_E':cb(logDE),'family_minimum_index':nmin,'residue_minimum_index':nres,'R_scaled':scaled,'family_Y_min':Y,'finite_circle_radius':R,'exterior_radius':exterior['radius'],'tail_index':ntail,'tail_imaginary_margin':enc(tailmargin),'tail_uniform_root_radius':enc(uniformrad),'source_family':familykey})
   for j,row in rows:
    if 'inside_target_circle' not in row:
     zb=box(row['root_rectangle']);row['inside_target_circle']=True if hi(abs(zb))<R else False if lo(abs(zb))>R else None
     emit(tag+'_reused_membership'+str(j),{'catalog_index':j,'root_modulus':enc(abs(zb)),'circle_radius':R,'inside_target_circle':row['inside_target_circle'],'source':'New membership of the preserved pilot rectangle; no root replay.'})
   # Saved annular centers only identify candidate integer labels. Containment
   # uses intervals below and supplies the actual identification.
   candidates={}
   for j,row in rows:
    z=box(row['root_rectangle']);expr=(z-4*q*iv.log(z)-4*logDE)/(8*iv.pi);n=int(mp.nint((lo(expr.imag)+hi(expr.imag))/2));candidates.setdefault(n,[]).append((j,row,z))
   for n in range(nmin,max(ntail,nres)+1):
    savedkey=tag+'_n'+str(n)
    if savedkey+'_raw' in prior and savedkey+'_assessment' in prior:
     raw=prior[savedkey+'_raw'];check=prior[savedkey+'_assessment'];emit(savedkey+'_raw',dict(raw,reused_from=str(args.prior_raw)));emit(savedkey+'_assessment',check)
     for match in raw['matches']:
      if F(match['containment_margin'][0])>0:mapped[match['catalog_index']]=n
     familyrows.append((n,check['unique_finite_match_or_proved_outside'],raw['finite_circle_membership']));continue
    yn=8*iv.pi*n;initial=iv.j*yn+4*q*iv.log(iv.j*yn)+4*logDE;z0=initial+iv.mpc(iv.mpf([-1,1]),iv.mpf([-1,1]));initialbox=cb(z0)
    for step in range(20):
     image=iv.j*yn+4*q*iv.log(z0)+4*logDE;rl=max(lo(z0.real),lo(image.real));rh=min(hi(z0.real),hi(image.real));il=max(lo(z0.imag),lo(image.imag));ih=min(hi(z0.imag),hi(image.imag))
     if rl>rh or il>ih:
      emit(tag+'_n'+str(n)+'_empty_intersection',{'old':cb(z0),'image':cb(image)});checkpoint();raise ArithmeticError('Empty family fixed-point intersection.')
     z0=iv.mpc(iv.mpf([rl,rh]),iv.mpf([il,ih]))
    radius_lower=iq(scaled)/iv.mpf(hi(z0.imag));radius_upper=iq(scaled)/iv.mpf(lo(z0.imag));rhi=hi(radius_upper);familybox=z0+iv.mpc(iv.mpf([-rhi,rhi]),iv.mpf([-rhi,rhi]));matches=[]
    for j,row,z in candidates.get(n,[]):
     distance=abs(z-z0);margin=radius_lower-distance;matches.append({'catalog_index':j,'distance_upper':txt(hi(distance)),'containment_margin':enc(margin),'inside_finite_circle':row['inside_target_circle']})
     if lo(margin)>0:mapped[j]=n
    strict=[m for m in matches if F(m['containment_margin'][0])>0]
    if len(strict)==1:membership=strict[0]['inside_finite_circle']
    elif lo(abs(familybox))>R:membership=False
    elif hi(abs(familybox))<R:membership=True
    else:membership=None
    raw={'n':n,'initial_leading_rectangle':initialbox,'leading_rectangle':cb(z0),'family_root_rectangle':cb(familybox),'radius_lower':enc(radius_lower),'radius_upper':enc(radius_upper),'matches':matches,'finite_circle_membership':membership,'residue_covered_by_uniform_family':n>=nres}
    emit(tag+'_n'+str(n)+'_raw',raw);good=(membership is False or len(strict)==1) and membership is not None and (n>=nres or len(strict)==1)
    emit(tag+'_n'+str(n)+'_assessment',{'unique_finite_match_or_proved_outside':good});familyrows.append((n,good,membership))
    if n%50==0:checkpoint()
   for j,row in rows:
    if row['inside_target_circle'] and j not in mapped:unmatched.append(j)
   # These unmatched finite poles remain explicit exceptions, not discarded.
   bridge_missing=[n for n in range(nmin,nres) if n not in mapped.values()]
   raw={'mapped_catalog_indices':{str(j):n for j,n in mapped.items()},'explicit_finite_exception_indices':unmatched,'missing_residue_bridge_indices':bridge_missing,'family_rows':len(familyrows),'family_indices_inside_circle':[n for n,g,m in familyrows if m is True],'tail_after_index':ntail,'all_higher_family_disks_outside_circle':lo(tailmargin)>0,'finite_circle_beyond_exterior':R>exterior['radius']}
   emit(tag+'_set_reconciliation_raw',raw);good=all(g for n,g,m in familyrows) and not bridge_missing and lo(tailmargin)>0 and R>exterior['radius'];allgood.append(good);families.append({'channel':ch,'signed_sheet':sheet,'family_minimum_index':nmin,'uniform_residue_minimum_index':nres,'finite_exception_indices':unmatched,'matched_family_indices':mapped,'finite_circle_radius':R})
   emit(tag+'_assessment',{'finite_and_infinite_cover_joined':good});checkpoint()
 emit('global_catalog_components',families)
 emit('coverage',{'population':name,'signed_families':len(allgood),'all_finite_and_infinite_cover_joins_resolved':bool(allgood) and all(allgood),'finite_inner_origin_and_real_poles_source':cat['scope']['old_catalog'],'finite_argument_counts_source':f'sharp_outer_census_pop{idx:02d}.json','analytic_residue_and_omega_source':'sharp_family_residue_bounds.json','full_kernel_root_searches_replayed':0,'independent_matching_check_complete':False,'Stage_A1_complete':False});checkpoint();journal.close()
if __name__=='__main__':main()
