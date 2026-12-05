"""Assess new saved operands and reconcile nested local records; no run replay."""
import json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
from sympy.parsing.mathematica import parse_mathematica
mp.mp.dps=110
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
out={};journal=(D/'milestone_assessment_1630.raw.jsonl').open('x')
def load(n):return json.loads((D/(n+'.json')).read_text())
def txt(x):return mp.nstr(x,95)
def expr(x):return parse_mathematica(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','*10^'))
def num(x):
    v=expr(x);return mp.mpc(str(sy.N(sy.re(v),110)),str(sy.N(sy.im(v),110)))
def emit(k,v):
    out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def checkpoint():(D/'milestone_assessment_1630.json').write_text(json.dumps(out,indent=2)+'\n')
names=['r3_scalar_stieltjes_wolfram','r3_complex_resolvent_derivative_wolfram','sharp_family_residue_wolfram','sharp_roots_wolfram_remaining_pop00','sharp_spectral_obstruction_realimag_wolfram','r3_complex_spectral_transfer_wolfram']
clean=[]
for name in names:
    obj=load(name);folder=Path('_scratch/s11c/path_a_stage1_a1_'+name);lines=[]
    for stream in ['stdout','stderr']:
        for n,line in enumerate((folder/stream).read_text().splitlines(),1):
            if '::' in line:lines.append({'stream':stream,'line':n,'text':line})
    emit(name+'_message_raw',{'saved':obj['kernel_messages'],'literal_lines':lines})
    ok=not lines and int(obj['kernel_messages']['count'])==0;clean.append(ok)
    emit(name+'_message_assessment',{'zero_messages':ok})
scalar=load('r3_scalar_stieltjes');wl=load('r3_scalar_stieltjes_wolfram')
emit('scalar_identity_raw',{'Python':scalar['identity_raw'],'Wolfram':wl['identity']})
scalar_ident=[sy.sympify(scalar['identity_raw'][k]) for k in ['Stieltjes_reduction_residual','micro_imaginary_residual','micro_derivative_residual']]
scalar_ident +=[expr(wl['identity'][k]) for k in ['kernel_reduction','imaginary_residual','derivative_residual']]
emit('scalar_identity_assessment',{'residuals_zero':all(v==0 for v in scalar_ident),'forbidden_sign_domains_empty':all(wl['identity'][k]=='False' for k in ['upper_half_plane_wrong_sign_domain','positive_axis_wrong_derivative_domain'])})
catalog=[]
for row in scalar['catalog']:
    key='eps'+row['epsilon']+'_'+row['population'];v=dict(row);w=wl[key]
    if row['nonzero_physical_poles']:
        loc=load('r3_real_circles8192_eps'+row['epsilon']);lk=row['local_coordinate_key']
        cert=loc.get(lk);source=lk
        if cert is None:cert=loc.get('reused_certificates',{}).get(lk);source='reused_certificates.'+lk
        v['preserved_local_certificate']=cert;v['resolved_coordinate_key']=source
    emit(key+'_raw',{'Python':v,'Wolfram':w})
    emit(key+'_assessment',{'count_difference':int(w['independent_nonzero_physical_pole_count'])-row['nonzero_physical_poles'],'coordinate_record_found':not row['nonzero_physical_poles'] or v.get('preserved_local_certificate') is not None})
    catalog.append(v)
emit('scalar_physical_catalog',catalog)
emit('scalar_coverage',{'preparations':len(catalog),'nonzero_physical_poles':sum(r['nonzero_physical_poles'] for r in catalog),'physical_nonreal_poles':sum(r['nonreal_physical_poles'] for r in catalog),'coordinate_records_found':sum(r.get('preserved_local_certificate') is not None for r in catalog),'missing_coordinate_records':[r['population'] for r in catalog if r['nonzero_physical_poles'] and r.get('preserved_local_certificate') is None],'scope':'R3-smooth scalar spin 2 physical sheet only. Existing local winding certificates retained; no root searches replayed.'})
checkpoint()
der=load('r3_complex_resolvent_derivative_sympy');dw=load('r3_complex_resolvent_derivative_wolfram')
emit('complex_derivative_raw',{'Python_residuals':[der[k]['residual'] for k in ['h0_identity','hJ0_identity','hJ2_identity']],'Wolfram':dw})
res=[sy.sympify(der[k]['residual']) for k in ['h0_identity','hJ0_identity','hJ2_identity']]+[expr(v) for v in dw['derivatives']['residuals']]
margins=[num(v).real for k in ['small_margins','middle_margins','large_margins'] for v in dw['majorants'][k]]
emit('complex_derivative_assessment',{'derivative_residuals_zero':all(v==0 for v in res),'minimum_majorant_margin':txt(min(margins)),'new_population_exterior_certificates':0})
fam=load('sharp_family_residue_wolfram');margins=[];dist=[];padding=[]
for k,row in fam.items():
    if k.endswith('_bounds'):
        emit(k+'_raw',row)
        margins.extend([num(row['simple_pole_margin']).real,num(row['unit_disk_sector_margin']).real])
        val=num(row['derivative_error']).real;l,u=map(mp.mpf,row['saved_error_interval']);pad=mp.mpf('1e-80')*(1+max(abs(l),abs(u)))
        distance=max(mp.mpf(0),l-pad-val,val-u-pad);padding.append(distance)
        emit(k+'_assessment',{'positive_simple_pole_margin':num(row['simple_pole_margin']).real>0,'distance_outside_serialization_padded_error':txt(distance),'serialization_padding':txt(pad)})
    elif 'distance_outside_saved_leading_box' in row:
        vals=[num(row[j]).real for j in ['distance_outside_saved_leading_box','distance_outside_saved_derivative_box','distance_outside_saved_residue_box']];dist+=vals;emit(k+'_raw',row)
emit('family_residue_assessment',{'families':int(fam['coverage']['families']),'minimum_independent_margin':txt(min(margins)),'maximum_sample_distance_outside_saved_boxes':txt(max(dist)),'maximum_derivative_error_distance_outside_serialization_padded_interval':txt(max(padding)),'independent_sample_records':len(dist)//3})
checkpoint()
root=load('sharp_roots_wolfram_remaining_pop00');cat=load('sharp_circle_catalog_pop00');old=load('sharp_complete_finite_assessment');rel=[]
for k,row in root.items():
    if not k.endswith('_comparison'):continue
    op=root[k[:-len('_comparison')]+'_operands'];v=abs(num(row['residue_difference']))/abs(num(op['residue_times_hLambda2']));rel.append(v);emit('pop00_'+k,{'saved_operands':row,'relative_residue_difference':txt(v)})
emit('sharp_finite_coverage',{'pop00_catalog_records':len(cat['catalog']),'pop00_circles_reconciled':cat['coverage']['finite_circular_counts_reconciled'],'pop00_independent_nonreal_records':len(rel),'pop00_maximum_relative_residue_difference':txt(max(rel)),'all_16_inner_circle_catalogs_reconciled':cat['coverage']['finite_circular_counts_reconciled'] and old['coverage']['all_finite_catalog_counts_reconciled'],'old_15_assessment_source':'sharp_complete_finite_assessment.json','new_annular_coordinates_complete':False,'global_pole_catalog_complete':False})
sp=load('sharp_spectral_obstruction_realimag_wolfram');emit('spectral_obstruction_raw',sp)
emit('spectral_obstruction_assessment',{'local_residue_identity_zero':expr(sp['local_identity']['residual'])==0,'real_support_nonreal_singularity_domain_empty':sp['local_identity']['real_spectral_atom_nonreal_singularity_domain']=='False','sharp_channels':int(sp['saved_witness_scope']['channels'])})
tr=load('r3_complex_spectral_transfer_wolfram');transfer=[];spacing=[]
for k,row in tr.items():
    if 'Python_upper_margin' in row:transfer.append(num(row['Python_upper_margin']).real)
    if 'independent_margins' in row:spacing.extend(num(v).real for v in row['independent_margins']+row['threshold_margins'])
emit('complex_transfer_comparison_raw',{'independent_upper_margins':list(map(txt,transfer)),'independent_spacing_margins':list(map(txt,spacing))})
emit('complex_transfer_assessment',{'comparison_records':len(transfer),'minimum_upper_margin':txt(min(transfer)),'minimum_spacing_margin':txt(min(spacing)),'population_exterior_pole_certificates':0})
emit('coverage',{'zero_messages_for_all_listed_verifiers':all(clean),'new_local_coordinate_reconciliation_only':True,'Stage_A1_complete':False,'global_R3_census_complete':False,'no_original_jobs_replayed':True})
checkpoint();journal.close()
