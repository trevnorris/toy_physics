"""Reconcile completed finite sharp catalogs and independent Wolfram operands."""
import json,re
from pathlib import Path
import sympy as s
import mpmath as mp

mp.mp.dps=110;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def text(x):return mp.nstr(x,90)
def number(x):
    expr=s.sympify(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e'),locals={'I':s.I})
    return mp.mpc(str(s.N(s.re(expr),110)),str(s.N(s.im(expr),110)))
def load(n):return json.loads((d/(n+'.json')).read_text())
def emit(k,v):out[k]=v;(d/'sharp_complete_finite_assessment.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
messages={};nonreal=[];extras=[];counts=[]
emit('scope',{'populations':'Indices 01 through 15; population 00 remains tied to its preserved running contour job.','finite_domain':'Saved circular keyholes R=40,80,160; catalogs also retain known rectangle roots outside a given circle.','global_exterior_complete':False,'completed_scientific_jobs_replayed':False})
for i in range(1,16):
    base='sharp_circle_strip_origin_pop01' if i==1 else 'sharp_circle_strip_pop%02d'%i if i in [3,5] else 'sharp_circle_catalog_pop%02d'%i;catalog=load(base);keyhole=load('sharp_keyhole_pop%02d'%i);coverage=catalog['coverage'];rows=[]
    for ch in ['FW','FR']:
        for sheet in ['physical','adjacent_plus1']:
            key=ch+'_'+sheet
            if key+'_alias' in keyhole:continue
            for R in [40,80,160]:
                k=key+'_R'+str(R);row={'channel':ch,'sheet':sheet,'R':R,'saved_count':keyhole[k+'_assessment']['finite_nonzero_H_zero_count'],'catalog_assessment':catalog[k+'_assessment']};rows.append(row)
    emit('pop%02d_census_operands'%i,{'population':catalog['scope']['population'],'source':base,'catalog_records':coverage['root_records'] if 'root_records' in coverage else len(catalog['catalog']),'circles':rows});counts.append(coverage['finite_circular_counts_reconciled'])
    run='sharp_roots_verify_pop02' if i==2 else 'sharp_roots_wolfram_remaining_pop%02d'%i;wl=load(run)
    for key,row in wl.items():
        if not key.endswith('_comparison'):continue
        operands=wl[key[:-len('_comparison')]+'_operands'];delta=abs(number(row['residue_difference']));relative=delta/abs(number(operands['residue_times_hLambda2']));shift=abs(number(row['Newton_displacement']));nonreal.append((delta,relative,shift));emit('pop%02d_'%i+key,{'residue_absolute_difference':text(delta),'residue_relative_difference':text(relative),'Newton_displacement_absolute':text(shift)})
    extra_run='sharp_extra_wolfram_pop%02d'%i;ex=load(extra_run)
    for key,row in ex.items():
        if not key.endswith('_comparison'):continue
        operands=ex[key[:-len('_comparison')]+'_operands'];res=number(row['residue']);rectangle=operands['saved_residue_rectangle'];parts=[res.real,res.imag];distance=[max(mp.mpf(0),mp.mpf(rectangle[part][0])-x,x-mp.mpf(rectangle[part][1])) for part,x in zip(['real','imag'],parts)];shift=abs(number(row['Newton_displacement']));extras.append((max(distance),shift));emit('pop%02d_'%i+key,{'independent_residue':row['residue'],'saved_residue_rectangle':rectangle,'component_distance_outside_saved_rectangle':list(map(text,distance)),'Newton_displacement_absolute':text(shift),'literal_component_membership':row['residue_rectangle_components_contain_value']})
    for name,obj in [(run,wl),(extra_run,ex)]:
        folder=Path('_scratch/s11c/path_a_stage1_a1_'+name);lines=[]
        for stream in ['stdout','stderr']:
            for n,line in enumerate((folder/stream).read_text().splitlines(),1):
                if '::' in line:lines.append({'stream':stream,'line':n,'text':line})
        messages[name]={'literal_lines':lines,'saved_kernel_message_object':obj['kernel_messages']}
emit('nonreal_comparison',{'records':len(nonreal),'maximum_absolute_residue_difference':text(max(x[0] for x in nonreal)),'maximum_relative_residue_difference':text(max(x[1] for x in nonreal)),'maximum_Newton_displacement':text(max(x[2] for x in nonreal))})
emit('additional_comparison',{'records':len(extras),'maximum_distance_outside_saved_residue_rectangle':text(max((x[0] for x in extras),default=0)),'maximum_Newton_displacement':text(max((x[1] for x in extras),default=0)),'scope':'Tiny numerical imaginary remainders are reported literally against exactly real rectangles; no suppression or hidden tolerance.'})
emit('literal_Wolfram_message_lines',messages)
emit('coverage',{'finite_preparations':len(counts),'all_finite_catalog_counts_reconciled':all(counts),'population00_complete':False,'global_exterior_complete':False})
