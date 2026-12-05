"""Reconcile new completed cross-checks; no underlying calculation is replayed."""
import json,re
from pathlib import Path
import sympy as s
import mpmath as mp

mp.mp.dps=110;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def load(name):return json.loads((d/(name+'.json')).read_text())
def text(x):return mp.nstr(x,90)
def number(x):
    expr=s.sympify(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e'),locals={'I':s.I})
    return mp.mpc(str(s.N(s.re(expr),110)),str(s.N(s.im(expr),110)))
def emit(k,v):out[k]=v;(d/'recent_verification_assessment.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
wl=load('r3_local_verify8192_eps0p1_s0_fr_n5');he=[];de=[];qe=[]
for key,row in wl.items():
    if key.startswith('sample_'):
        h=abs(number(row['H_difference']));p=abs(number(row['Hprime_difference']));he.append(h);de.append(p);emit(key,{'H_absolute_difference':text(h),'Hprime_absolute_difference':text(p)})
    if key.startswith('quadrature_'):
        vals=[abs(number(x)) for x in row['differences']];qe+=vals;emit(key,{'reported_absolute_differences':list(map(text,vals)),'scope':'Numerical zeros carry the saved Wolfram precision metadata; they are not exact symbolic equalities.'})
emit('local_Wolfram_comparison',{'samples':len(he),'max_H_absolute_difference':text(max(he)),'max_Hprime_absolute_difference':text(max(de)),'quadrature_moments':len(qe),'kernel_messages':wl['kernel_messages']})
local=load('r3_pole_refined8192_eps0p1_s0_fr_n5');records=[(k,v) for k,v in local.items() if k.endswith('_certified_pole')];small=min(records,key=lambda kv:mp.mpf(kv[1]['disk_radius']));best=min(records,key=lambda kv:mp.mpf(kv[1]['residue_error_bound']))
emit('refined_pole_selection',{'root_disk_source':small[0],'root_disk':small[1],'residue_source':best[0],'residue_rectangle':best[1]['residue_times_hkappa2_rectangle'],'residue_error_bound':best[1]['residue_error_bound'],'same_zero_reason':'These are concentric nested circles, each with certified count one. The smallest root disk and the tightest Cauchy residue enclosure therefore apply to the same physical zero.','global_census':False})
time=load('retarded_fourier_refine');errors=[];extraction=[];cut=[];euler=[]
for key,row in time.items():
    if not key.endswith('_comparison'):continue
    for field,dest in [('selected_minus_spectral_cut',errors),('extraction_difference',extraction),('frequency_cut_difference',cut),('Euler_level_difference',euler)]:dest.extend(abs(mp.mpc(v['real'],v['imag'])) for v in row[field])
    emit('time_'+key,row)
emit('retarded_comparison',{'selected_channel_time_pairs':len(errors),'max_Fourier_minus_spectral_cut':text(max(errors)),'max_extraction_parameter_difference':text(max(extraction)),'max_frequency_cut_difference':text(max(cut)),'max_Euler_level_difference':text(max(euler)),'scope':'Observed independent numerical agreement at four selected pilot times. Original unsettled deHoog/quadosc outputs are preserved and are not used as accuracy evidence.'})
lines=[]
folder=Path('_scratch/s11c/path_a_stage1_a1_r3_local_verify8192_eps0p1_s0_fr_n5')
for stream in ['stdout','stderr']:
    for i,line in enumerate((folder/stream).read_text().splitlines(),1):
        if '::' in line:lines.append({'stream':stream,'line':i,'text':line})
emit('literal_Wolfram_message_lines',lines)
