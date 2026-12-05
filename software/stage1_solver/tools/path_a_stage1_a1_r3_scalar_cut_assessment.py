"""Compare new cut quadrature, independently verified kernels, and saved times."""
import argparse,json,re
from pathlib import Path
import mpmath as mp
import sympy as sy
mp.mp.dps=120
def num(x):return mp.mpf(str(sy.N(sy.sympify(re.sub(r'`+[0-9.]*','',str(x)).replace('*^','e'),rational=True),120)))
def txt(x):return mp.nstr(x,100)
def main():
 p=argparse.ArgumentParser();p.add_argument('--cut',type=Path,required=True);p.add_argument('--wolfram',type=Path,required=True);p.add_argument('--bromwich',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();cut=json.loads(a.cut.read_text());wl=json.loads(a.wolfram.read_text());brom=json.loads(a.bromwich.read_text());out={};journal=a.output.with_suffix('.raw.jsonl').open('x')
 def emit(k,v):
  out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
 rows=[v for k,v in wl.items() if k.startswith('case') and k.endswith('_raw')];rel=[num(r['relative_difference']) for r in rows];absd=[num(r['absolute_difference']) for r in rows];lines=[]
 for s in ['stdout','stderr']:lines += [{'stream':s,'line':i,'text':t} for i,t in enumerate((Path('_scratch/s11c/path_a_stage1_a1_r3_scalar_cut_kernel_wolfram_mesh32768')/s).read_text().splitlines(),1) if '::' in t]
 emit('kernel_comparison_raw',{'Wolfram_messages':wl['kernel_messages'],'literal_lines':lines,'absolute_differences':list(map(txt,absd)),'relative_differences':list(map(txt,rel)),'A_difference':wl['parameters']['A_difference']})
 emit('kernel_comparison',{'zero_messages':not lines and int(wl['kernel_messages']['count'])==0,'points':len(rows),'maximum_absolute_difference':txt(max(absd)),'maximum_relative_difference':txt(max(rel)),'qualification':'Independent high-precision checks of selected new long-double exact-cut nodes, including the complete infinite quadratic tail. They do not bound every quadrature node.'})
 low=cut['order12_result'];high=cut['order24_result'];bound=cut['tail_bound_raw'];disp=[]
 for j,q in enumerate(high['q']):
  x=mp.mpf(high['missing_dispersion'][j]);err=abs(mp.mpf(high['dispersion_integral_0_S'][j])-mp.mpf(low['dispersion_integral_0_S'][j]));upper=mp.mpf(bound['dispersion_tail_upper'][j]);raw={'q':q,'finite_integral':high['dispersion_integral_0_S'][j],'complete_Freg':high['full_Freg_q'][j],'missing_tail':txt(x),'positive_tail_upper':txt(upper),'Gauss_order_difference':txt(err)};emit('dispersion_q'+q+'_raw',raw);disp.append({'q':q,'missing_within_positive_tail_bound_allowing_observed_Gauss_difference':-err<=x<=upper+err})
 emit('dispersion_assessment',{'cases':disp,'minimum_sampled_rho':high['minimum_sampled_rho'],'maximum_sampled_rho':high['maximum_sampled_rho'],'total_spectral_weight':'Divergent for xi=0; the weighted dispersion integral converges.','qualification':'Reference-model closure with an explicit infinite-tail component bound. The observed Gauss difference is a control, not a rigorous total quadrature-error certificate.'})
 eta=list(map(sy.Rational,high['eta']));configs={'all_six':[0,1,2,3,4,5],'five_eta_ge_0p02':[0,1,2,3,4],'four_eta_ge_0p02':[1,2,3,4],'three_eta_ge_0p02':[2,3,4]};weights={}
 for label,inds in configs.items():
  ww=[sy.prod(-eta[j]/(eta[i]-eta[j]) for j in inds if j!=i) for i in inds];weights[label]=(inds,ww);emit(label+'_extrapolation_raw',{'eta_indices':inds,'eta':[str(eta[i]) for i in inds],'weights':list(map(str,ww)),'constant_reproduction_residual':str(sum(ww)-1),'higher_polynomial_residuals':[str(sum(w*eta[i]**p for i,w in zip(inds,ww))) for p in range(1,len(inds))],'meaning':'Finite-degree numerical extrapolation to eta=0 only. No bound on the Abel-limit extrapolation remainder is asserted.'})
 compared=[];missing=[]
 for ki,ktext in enumerate(high['k']):
  for ti,ttext in enumerate(high['times']):
   k=mp.mpf(ktext);t=mp.mpf(ttext);choices=[(key,row) for key,row in brom.items() if isinstance(row,dict) and 'degree' in row and mp.mpf(row['k_over_kappa'])==k and mp.mpf(row['t_ckappa'])==t];choices.sort(key=lambda x:x[1]['degree']);ref=choices[-1] if choices else None;est={};control={};tails={}
   for label,(inds,ww) in weights.items():
    w=list(map(num,ww));values=[mp.mpf(high['full_Abel_response'][i][ki][ti]) for i in inds];lower=[mp.mpf(low['full_Abel_response'][i][ki][ti]) for i in inds];est[label]=sum(x*y for x,y in zip(w,values));control[label]=sum(abs(x)*abs(y-z) for x,y,z in zip(w,values,lower));tails[label]=sum(abs(x)*mp.mpf(bound['Abel_time_tail_upper'][i]) for i,x in zip(inds,w))
   raw={'k':ktext,'t':ttext,'Abel_extrapolates':{j:txt(x) for j,x in est.items()},'weighted_Gauss_controls':{j:txt(x) for j,x in control.items()},'weighted_infinite_Abel_tail_bounds':{j:txt(x) for j,x in tails.items()},'Bromwich_key':ref[0] if ref else None,'Bromwich':ref[1] if ref else None,'cutoff_frequency':str(mp.sqrt(mp.mpf(bound['S'])))}
   if ref:
    value=mp.mpf(ref[1]['full_G']['real']);raw['cut_minus_Bromwich']={j:txt(x-value) for j,x in est.items()};compared.append({'k':ktext,'t':ttext,'Bromwich_degree':ref[1]['degree'],'five_eta_difference':txt(est['five_eta_ge_0p02']-value),'four_five_extrapolation_difference':txt(abs(est['five_eta_ge_0p02']-est['four_eta_ge_0p02']))})
   else:missing.append({'k':ktext,'t':ttext})
   emit('k'+ktext+'_t'+ttext+'_raw',raw)
 emit('time_comparison_summary',{'available_comparisons':compared,'Bromwich_points_not_yet_available':missing,'negative_time_support':'Zero from the exact retarded Stieltjes construction; no numerical clipping.','qualification':'Independent cut/de Hoog comparison of one massless scalar spin-2 reference spectrum. Mesh error, exact continuum uncertainty, and Abel extrapolation error remain separate.'})
 emit('coverage',{'Stage_A1_complete':False,'complete_response_error_bound':False,'all_populations_completed':False});a.output.write_text(json.dumps(out,indent=2)+'\n');journal.close()
if __name__=='__main__':main()
