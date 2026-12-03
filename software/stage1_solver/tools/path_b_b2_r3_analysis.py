#!/usr/bin/env python3
"""Saved-trajectory R3 analysis; no field evolution or desired-value guard."""
import argparse,itertools,json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from path_b_b2_common import BASE,emit,encode

def timefit(rows,window,g):
 rr=[r for r in rows if window[0]-1e-9<=r['t']<=window[1]+1e-9 and abs(r['t']/.3-round(r['t']/.3))<1e-8]
 t=np.array([r['t'] for r in rr]);y=np.array([r['z_CoE'] for r in rr]);X=np.column_stack([t*0+1,t,t*t]);c,_,rank,sv=np.linalg.lstsq(X,y,rcond=None);res=y-X@c
 return {'coefficients':c,'a_over_minus_g':float(2*c[2]/(-g)),'max_residual':float(max(abs(res))),'times':t,'z_CoE':y,'sample_count':len(t)}
def linear(X,y,names):
 c,_,rank,sv=np.linalg.lstsq(X,y,rcond=None);res=y-X@c;df=len(y)-len(c)
 out={'parameters':dict(zip(names,c)),'rank':int(rank),'parameter_count':len(c),'residual_df':df,'singular_values':sv,
  'residuals':res,'rms_residual':float(np.sqrt(np.mean(res*res))),'admissible':bool(rank==len(c) and df>0)}
 if out['admissible']:
  cov=float(res@res/df)*np.linalg.pinv(X.T@X);se=float(np.sqrt(max(0,cov[0,0])));out.update(intercept=float(c[0]),intercept_SE=se,intercept_plus_minus_2SE=[float(c[0]-2*se),float(c[0]+2*se)])
 else:out['exclusion_reason']='rank deficiency or nonpositive residual degrees of freedom; no target-value filter'
 return out
def richardson(rows):
 out=[]
 for triple in itertools.combinations(sorted(rows,key=lambda r:-r['h']),3):
  hs=np.array([r['h'] for r in triple]);ys=np.array([r['y'] for r in triple]);den=ys[1]-ys[2]
  record={'h':hs,'y':ys,'successive_difference_ratio':float((ys[0]-ys[1])/den) if den else None,'p_roots':[]}
  if den:
   ratio=(ys[0]-ys[1])/den
   def fun(p):
    a=np.log(hs[0]/hs[1]);b=np.log(hs[1]/hs[2]);return (a/b if abs(p)<1e-9 else np.exp(p*b)*np.expm1(p*a)/np.expm1(p*b))-ratio
   grid=np.linspace(-10,10,401)
   for a,b in zip(grid[:-1],grid[1:]):
    if fun(a)*fun(b)<0:
     p=brentq(fun,a,b);A=np.column_stack([np.ones(3),hs**p]);c=np.linalg.lstsq(A,ys,rcond=None)[0];record['p_roots'].append({'p':float(p),'extrapolated_y0':float(c[0])})
  record['root_search_domain']=[-10,10];out.append(record)
 return out
def makefit(rows,bc,route,window,rd,qd,h4,gd,gx,mixed,mixed2,subset,pred):
 use=[r for r in rows if r['gauss_bc']==bc and r['metric']=='gr']
 if route=='fixed':use=[r for r in use if r['g']==.0002]
 if subset=='omit24':use=[r for r in use if r['R']!=24]
 elif subset=='omit96':use=[r for r in use if r['R']!=96]
 elif subset=='Rmin36':use=[r for r in use if r['R']>=36]
 names=['a0']+[f'c{x}' for x in range(1,rd+1)]+[f'd{x}_q' for x in range(qd+1)]
 if h4>=0:names += [f'e{x}_q2' for x in range(h4+1)]
 if route=='direct':names += [f'b{x}_G' for x in range(gx+1)]
 elif route=='analytic':names += [f'b{x}_G' for x in range(1,gx+1)]
 if route!='fixed':names += [f'bq{x}_G' for x in range(1,mixed+1)]
 if route!='fixed' and gd==2:names += ['b0_G2']
 if route!='fixed' and gd==2:names += [f'bq{x}_G2' for x in range(1,mixed2+1)]
 X=[];Y=[];observations=[]
 for r in use:
  x=24/r['R'];q=(r['h']/.3)**2;G=r['g']/.0002
  v=[1.]+[x**j for j in range(1,rd+1)]+[q*x**j for j in range(qd+1)]
  if h4>=0:v += [q*q*x**j for j in range(h4+1)]
  if route=='direct':v += [G*x**j for j in range(gx+1)]
  elif route=='analytic':v += [G*x**j for j in range(1,gx+1)]
  if route!='fixed':v += [G*q**j for j in range(1,mixed+1)]
  if route!='fixed' and gd==2:v += [G*G]
  if route!='fixed' and gd==2:v += [G*G*q**j for j in range(1,mixed2+1)]
  raw=r['windows'][window];corr=pred*r['g'] if route=='analytic' and bc=='curved_exact' else 0.
  X.append(v);Y.append(raw-corr);observations.append({'case':r['job'],'R':r['R'],'h':r['h'],'g':r['g'],'raw':raw,'analytic_and_grid_correction':corr,'fit_y':raw-corr})
 fit=linear(np.array(X),np.array(Y),names);fit.update(bc=bc,route=route,window=window,R_degree=rd,h2_R_degree=qd,h4_R_degree=h4,g_degree=gd,g_R_degree=gx,subset=subset,
  mixed_g_grid_degree=mixed,mixed_g2_grid_degree=mixed2,analytic_curved_g_slope=pred,observations=observations)
 return fit
def summarize(fits,primary):
 good=[f for f in fits if f['admissible']]
 return {'primary':primary,'admissible_fits':len(good),'excluded_fits':len(fits)-len(good),
  'model_range':[min(f['intercept'] for f in good),max(f['intercept'] for f in good)],
  'expanded_sensitivity_range':[min(f['intercept_plus_minus_2SE'][0] for f in good),max(f['intercept_plus_minus_2SE'][1] for f in good)]}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());study=json.loads(Path(cfg['study']).read_text());found=json.loads(Path(cfg['foundations']).read_text())
 out=json.loads(Path(cfg['round2_analysis']).read_text());out['round2_fixed_g_common_intercept_status']='SUPERSEDED: flat and curved_exact have different O(g) relative boundary terms at fixed nonzero g. Historical numbers retained verbatim below in round2; not a primary R3 estimate.'
 r3={'base_commit':BASE,'review_verdict_received':'REVISE','review_source':'User-reported independent Round-2 findings B1-R2, N1-R2 and N4-R2; no fabricated review artifact','physics_target_assertions':0,'policy':study['analysis_policy'],
  'symbolic_source':cfg['foundations'],'cases':[],'slopes':[],'BC_slope_differences':[],'grid_ladders':[],'fits':{},'summaries':{}}
 out['round3']=r3;windows=study['analysis_policy']['time_windows'];tags=[f'{w[0]:g}:{w[1]:g}' for w in windows]
 for case in study['cases']:
  data=json.loads(Path(case['path']).read_text());f={tag:timefit(data['rows'],w,case['g']) for tag,w in zip(tags,windows)}
  r3['cases'].append({**case,'time_fits':f,'windows':{tag:obj['a_over_minus_g'] for tag,obj in f.items()},'global_summary':data['summary'],'initial_gauss':data['initial_gauss']})
 emit(args.output,out)
 targets={}
 for name in ['neutral','charged','high_em']:
  target=name if name=='neutral' else name+'_minus_neutral';rows=[]
  for c in r3['cases']:
   if c['state']!=name:continue
   n=next(x for x in r3['cases'] if x['state']=='neutral' and all(x[k]==c[k] for k in ['R','h','g','gauss_bc','metric']))
   rows.append({k:c[k] for k in ['job','R','h','g','gauss_bc','metric']}|{'windows':{t:c['windows'][t]-(n['windows'][t] if name!='neutral' else 0.) for t in tags}})
  targets[target]=rows
  for metric in ['gr','lapse']:
   pred=next(p['predicted_curved_relative_g_slope'] for p in found['predictions'] if p['state']==name and p['metric']==metric)
   for bc in ['flat','curved_exact']:
    for R,hh in sorted(set((c['R'],c['h']) for c in rows)):
     use=sorted([c for c in rows if c['metric']==metric and c['gauss_bc']==bc and c['R']==R and c['h']==hh],key=lambda c:c['g'])
     if len(use)!=3:continue
     G=np.array([c['g']/.0002 for c in use]);y=np.array([c['windows']['0:12'] for c in use]);lin=linear(np.column_stack([G*0+1,G]),y,['a0','b_G']);quad=np.linalg.solve(np.column_stack([G*0+1,G,G*G]),y)
     r3['slopes'].append({'target':target,'metric':metric,'bc':bc,'R':R,'h':hh,'g':[c['g'] for c in use],'y':y,'linear_fit':lin,
      'slope_per_g':lin['parameters']['b_G']/.0002,'quadratic_g0_slope':float(quad[1]/.0002),'quadratic_g0_intercept':float(quad[0]),
      'predicted_uniform_boundary_slope':pred if bc=='curved_exact' else 0.,'slope_minus_prediction':lin['parameters']['b_G']/.0002-(pred if bc=='curved_exact' else 0.)})
  for bc,R,gg in itertools.product(['curved_exact','flat'],[24,36,48],[.0001,.0002,.0004]):
   use=[{'h':c['h'],'y':c['windows']['0:12'],'job':c['job']} for c in rows if c['R']==R and c['g']==gg and c['metric']=='gr' and c['gauss_bc']==bc]
   if len(use)<3:continue
   h=np.array([c['h'] for c in use]);q=(h/.3)**2;y=np.array([c['y'] for c in use]);X=np.column_stack([q*0+1,q,q*q]);coef=np.linalg.lstsq(X,y,rcond=None)[0]
   raw={'target':target,'bc':bc,'R':R,'g':gg,'data':use,'generalized_Richardson':richardson(use),'h2_h4_fit':{'y0':float(coef[0]),'d2_q':float(coef[1]),'d4_q2':float(coef[2]),'residuals':y-X@coef},'three_level_h4_coefficients':[]}
   for tri in itertools.combinations(range(len(h)),3):
    ix=list(tri);c=np.linalg.solve(X[ix],y[ix]);raw['three_level_h4_coefficients'].append({'h':h[ix],'y0':float(c[0]),'d2_q':float(c[1]),'d4_q2':float(c[2])})
   r3['grid_ladders'].append(raw)
 emit(args.output,out)
 for c in r3['slopes']:
  if c['bc']!='curved_exact':continue
  f=next((x for x in r3['slopes'] if x['target']==c['target'] and x['metric']==c['metric'] and x['R']==c['R'] and x['h']==c['h'] and x['bc']=='flat'),None)
  if f:r3['BC_slope_differences'].append({'target':c['target'],'metric':c['metric'],'R':c['R'],'h':c['h'],'curved_minus_flat_slope':c['slope_per_g']-f['slope_per_g'],'analytic_uniform_prediction':c['predicted_uniform_boundary_slope'],'quadratic_g0_curved_minus_flat':c['quadratic_g0_slope']-f['quadratic_g0_slope']})
 for target,rows in targets.items():
  name=target.removesuffix('_minus_neutral');pred=next(p['predicted_curved_relative_g_slope'] for p in found['predictions'] if p['state']==name and p['metric']=='gr')
  r3['fits'][target]={};r3['summaries'][target]={}
  for bc in ['flat','curved_exact']:
   r3['fits'][target][bc]={};r3['summaries'][target][bc]={}
   for route in ['fixed','direct','analytic']:
    fits=[]
    hforms=[(1,-1),(1,0),(1,1)] if bc=='curved_exact' else [(1,-1),(1,0)]
    gforms=[(0,0,0,0)] if route=='fixed' else ([(1,1,0,0),(1,1,1,0),(1,1,2,0),(1,2,2,0),(2,0,2,0),(2,1,2,0),(2,1,2,1)] if route=='direct' else [(2,0,0,0),(2,1,1,0),(2,1,2,0),(2,2,2,0),(2,1,2,1)])
    for rd,(qd,h4),(gd,gx,mixed,mixed2),subset,window in itertools.product([2,3],hforms,gforms,['all','omit24','omit96'],tags):
     fits.append(makefit(rows,bc,route,window,rd,qd,h4,gd,gx,mixed,mixed2,subset,pred))
    primary=next(f for f in fits if f['R_degree']==2 and f['h4_R_degree']==0 and f['subset']=='all' and f['window']=='0:12' and (route=='fixed' or (f['g_degree']==(1 if route=='direct' else 2) and f['g_R_degree']==1 and f['mixed_g_grid_degree']==2 and f['mixed_g2_grid_degree']==0)))
    r3['fits'][target][bc][route]=fits;r3['summaries'][target][bc][route]=summarize(fits,primary)
    if route=='fixed':
     summary=r3['summaries'][target][bc][route];shift=pred*.0002 if bc=='curved_exact' else 0.;summary['analytic_g2_shift']=shift
     summary['fixed_g_after_uniform_subtraction_primary']=primary.get('intercept',float('nan'))-shift
     summary['fixed_g_after_uniform_subtraction_range']=[v-shift for v in summary['expanded_sensitivity_range']]
  emit(args.output,out);print(json.dumps({'target':target,'limits':{bc:{route:{k:v for k,v in r3['summaries'][target][bc][route].items() if k!='primary'}|{'primary_intercept':r3['summaries'][target][bc][route]['primary'].get('intercept')} for route in ['fixed','direct','analytic']} for bc in ['flat','curved_exact']}},default=encode),flush=True)
 r3['limitations']=['No fixed-g intercept is pooled between boundary conditions. Historical Round-2 common fits are superseded.',
  'The zero-gradient/domain/grid limits are numerical extrapolations over finite weak-gradient domains, not a proof of a uniform limit for arbitrarily large gR.',
  'Crossed gradients and three h levels at R48 identify g*h^2 and g*h^4 coefficients. Their further inverse-radius dependence and still higher polynomial terms are not independently measured.',
  'Flat BC has three h levels at R48; its spatially constant h4 coefficient is fitted directly, while additional inverse-radius dependence is not separately resolved.',
  'Expanded model/subset/window ranges include residual-scaled +/-2 fit SE and measured h4 sensitivity; they are not statistical confidence intervals or rigorous error bounds.',
  'The analytic-subtraction route fixes only the independently derived boundary coefficient, not the physical acceleration or continuum intercept.']
 emit(args.output,out)
 print(json.dumps({'gradient_slopes':r3['slopes'],'BC_slope_differences':r3['BC_slope_differences'],'grid_ladders':r3['grid_ladders']},default=encode),flush=True)
if __name__=='__main__':main()
