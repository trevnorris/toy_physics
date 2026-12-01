#!/usr/bin/env python3
"""Explicit saved-data fits and analytic calibration conversions; guarded."""
import argparse,hashlib,json
from pathlib import Path
import mpmath as mp
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 if a.output.exists():raise SystemExit('Existing output: no implicit overwrite')
 cfg=json.loads(a.input.read_text());root=(a.input.resolve().parent/cfg['paper_root']).resolve();mp.mp.dps=80;values={};inputs={}
 def read(path):inputs[path]=sha(root/path);return json.loads((root/path).read_text(),parse_float=str)
 def N(x):return mp.mpf(str(x))
 def add(key,val,units,formula,selectors,kind='analytic conversion',window='declared parameter values'):
  row=dict(full_precision_literal=mp.nstr(val,60),units=units,formula=formula,selectors=selectors,kind=kind,statistic_window=window,limitation=cfg['scope'])
  values[key]=row;print(json.dumps(dict(id=key,**row)),flush=True)
 prior=read(cfg['prior_analytics']);v=lambda key:N(prior['values'][key]['full_precision_literal'])
 E0=v('benchmark_E0_GeV');H0=v('base_H_upper_m');L0=v('wall_linear_2_width_bound_m');lbH=1/v('base_H_over_lb')
 old=read(cfg['prior_constants']);const=old['CODATA2022'];c=N(const['c_m_per_s']);hb=N(const['h_J_s'])/(2*mp.pi);G=N(const['G_m3_per_kg_s2']);ev=N(const['e_C'])
 lp=mp.sqrt(hb*G/c**3);Ep=mp.sqrt(hb*c**5/G)/(ev*10**9)
 sel=[cfg['prior_analytics']+'#/values',cfg['prior_constants']+'#/CODATA2022']
 for tag,scale in [('fraction',mp.sqrt(N(cfg['width_fraction'])*H0/L0)),('planck',lp/L0)]:
  for field,val,unit,formula in [('scale',scale,'1','E0_new/E0_base'),('E0_GeV',E0*scale,'GeV','E0_base scale'),('H_m',H0/scale,'m','H_base/scale'),('E0_over_Planck',E0*scale/Ep,'1','E0_new/E_Planck'),('width_m',L0*scale,'m','linear 1 TeV bound times scale')]:
   add('calibration_'+tag+'_'+field,val,unit,formula,sel)
 add('planck_length_m',lp,'m','sqrt(hbar G/c^3)',sel);add('planck_energy_GeV',Ep,'GeV','sqrt(hbar c^5/G)/(e 1e9)',sel)
 ratio=1+2*lbH;add('pole_zero_low_frequency_ratio',ratio,'1','1+2 ell_b/H; equal densities and symmetric profiles',sel)
 for key,record in prior['values'].items():
  if key.startswith('wall_') and key.endswith('_width_bound_m'):
   add('pole_'+key,N(record['full_precision_literal'])/ratio,'m','zero width bound / pole-to-zero absorption ratio',[cfg['prior_analytics']+'#/values/'+key])
 datasets={'zero':{},'pole':{}}
 for path in cfg['zero_results']:
  d=read(path)
  for name,case in d['cases'].items():datasets['zero'][name]=(path,case)
 pd=read(cfg['pole_results'])
 datasets['pole']={name:(cfg['pole_results'],case) for name,case in pd['cases'].items()}
 fits={}
 for law,cases in datasets.items():
  fits[law]={}
  for n in cfg['resolutions']:
   xs=[N(x) for x in cfg['widths']];ys=[];selectors=[]
   for ell in cfg['widths']:
    name=f'ell_{ell}_n_{n}';path,case=cases[name];ys.append(N(case['fits'][0]['gamma_ratio']));selectors.append(path+'#/cases/'+name+'/fits/0/gamma_ratio')
   mx=sum(xs)/len(xs);my=sum(ys)/len(ys);slope=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs);intercept=my-slope*mx
   residuals=[y-(intercept+slope*x) for x,y in zip(xs,ys)]
   for field,val,unit,formula in [('intercept',intercept,'1','unweighted least-squares intercept at ell=0'),('slope',slope,'guide length^-1','unweighted slope in ell'),('slope_H',80*slope,'1','slope multiplying ell/H, H=80'),('max_abs_residual',max(abs(z) for z in residuals),'1','maximum residual of three-width linear fit')]:
    add(law+'_fit_n'+str(n)+'_'+field,val,unit,formula,selectors,'saved-data fitted extrapolation','widths 8,4,2; first declared lifetime window [0.4,1.8]; no extrapolation error bound')
   fits[law][str(n)]=dict(widths=cfg['widths'],ratios=[str(y) for y in ys],slope=str(slope),intercept=str(intercept),residuals=[str(y) for y in residuals],selectors=selectors)
 out=dict(status='completed',authorship=cfg['authorship'],config=cfg,source_sha256=sha(__file__),config_sha256=sha(a.input),input_sha256=inputs,values=values,linear_fits=fits)
 a.output.write_text(json.dumps(out,indent=2)+'\n')
 if not all(mp.isfinite(N(row['full_precision_literal'])) for row in values.values()):raise RuntimeError('Nonfinite reduction; raw values retained')
if __name__=='__main__':main()
