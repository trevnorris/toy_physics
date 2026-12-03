#!/usr/bin/env python3
"""Finish unfinished saved-data coefficient analysis, preserving the failed run.
No PDE/BVP/geodesic replay. Nonfinite raw orbit records are emitted and omitted
from fits without replacement or adjustment of their values.
"""
import argparse,json
from pathlib import Path
import numpy as np
from path_b_b3_common import BASE,emit
from path_b_b3_analysis import fit

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);args=ap.parse_args();cfg=json.loads(Path(args.input).read_text());root=Path(cfg['root']);out=json.loads(Path(cfg['partial_analysis']).read_text())
 out['continuation_of_preserved_incomplete_analysis']=cfg['partial_analysis'];out['input_paths'].append(cfg['partial_analysis'])
 def save(k,v):out[k]=v;emit(args.output,out)
 # Geodesic coefficients fitted jointly across compositions and couplings, so
 # mass-squared and charge-squared columns are not degenerate.
 geos=[]
 for p in root.glob('geodesics_*.json'):
  d=json.loads(p.read_text());geos.extend(d['rows']);out['input_paths'].append(str(p))
 excluded=[];warnings=[]
 for gr in geos:
  for r in gr['orbits']:
   tag={'state':gr['state'],'kappa':gr['kappa'],'record':r}
   if isinstance(r['advance'],dict):excluded.append(tag)
   if r.get('quadrature_warnings'):warnings.append(tag)
 save('orbital_nonfinite_exclusions',excluded);save('orbital_warning_records',warnings)
 deflection=[];shapiro=[];orbitfits=[];metricfits=[]
 for gr in geos:
  for ma in gr['maps']:
   metricfits.append({'state':gr['state'],'kappa':gr['kappa'],'m':gr['m'],'q_squared':gr['q_squared'],'tol':ma['tol'],'fits':ma['result']['fits'],'RN_g00_max_discrepancy':ma['result']['exterior']['RN_g00_max_discrepancy'],'isotropic_map_max_discrepancy':ma['result']['exterior']['isotropic_algebraic_map_max_discrepancy']})
 for outer in [100.,300.,1000.]:
  for tol in [2e-10,2e-12]:
   for lower in [12.,20.,30.]:
    for order in [2,3]:
     X=[];yy=[];tags=[]
     for gr in geos:
      for r in gr['null']:
       if r['outer_factor']!=outer or r['tol']!=tol or r['impact_over_wall']<lower:continue
       x=gr['m']/r['b'];z=gr['q_squared']/r['b']**2;X.append([x,x*x,z]+([x**3,x*z] if order==3 else []));yy.append(r['deflection_subtracted_flat_finite_angle']);tags.append([gr['state'],gr['kappa'],r['b']])
     ff=fit(X,yy);ff.update({'outer_over_b':outer,'tol':tol,'min_b_over_wall':lower,'order':order,'column_names':['m/b','m^2/b^2','q2/b^2']+(['m^3/b^3','m*q2/b^3'] if order==3 else []),'raw_y':yy,'sample_tags':tags});deflection.append(ff)
 for outer in [16.,32.,64.]:
  for lower in [12.,20.,30.]:
   for order in [2,3]:
    X=[];yy=[]
    for gr in geos:
     for r in gr['shapiro']:
      if r['outer_factor']!=outer or r['tol']!=2e-12 or r['impact_over_wall']<lower:continue
      b=r['flat_endpoint_impact'];x=gr['m']/b;z=gr['q_squared']/b**2;X.append([x,x*x,z]+([x**3,x*z] if order==3 else []));yy.append(r['delay_fixed_endpoints']/b)
    ff=fit(X,yy);ff.update({'outer_over_flat_b':outer,'min_b_over_wall':lower,'order':order,'column_names':['m/b','m^2/b^2','q2/b^2']+(['m^3/b^3','m*q2/b^3'] if order==3 else []),'raw_y':yy});shapiro.append(ff)
 for ecc in [.1,.3,.5]:
  for lower in [20.,30.,45.]:
   for order in [2,3]:
    X=[];yy=[]
    for gr in geos:
     for r in gr['orbits']:
      if r['eccentricity']!=ecc or r['p_over_wall']<lower or r['tol']!=2e-12:continue
      if isinstance(r['advance'],dict):continue
      x=gr['m']/r['p_orb'];chi=gr['q_squared']/gr['m']**2;X.append([x,chi*x,x*x,chi*x*x,chi*chi*x*x]+([x**3,chi*x**3,chi**2*x**3,chi**3*x**3] if order==3 else []));yy.append(r['advance'])
    ff=fit(X,yy);ff.update({'eccentricity':ecc,'min_p_over_wall':lower,'order':order,'columns':['m/p','q2/(m*p)','m^2/p^2','q2/p^2','q2^2/(m^2*p^2)']+(['m^3/p^3','m*q2/p^3','q2^2/(m*p^3)','q2^3/(m^3*p^3)'] if order==3 else []),'raw_y':yy,'finite_record_filter':'Only records whose saved advance is numeric. Nonfinite records are preserved in orbital_nonfinite_exclusions; no orbit was rerun.'});orbitfits.append(ff)
 save('isotropic_metric_fits',metricfits)
 metric_structure=[]
 for lower in [1.,2.,4.]:
  for order in [3,4,5]:
   selected=[(r,next(f for f in r['fits'] if f['min_r_over_R']==lower and f['order']==order)) for r in metricfits if r['tol']==2e-12]
   for sector in ['g00_coefficients','spatial_coefficients']:
    for power in [1,2,3]:
     X=[];yy=[]
     for r,f in selected:
      m=r['m'];q=r['q_squared'];X.append([m] if power==1 else [m*m,q] if power==2 else [m**3,m*q]);yy.append(f[sector][power-1])
     ff=fit(X,yy);ff.update({'min_r_over_R':lower,'radial_fit_order':order,'sector':sector,'rho_inverse_power':power,'columns':['m'] if power==1 else ['m^2','q2'] if power==2 else ['m^3','m*q2']});metric_structure.append(ff)
 save('isotropic_mass_charge_structure',metric_structure);save('deflection_fits',deflection);save('Shapiro_fits',shapiro);save('orbital_precession_fits',orbitfits)
 out['complete']=True;emit(args.output,out);print(json.dumps({'geodesic_spacetimes':len(geos),'nonfinite_orbit_records_preserved':len(excluded),'physics_target_assertions':0}),flush=True)
if __name__=='__main__':main()
