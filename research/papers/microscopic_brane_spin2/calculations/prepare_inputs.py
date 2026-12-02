#!/usr/bin/env python3
"""Select saved numeric operands and their exact immutable JSON pointers."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
def main():
    root,out=cli();guarded();sources=[]
    def get(stem,ptr):
        path=MEAS+'paper4_stage1'+stem+'.json'
        val=pointer(read(root/path),ptr)
        sources.append({'path':path,'pointer':ptr,'sha256':sha(root/path)})
        return val
    pv=get('b_pv_scan','/rows')
    ds=get('d_loops','/numerics')
    rs=get('e_brane','/RS_response/quadratures')
    dg=get('e_brane','/DGP_response/quadratures')
    rays=get('e_probe','/bouncing_ray_checks')
    heat=get('e_heat_kernel','/curved_background_inverse_problem/backgrounds')
    inp={'scope':'Saved measurements and mathematical preparation inputs; no old producer imports.',
         'sources':sources,'pv':[{'id':str(i),'alpha':r['alpha_Phi'],'mu':r['mu'],'masses':r['PV_masses'],'Q':r['cutoffs'][-1]['Q'],'saved':r['cutoffs'][-1]['refined']['shift']} for i,r in enumerate(pv)],
         'd1':[{'id':str(i),'a':r['a'],'c':r['speed_ratio'],'kappa':r['kappa_reference_units'],'Q':r['Q'],'saved':r['coefficients_per_eps_loop'],'rho':r['phonon_delta_rho_over_rho_fixed_mu_per_eps_loop']} for i,r in enumerate(ds) if r['radial_order']==128],
         'rs':rs,'dgp':dg,'rays':rays,'heat_backgrounds':heat,
         'precision_digits':40,'numeric_comparison_tolerance':'2e-10',
         'definitions':{'pi':'circle constant','half':'1/2','spatial_dimensions':3,'spacetime_dimensions':4,'bulk_dimensions':5}}
    write(out/'verification_inputs.json',inp)
    print(json.dumps({'pv_cases':len(inp['pv']),'d1_cases':len(inp['d1']),'rs_cases':len(rs),'source_files':len(sources)}))
if __name__=='__main__':main()
