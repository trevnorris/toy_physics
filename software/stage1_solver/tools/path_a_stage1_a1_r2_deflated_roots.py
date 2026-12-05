#!/usr/bin/env python3
"""Additional root isolation for explicitly unmatched saved count targets."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import MetricKernel,populations
from path_a_stage1_a1_r2_boundary import BoundaryKernel


def main():
    p=argparse.ArgumentParser();p.add_argument('--catalog',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();old=json.loads(a.catalog.read_text());mp.mp.dps=90;out={};reg=old['scope']['regulator'];pop=old['scope']['population'];species=dict(populations())[pop];model=MetricKernel(reg,species);bank=BoundaryKernel(reg,species)
    def enc(z):return {'real':mp.nstr(mp.re(z),80),'imag':mp.nstr(mp.im(z),80)}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('scope',{'source':str(a.catalog),'method':'Deflate only the previously located zeros, then use new seeds for the unmatched contour target. No complete root search is replayed.'})
    for key in old['coverage']['unmatched_catalogs']:
        saved=old[key];prefix=key[:-len('_catalog')];ch=0 if '_FW_' in prefix else 1;crossed=None if prefix.endswith('_physical') else F(prefix.split('_across_through_m2_')[1]);mapping=bank.sheet_map(model,crossed);roots=[mp.mpc(r['z_over_Lambda2']['real'],r['z_over_Lambda2']['imag']) for r in saved['root_records']];found=[]
        def kernel(z):return model.lorentzian(z,mapping)[ch]
        def deflated(z):return kernel(z)/(z*mp.fprod(z-root for root in roots))
        R=mp.mpf(old[prefix+'_operands']['exterior_radius']);seeds=[]
        for sign in [1,-1]:
            for x in [mp.mpf(v) for v in ['-30','-10','-3','-.3','0','.1','.3','1','2','3','4','6','8','10','12','16','20','24','30','40','50']]:
                for y in ['.000001','.001','.03','.1','.3','1','3','10']:seeds.append(x+sign*1j*mp.mpf(y))
        attempts=0;failures=0
        for seed in seeds:
            if len(roots)>=saved['target_count']:break
            attempts+=1
            try:
                z=mp.findroot(deflated,(seed,seed+mp.mpc('.01','.01')),tol=mp.mpf('1e-65'),maxsteps=150)
                if abs(z)<mp.mpf('1e-35') or abs(z)>R or any(abs(z-r)<mp.mpf('1e-35')*(1+abs(z)) for r in roots):continue
                value=kernel(z);derivative=mp.diff(kernel,z);row={'z_over_Lambda2':enc(z),'residue_times_hLambda2':enc(1/derivative),'kernel_residual':enc(value),'Newton_displacement':enc(value/derivative),'omega_over_cLambda':{k:enc(mp.sqrt(mp.mpf(k)**2+z)) for k in ['.01','.1','.5','1','2','5']}}
                emit(prefix+'_additional_candidate_'+str(len(found)),row)
                if abs(value/derivative)<mp.mpf('1e-50')*(1+abs(z)):roots.append(z);found.append(row)
            except (ValueError,ZeroDivisionError,OverflowError):failures+=1
        emit(prefix+'_refinement',{'target':saved['target_count'],'previously_found':saved['located_count'],'additional_roots':found,'total_located':len(roots),'seeds_used':attempts,'nonconvergent_seeds':failures,'count_matches':len(roots)==saved['target_count']})


if __name__=='__main__':main()
