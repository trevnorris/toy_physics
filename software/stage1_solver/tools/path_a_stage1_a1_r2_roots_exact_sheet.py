#!/usr/bin/env python3
"""Locate the zeros whose numbers were independently counted by contours.

Coordinates are emitted before count reconciliation. A successful seed is
never used as a completeness argument; the independent census is retained.
"""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import MetricKernel,populations
from path_a_stage1_a1_r2_boundary import BoundaryKernel
from path_a_stage1_a1_r2_sheet_kernel import SheetKernel


def main():
    p=argparse.ArgumentParser();p.add_argument('--outer',type=Path,required=True);p.add_argument('--axis',type=Path,required=True);p.add_argument('--census',type=Path,action='append',required=True);p.add_argument('--regulator',required=True);p.add_argument('--population',required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=80;out={}
    outer=json.loads(a.outer.read_text());axis=json.loads(a.axis.read_text());census={}
    for path in a.census:census.update(json.loads(path.read_text()))
    species=dict(populations())[a.population];model=MetricKernel(a.regulator,species);bank=BoundaryKernel(a.regulator,species);exact_sheet=SheetKernel(a.regulator,species)
    def enc(z):return {'real':mp.nstr(mp.re(z),70),'imag':mp.nstr(mp.im(z),70)}
    def rat(x):v=F(x);return mp.mpf(v.numerator)/v.denominator
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('scope',{'regulator':a.regulator,'population':a.population,'working_dps':80,'census_inputs':[str(p) for p in a.census],'sheet_label':'Physical, or explicitly oriented +1 threshold-prefix monodromy with analytic bank extensions recorded at boundary poles. The opposite orientation is the complex conjugate chart, not silently identified with this one.','coordinate_accuracy':'High-precision root estimates and residuals; independent contour counts provide the count target. Local complex-disk certificates are a separate assessment.'})
    prior=[];attempts=0
    def describe(z,ch,crossed,derivative,location='interior'):
        residue=1/derivative;omega={k:{'plus':enc(mp.sqrt(mp.mpf(k)**2+z)),'minus':enc(-mp.sqrt(mp.mpf(k)**2+z)),'plus_Im_sign':int(mp.sign(mp.im(mp.sqrt(mp.mpf(k)**2+z))))} for k in ['0.01','0.1','0.5','1','2','5']}
        if crossed is not None:kind='oriented adjacent-sheet pole; growth classification is not transferred to the physical retarded function'
        elif abs(mp.im(z))<mp.mpf('1e-45') and mp.re(z)<0:kind='real tachyon'
        elif abs(mp.im(z))<mp.mpf('1e-45') and mp.re(z)>0:kind='real negative-residue pole' if mp.re(residue)<0 else 'real positive-residue pole'
        else:kind='physical-sheet complex pole; one omega sign has positive imaginary part'
        return {'z_over_Lambda2':enc(z),'residue_times_hLambda2':enc(residue),'channel':'spin2' if ch==0 else 'spin0','location':location,'classification':kind,'omega_over_cLambda':omega,'opposite_monodromy_orientation':None if crossed is None else {'z_over_Lambda2':enc(mp.conj(z)),'residue_times_hLambda2':enc(mp.conj(residue))}}
    for channel,ch in [('FW',0),('FR',1)]:
        for crossed in [None,*bank.thresholds]:
            sheet='physical' if crossed is None else 'across_through_m2_'+str(crossed);key=a.regulator+'_'+a.population+'_'+channel+'_'+sheet;record=outer[key]
            if key in census and 'identical_to' in census[key]:emit(key,{'identical_to':census[key]['identical_to']});continue
            assessment=census.get(key+'_assessment')
            if assessment is None:continue
            target=assessment['unique_integer_enclosed'];origin_order=0
            if crossed is None and model.A==0 and bank.first_cut(ch,None)>0:
                origin_order=1 if ch==0 or all(mass=='0' for _,_,mass,_ in species) else 2
            if target is not None:target-=origin_order
            emit(key+'_operands',{'census_assessment':assessment,'nonzero_zero_count_target':target,'H_origin_order_subtracted':origin_order,'exterior_radius':record['exterior_certificate']['R']})
            if target is None:continue
            R=mp.mpf(record['exterior_certificate']['R']);found=[];descriptions=[];failures=0
            # The exact zero at z=0 is treated outside this nonzero-root search.
            def kernel(z):return exact_sheet.K(z,crossed)[ch]
            def H(z):
                if z==0:return mp.inf
                value=kernel(z)/z
                value=value/z**origin_order if origin_order else value
                return value/mp.fprod(z-other for other in found)
            def add(z,location='interior',polebank=None):
                nonlocal failures
                if abs(z)<mp.mpf('1e-35') or abs(z)>=R or not (mp.isfinite(mp.re(z)) and mp.isfinite(mp.im(z))):return False
                if any(abs(z-other)<mp.mpf('1e-30')*(1+abs(z)) for other in found):return False
                if polebank is None:
                    value=kernel(z);derivative=mp.diff(kernel,z)
                else:
                    pieces=bank.banks(mp.re(z),crossed)[ch];index=0 if polebank==1 else 2;value=z*pieces[index];derivative=pieces[index]+z*pieces[index+1]
                if derivative==0:return False
                row=describe(z,ch,crossed,derivative,location);row['kernel_residual_over_hLambda4']=enc(value);row['Newton_displacement']=enc(value/derivative)
                emit(key+'_candidate_'+str(len(found)),row)
                if abs(value/derivative)>mp.mpf('1e-40')*(1+abs(z)):return False
                found.append(z);descriptions.append(row);prior.append(z);return True
            for ckey,entry in census.items():
                if ckey.startswith(key+'_bank') and isinstance(entry,dict) and entry.get('isolated'):
                    pole=entry['candidate'];left,right=map(rat,pole['real_z_bracket']);pb=pole['bank'];index=0 if pb==1 else 2
                    z=mp.findroot(lambda s:mp.re(bank.banks(s,crossed)[ch][index]),(left,right),tol=mp.mpf('1e-65'),maxsteps=100)
                    add(z,'isolated real bank pole',pb)
            axis_roots=axis[a.regulator+'_'+a.population+'_roots']['sign_crossing_roots']
            seeds=[mp.mpf(row['z_over_Lambda2']) for row in axis_roots if row['channel']==('spin2' if ch==0 else 'spin0')]
            if crossed is None:
                gap=bank.first_cut(ch,None)
                if gap>0:seeds.extend(gap*mp.mpf(v) for v in ['.01','.1','.5','.9'])
            seeds.extend(prior[-100:]);seeds.extend(mp.mpf(x)+1j*mp.mpf(y) for x in ['.1','1','3','6','9','12','14','18','24','30','-1','-10'] for y in ['.01','-.01','.3','-.3','1','-1'])
            radii=[mp.mpf(v) for v in ['.000001','.0001','.001','.01','.03','.1','.3','1','3','10','30','100','300','1000','3000','10000','100000']]
            radii.append(R/2)
            seeds.extend(radius*mp.exp(1j*mp.pi*mp.mpf(angle)/6) for radius in radii if radius<R for angle in [3,-3,2,-2,4,-4,1,-1,5,-5,6])
            used=0
            for seed in seeds:
                if len(found)>=target:break
                used+=1;attempts+=1
                try:
                    step=mp.mpc('.0001','.0002')*(1+abs(seed));z=mp.findroot(H,(seed,seed+step),tol=mp.mpf('1e-55'),maxsteps=100)
                    if add(z) and crossed is None and abs(mp.im(z))>mp.mpf('1e-40'):add(mp.conj(z))
                except (ValueError,ZeroDivisionError,OverflowError):failures+=1
            emit(key+'_catalog',{'target_count':target,'located_count':len(found),'root_records':descriptions,'seeds_used':used,'nonconvergent_seeds':failures,'count_matches':len(found)==target,'exact_multiple_or_branchpoint_zero_search':'No such zero is asserted by this locator; any unmatched count remains open.'})
    emit('coverage',{'total_seed_attempts':attempts,'unmatched_catalogs':[key for key,value in out.items() if key.endswith('_catalog') and not value['count_matches']]})


if __name__=='__main__':main()
