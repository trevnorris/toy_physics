"""Fresh annular pole isolation beyond the saved R=160 circular catalogs.

Only new seeds are searched. The full-kernel remainder is retained in every
Rouche and derivative bound. This pilot makes no global completeness claim.
"""
import json
import re
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
import sympy as sy
from path_a_stage1_a1_sharp_sector_kernel import SharpSector, padded
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi

mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
out={};journal=(D/'sharp_annular_pilot.raw.jsonl').open('x')
def txt(x):return mp.nstr(x,90)
def box(z):return {'real':[txt(lo(z.real)),txt(hi(z.real))],'imag':[txt(lo(z.imag)),txt(hi(z.imag))]}
def point(z):return {'real':txt(z.real),'imag':txt(z.imag)}
def emit(k,v):
    out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush()
    print(json.dumps({'key':k,'value':v}),flush=True)
def checkpoint():(D/'sharp_annular_pilot.json').write_text(json.dumps(out,indent=2)+'\n')
physical=json.loads((D/'sharp_family_threshold_refinement.json').read_text())
adjacent=json.loads((D/'sharp_adjacent_families.json').read_text())
known=json.loads((D/'sharp_circle_strip_origin_pop01.json').read_text())
old=known['catalog']
emit('scope',{'population':'Pop-S0_m0.01','domain':'Fresh upper-half-plane candidates beyond |z|=160; physical and both signed adjacent continuations.','coordinates':'Centers are comparison-function zeros, with separately recorded enclosures of actual full-kernel poles.','raw_stream':'sharp_annular_pilot.raw.jsonl','no_replay':'Existing catalog coordinates are reused only to exclude old neighborhoods before new searches.','global_census':False})
verification=json.loads((D/'sharp_sector_wolfram.json').read_text())
margin_values={k:str(sy.N(sy.sympify(re.sub(r'`+[0-9.]*','',v['margin']).replace('*^','e')),100)) for k,v in verification.items() if k.endswith('_raw')}
literal=[]
for stream in ['stdout','stderr']:
    literal.extend(line for line in (Path('_scratch/s11c/path_a_stage1_a1_sharp_sector_wolfram')/stream).read_text().splitlines() if '::' in line)
emit('independent_validation_raw',{'margins':margin_values,'kernel_messages':verification['kernel_messages'],'literal_lines':literal})
valid=str(verification['kernel_messages']['count'])=='0' and not literal and all(mp.mpf(v)>0 for v in margin_values.values()) and len(margin_values)==15
emit('independent_validation_assessment',{'strict_full_kernel_comparisons':valid})
checkpoint()
if not valid:raise ArithmeticError('Independent full-kernel check needs attention; no annular search launched.')
results=[]
for ch in ['FW','FR']:
    model=SharpSector('Pop-S0_m0.01',ch,32)
    base='R1_Pop-S0_m0.01_'+ch
    po=physical[base+'_operands'];ee=padded(po['E']);E=(lo(ee)+hi(ee))/2
    for sheet in [0,1,-1]:
        if sheet==0:
            degree=po['d'];dd=padded(po['D1'] if degree else po['D0']);DD=mp.mpc((lo(dd)+hi(dd))/2)
        else:
            ao=adjacent[base+'_operands'];degree=ao['d'];c=ao['D_coefficients'][degree]
            rr=padded(c['real']);ii=padded(c['imag']);DD=mp.mpc((lo(rr)+hi(rr))/2,sheet*(lo(ii)+hi(ii))/2)
        exponent=mp.mpf(F(po['e']).numerator)/F(po['e']).denominator
        q=degree-exponent
        for n in range(7,11):
            key=ch+'_sheet'+str(sheet)+'_n'+str(n)
            yn=8*mp.pi*n
            seed=mp.j*yn+4*q*mp.log(mp.j*yn)+4*mp.log(-DD/E)
            oldcoords=[]
            for row in old:
                if row.get('channel')!=ch or 'z' not in row:continue
                zs=mp.mpc(row['z']['real'],row['z']['imag']);rs=0 if row['sheet']=='physical' else 1
                if zs.imag<0:zs=zs.conjugate();rs=-rs
                if rs==sheet:oldcoords.append(zs)
            emit(key+'_seed_raw',{'seed':point(seed),'closest_old_distance':txt(min([abs(seed-z) for z in oldcoords],default=mp.inf))})
            if abs(seed)<=170 or any(abs(seed-z)<12 for z in oldcoords):
                emit(key+'_reuse_exclusion',{'search_launched':False,'reason':'Seed overlaps the already catalogued domain or an existing coordinate.'});continue
            try:
                center=mp.findroot(lambda z:model.reference(z,sheet),seed,
                                   solver='newton',tol=mp.mpf('1e-75'),maxsteps=100)
            except (ValueError,ZeroDivisionError) as e:
                emit(key+'_unresolved',{'reason':str(e)});checkpoint();continue
            emit(key+'_candidate_raw',{'comparison_center':point(center)})
            z=iv.mpc(iq(F(txt(center.real))),iq(F(txt(center.imag))))
            previous=[mp.mpc(row['comparison_center']['real'],row['comparison_center']['imag']) for row in results if row['channel']==ch and row['signed_sheet']==sheet]
            if lo(abs(z))<=160 or any(abs(center-zz)<mp.mpf('1e-12') for zz in oldcoords+previous):
                emit(key+'_candidate_reuse_exclusion',{'new_pole_record':False,'reason':'The fresh seed converged to the saved inner domain or an already recorded coordinate.'});checkpoint();continue
            if lo(z.imag)<=2 or hi(abs(z.real)/z.imag)>.45:
                emit(key+'_unresolved',{'reason':'Candidate lies outside the declared remainder sector.'});checkpoint();continue
            radiusD=iv.mpf(1);square=z+iv.mpc(iv.mpf([-1,1]),iv.mpf([-1,1]))
            ref_square=model.reference(square,sheet,True);M=iv.mpf(hi(abs(ref_square)))
            Eouter=iv.mpf(hi(model.remainder(square)[0]));h=iq(F(1,10**20))
            deriv=(model.reference(z+h,sheet,True)-model.reference(z-h,sheet,True))/(2*h)
            de=hi(M*h*h/(1-h*h));deriv+=iv.mpc(iv.mpf([-de,de]),iv.mpf([-de,de]))
            value=model.reference(z,sheet,True);accepted=False
            for exponent_r in [-24,-18,-12,-9,-6,-3,-1]:
                rr=iq(F(10)**exponent_r);rad=hi(rr);diskbox=z+iv.mpc(iv.mpf([-rad,rad]),iv.mpf([-rad,rad]));Enear=iv.mpf(hi(model.remainder(diskbox)[0]));tail=M*rr*rr/(1-rr)
                margin=abs(deriv)*rr-abs(value)-tail-Enear
                variation=M*((1-rr)**(-2)-1)+Eouter*(1-rr)**(-2)
                dv=hi(variation);dbox=deriv+iv.mpc(iv.mpf([-dv,dv]),iv.mpf([-dv,dv]))
                raw={'comparison_center':point(center),'radius':txt(rad),'reference_center':box(value),'reference_derivative':box(deriv),'Cauchy_reference_modulus':txt(hi(M)),'analytic_remainder_on_unit_disk':txt(hi(Eouter)),'reference_nonlinear_remainder':txt(hi(tail)),'full_kernel_remainder_on_root_disk':txt(hi(Enear)),'Rouche_margin':[txt(lo(margin)),txt(hi(margin))],'full_derivative_rectangle':box(dbox)}
                emit(key+'_r'+str(exponent_r)+'_raw',raw)
                good=lo(margin)>0 and lo(abs(dbox))>0 and lo(abs(diskbox))>160
                emit(key+'_r'+str(exponent_r)+'_assessment',{'one_simple_full_kernel_pole':bool(good)})
                if not good:continue
                omegas=[]
                for k in ['.01','.1','.5','1','2','5']:
                    w=(diskbox+iq(F(k)**2))**iq(F(1,2));omegas.append({'k_over_Lambda':k,'plus':box(w),'minus':box(-w),'plus_Im_sign':1,'minus_Im_sign':-1})
                result={'channel':ch,'signed_sheet':sheet,'asymptotic_seed_index':n,'comparison_center':point(center),'root_rectangle':box(diskbox),'residue_rectangle':box(1/dbox),'omega':omegas,'inside_old_R160':False,'certificate_key':key+'_r'+str(exponent_r)+'_raw'}
                emit(key+'_pole',result);results.append(result);accepted=True;break
            if not accepted:emit(key+'_unresolved',{'reason':'Displayed full-kernel Rouche or derivative bounds not strict.'})
            checkpoint()
emit('catalog',results)
emit('coverage',{'new_isolated_poles':len(results),'global_completeness':False,'existing_scientific_runs_replayed':0})
checkpoint();journal.close()
