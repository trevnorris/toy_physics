"""Isolate the previously uncomputed annulus through the first exterior contour.

Every new pole has a full-kernel Rouche disk, derivative/residue enclosure and
six frequency pairs. Previously computed inner and pilot poles are reused.
Count reconciliation is a measured output, never a root-search target.
"""
import argparse,json,re
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
import sympy as sy
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_sharp_sector_kernel import SharpSector,padded
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
def txt(x):return mp.nstr(x,90)
def box(z):
    result={}
    for key,v in [('real',z.real),('imag',z.imag)]:
        pad=mp.mpf('1e-80')*(1+max(abs(lo(v)),abs(hi(v))))
        result[key]=[txt(lo(v)-pad),txt(hi(v)+pad)]
    return result
def point(z):return {'real':txt(z.real),'imag':txt(z.imag)}
def rectangle(row):
    return iv.mpc(*[iv.mpf([iq(F(row[c][0])).a,iq(F(row[c][1])).b]) for c in ['real','imag']])
def center(row):
    if 'z' in row:return mp.mpc(row['z']['real'],row['z']['imag'])
    b=rectangle(row['root_rectangle']);return mp.mpc((lo(b.real)+hi(b.real))/2,(lo(b.imag)+hi(b.imag))/2)
def numeric(t):return mp.mpf(str(sy.N(sy.sympify(re.sub(r'`+[0-9.]*','',t).replace('*^','e'),rational=True),110)))
def main():
    p=argparse.ArgumentParser();p.add_argument('--population-index',type=int,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args();index=args.population_index
    name,_=populations()[index];out={};journal=args.output.with_suffix('.raw.jsonl').open('x')
    def emit(k,v):journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
    def record(k,v):out[k]=v;emit(k,v)
    def checkpoint():args.output.write_text(json.dumps(out,indent=2)+'\n')
    known_name='sharp_circle_strip_origin_pop01' if index==1 else 'sharp_circle_strip_pop%02d'%index if index in [3,5] else 'sharp_circle_catalog_pop%02d'%index
    known=json.loads((D/(known_name+'.json')).read_text());old=known['catalog'];outer=json.loads((D/f'sharp_outer_census_pop{index:02d}.json').read_text());inner=json.loads((D/f'sharp_keyhole_pop{index:02d}.json').read_text())
    physical=json.loads((D/'sharp_family_threshold_refinement.json').read_text());adjacent=json.loads((D/'sharp_adjacent_families.json').read_text());verification=json.loads((D/'sharp_annular_wolfram.json').read_text())
    literals=[]
    for stream in ['stdout','stderr']:
        literals += [line for line in (Path('_scratch/s11c/path_a_stage1_a1_sharp_annular_wolfram')/stream).read_text().splitlines() if '::' in line]
    margins=[];distances=[]
    for key,row in verification.items():
        if not key.endswith('_raw'):continue
        margins.append(numeric(row['disk_radius_minus_displacement']));distances += [numeric(v) for v in row['derivative_distance_outside_saved_box']+row['inverse_derivative_distance_outside_saved_residue_box']]
    record('independent_pilot_raw',{'message_object':verification['kernel_messages'],'literal_lines':literals,'disk_margins':list(map(txt,margins)),'component_distances':list(map(txt,distances))})
    valid=not literals and str(verification['kernel_messages']['count'])=='0' and len(margins)==24 and all(v>0 for v in margins) and all(v==0 for v in distances)
    record('independent_pilot_assessment',{'full_E1_checks_resolved':valid});checkpoint()
    if not valid:raise ArithmeticError('Independent annular point checks need attention.')
    record('scope',{'population':name,'population_index':index,'old_catalog':known_name+'.json','raw_stream':str(args.output.with_suffix('.raw.jsonl')),'domain':'Annulus outside |z|=160 through the first newly counted exterior contour for each channel/sheet. Extra candidates beyond that circle are retained with membership flags.','coordinate_meaning':'All centers are comparison-function roots. Full physical kernels are enclosed with nonzero remainder bounds; no pole is moved.','lower_half_plane':'Conjugate each physical upper pole on the physical sheet. Conjugate a signed sheet -1 upper pole to the lower bank of the +1 continuation, and conversely.','global_scope':'Finite-count reconciliation is separate from the previously saved analytic family exhaustion. This script does not assign a global verdict.'})
    results=[]
    if index==1:
        pilot=json.loads((D/'sharp_annular_pilot.json').read_text());results=[dict(r,reused_from='sharp_annular_pilot.json') for r in pilot['catalog']]
    record('reused_annular_pilot',results.copy());statuses=[];certs={};targets={};attempts=0
    for ch in ['FW','FR']:
        model=SharpSector(name,ch,32);base='R1_'+name+'_'+ch;po=physical[base+'_operands'];ee=padded(po['E']);E=(lo(ee)+hi(ee))/2
        for sheet in [0,1,-1]:
            label='physical' if sheet==0 else 'adjacent_plus1';prefix=ch+'_'+label
            if prefix+'_alias' in inner:record(ch+'_sheet'+str(sheet)+'_alias',inner[prefix+'_alias']);continue
            candidates=[]
            for key,row in outer.items():
                match=re.fullmatch(re.escape(prefix)+r'_R([0-9]+)_assessment',key)
                if match and row.get('finite_nonzero_H_zero_count') is not None:candidates.append((int(match.group(1)),row['finite_nonzero_H_zero_count']))
            if not candidates:record(prefix+'_unresolved',{'reason':'No completed exterior count exists.'});continue
            radius,count=min(candidates);targets[prefix]={'radius':radius,'count':count};nmax=int(mp.ceil(radius/(8*mp.pi)))+8
            if sheet==0:
                degree=po['d'];dd=padded(po['D1'] if degree else po['D0']);DD=mp.mpc((lo(dd)+hi(dd))/2)
            else:
                ao=adjacent[base+'_operands'];degree=ao['d'];c=ao['D_coefficients'][degree];rr=padded(c['real']);ii=padded(c['imag']);DD=mp.mpc((lo(rr)+hi(rr))/2,sheet*(lo(ii)+hi(ii))/2)
            exponent=mp.mpf(F(po['e']).numerator)/F(po['e']).denominator;power=degree-exponent;oldcoords=[]
            for row in old:
                if row.get('channel')!=ch:continue
                zs=center(row);rs=0 if row['sheet']=='physical' else 1
                if zs.imag<0:zs=zs.conjugate();rs=-rs
                if rs==sheet:oldcoords.append(zs)
            record(ch+'_sheet'+str(sheet)+'_domain',{'target_radius':radius,'enclosed_count':count,'seed_indices':[4,nmax],'seed_method':'One leading logarithmic fixed-point seed per integer; no count-directed extra seeds.'})
            for n in range(4,nmax+1):
                key=ch+'_sheet'+str(sheet)+'_n'+str(n);yn=8*mp.pi*n;seed=mp.j*yn+4*power*mp.log(mp.j*yn)+4*mp.log(-DD/E)
                existing=[mp.mpc(r['comparison_center']['real'],r['comparison_center']['imag']) for r in results if r['channel']==ch and r['signed_sheet']==sheet]
                distance=min([abs(seed-z) for z in oldcoords+existing],default=mp.inf)
                emit(key+'_seed_raw',{'seed':point(seed),'distance_to_preserved_centers':txt(distance)})
                if abs(seed)<150 or distance<12:
                    statuses.append({'key':key,'status':'preserved_neighborhood_excluded'});continue
                attempts+=1
                try:cp=mp.findroot(lambda z:model.reference(z,sheet),seed,solver='newton',tol=mp.mpf('1e-75'),maxsteps=100)
                except (ValueError,ZeroDivisionError) as e:statuses.append({'key':key,'status':'unresolved','reason':str(e)});emit(key+'_unresolved',statuses[-1]);continue
                emit(key+'_candidate_raw',{'center':point(cp)});z=iv.mpc(iq(F(txt(cp.real))),iq(F(txt(cp.imag))))
                separation=min([abs(cp-zz) for zz in oldcoords+existing],default=mp.inf)
                if lo(abs(z))<=160 or separation<mp.mpf('.3'):
                    statuses.append({'key':key,'status':'converged_to_preserved_domain'});continue
                if lo(z.imag)<=2 or hi(abs(z.real)/z.imag)>.45:
                    statuses.append({'key':key,'status':'unresolved','reason':'Outside declared remainder sector'});emit(key+'_unresolved',statuses[-1]);continue
                square=z+iv.mpc(iv.mpf([-1,1]),iv.mpf([-1,1]));M=iv.mpf(hi(abs(model.reference(square,sheet,True))));Eouter=iv.mpf(hi(model.remainder(square)[0]));h=iq(F(1,10**20))
                deriv=(model.reference(z+h,sheet,True)-model.reference(z-h,sheet,True))/(2*h);de=hi(M*h*h/(1-h*h));deriv+=iv.mpc(iv.mpf([-de,de]),iv.mpf([-de,de]));value=model.reference(z,sheet,True);accepted=False
                for er in [-24,-18,-12,-9,-6,-3,-1]:
                    rr=iq(F(10)**er);rad=hi(rr);disk=z+iv.mpc(iv.mpf([-rad,rad]),iv.mpf([-rad,rad]));Enear=iv.mpf(hi(model.remainder(disk)[0]));tail=M*rr*rr/(1-rr);margin=abs(deriv)*rr-abs(value)-tail-Enear;variation=M*((1-rr)**(-2)-1)+Eouter*(1-rr)**(-2);dv=hi(variation);dbox=deriv+iv.mpc(iv.mpf([-dv,dv]),iv.mpf([-dv,dv]))
                    raw={'comparison_center':point(cp),'radius':txt(rad),'reference_center':box(value),'reference_derivative':box(deriv),'Cauchy_reference_modulus':txt(hi(M)),'analytic_remainder_on_unit_disk':txt(hi(Eouter)),'reference_nonlinear_remainder':txt(hi(tail)),'full_kernel_remainder_on_root_disk':txt(hi(Enear)),'Rouche_margin':[txt(lo(margin)),txt(hi(margin))],'full_derivative_rectangle':box(dbox),'separation_from_previous_centers':txt(separation)}
                    rk=key+'_r'+str(er);emit(rk+'_raw',raw);good=lo(margin)>0 and lo(abs(dbox))>0 and lo(abs(disk))>160 and separation>2*rad
                    emit(rk+'_assessment',{'one_simple_full_kernel_pole':good})
                    if not good:continue
                    omega=[]
                    for k in ['.01','.1','.5','1','2','5']:
                        w=(disk+iq(F(k)**2))**iq(F(1,2));omega.append({'k_over_Lambda':k,'plus':box(w),'minus':box(-w),'plus_Im_sign':1,'minus_Im_sign':-1})
                    result={'channel':ch,'signed_sheet':sheet,'asymptotic_seed_index':n,'comparison_center':point(cp),'root_rectangle':box(disk),'residue_rectangle':box(1/dbox),'omega':omega,'inside_old_R160':False,'certificate_key':rk+'_raw','inside_target_circle':True if hi(abs(disk))<radius else False if lo(abs(disk))>radius else None}
                    certs[rk+'_raw']=raw;results.append(result);emit(key+'_pole',result);statuses.append({'key':key,'status':'certified'});accepted=True;break
                if not accepted:statuses.append({'key':key,'status':'unresolved','reason':'No strict full-kernel certificate'});emit(key+'_unresolved',statuses[-1])
                if attempts%25==0:out.update(catalog=results,certificates=certs,statuses=statuses,targets=targets);checkpoint()
    comparisons=[]
    for prefix,target in targets.items():
        ch,label=prefix.split('_',1);R=target['radius'];basecount=inner[prefix+'_R160_assessment']['finite_nonzero_H_zero_count'];oldextra=[];newcount=0;border=[]
        for j,row in enumerate(old):
            if row['channel']!=ch or row['sheet']!=label:continue
            z=rectangle(row['root_rectangle']) if 'root_rectangle' in row else iv.mpc(iq(F(str(center(row).real))),iq(F(str(center(row).imag))))
            if lo(abs(z))>160 and hi(abs(z))<R:oldextra.append(j)
        for j,row in enumerate(results):
            if row['channel']!=ch or ((row['signed_sheet']==0)!=(label=='physical')):continue
            z=rectangle(row['root_rectangle']);weight=2 if label=='physical' else 1
            if hi(abs(z))<R:newcount+=weight
            elif lo(abs(z))<=R:border.append(j)
        raw={'radius':R,'inner_count':basecount,'preserved_annular_records':oldextra,'new_reflected_oriented_count':newcount,'count_from_certified_catalog':basecount+len(oldextra)+newcount,'argument_principle_count':target['count'],'boundary_memberships_unresolved':border}
        record(prefix+'_reconciliation_raw',raw);match=not border and raw['count_from_certified_catalog']==target['count'];record(prefix+'_reconciliation',{'finite_count_fully_accounted_for':match});comparisons.append(match)
    out.update(catalog=results,certificates=certs,statuses=statuses,targets=targets)
    record('coverage',{'new_search_attempts':attempts,'retained_upper_oriented_poles':len(results),'new_certified_poles':len(certs),'unresolved_attempts':sum(r['status']=='unresolved' for r in statuses),'target_contours':len(comparisons),'all_first_exterior_counts_reconciled':all(comparisons) and bool(comparisons),'global_family_matching_complete':False,'original_jobs_replayed':0});checkpoint();journal.close()
if __name__=='__main__':main()
