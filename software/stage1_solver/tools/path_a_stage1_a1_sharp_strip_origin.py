"""Resolve remaining small-origin poles using the adjacent-sheet leading singularity."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_sharp_series_jet import SharpSeries
from path_a_stage1_a1_sharp_keyhole import SharpBank
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi

def main():
    p=argparse.ArgumentParser();p.add_argument('--catalog',type=Path,required=True);p.add_argument('--census',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;prior=json.loads(a.catalog.read_text());census=json.loads(a.census.read_text());pop=prior['scope']['population'];model=SharpSeries(dict(populations())[pop]);catalog=list(prior['catalog']);out={}
    def text(x):return mp.nstr(x,90)
    def enc(z):return {'real':text(mp.re(z)),'imag':text(mp.im(z))}
    def box(z):return {'real':[text(lo(z.real)),text(hi(z.real))],'imag':[text(lo(z.imag)),text(hi(z.imag))]}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def omega(z):
        result=[]
        for k in ['.01','.1','.5','1','2','5']:
            w=(z+iq(F(k))**2)**iq(F(1,2));result.append({'k_over_Lambda':k,'plus':box(w),'minus':box(-w),'plus_Im_sign':1 if lo(w.imag)>0 else -1 if hi(w.imag)<0 else 0 if lo(w.imag)==hi(w.imag)==0 else None})
        return result
    emit('scope',{'population':pop,'reuse':str(a.catalog),'census':str(a.census),'new_domain':'Only poles missing from the circular census in |Im z|<=.001; analytic physical subthreshold intervals included.','completed_searches_replayed':False});emit('reused_catalog',catalog)
    for ch,channel in enumerate(['FW','FR']):
        for adjacent,sheet in [(0,'physical'),(1,'adjacent_plus1')]:
            prefix=channel+'_'+sheet;assessment=prior.get(prefix+'_R160_assessment')
            if not assessment or assessment.get('all_counted_roots_accounted_for'):continue
            missing=census[prefix+'_R160_assessment']['finite_nonzero_H_zero_count']-sum(row['channel']==channel and row['sheet']==sheet for row in catalog);added=0
            if not adjacent and model.mass:
                bank=SharpBank(model,ch,0);gap=4*model.mass;left=gap/F(10**8);right=gap*(1-F(1,10**8));emit(prefix+'_subthreshold_endpoint_operands',{'left':str(left),'right':str(right),'H_left':box(bank.full(left,left,1)),'H_right':box(bank.full(right,right,1))});found=bank.bank_pole(left,right,1)
                if found is None:
                    nodes=[left]+[gap*F(j,64) for j in range(1,64)]+[right]
                    for l0,r0 in zip(nodes[:-1],nodes[1:]):
                        found=bank.bank_pole(l0,r0,1)
                        if found is not None:break
                if found is not None:
                    row,margin=found;emit(prefix+'_subthreshold_pole_raw',row);valid=lo(margin)>0;emit(prefix+'_subthreshold_pole_assessment',{'isolated':valid})
                    if valid:
                        l,r=map(F,row['real_z_bracket']);center=(l+r)/2;delta=(r-l)/2;dl,du=map(F,row['H_prime_at_center']);pad=F(1,10**38)*(1+max(abs(dl),abs(du)));B=F(row['H_second_modulus_upper']);B+=F(1,10**38)*(1+abs(B));der=iv.mpf([iq(dl-pad-B*delta).a,iq(du+pad+B*delta).b]);zbox=iv.mpc(iv.mpf([iq(l).a,iq(r).b]),0);record={'channel':channel,'sheet':sheet,'bank':1,'location':'positive_real_subthreshold','z':enc(mp.mpf(center.numerator)/center.denominator),'root_rectangle':box(zbox),'residue_rectangle':box(1/(zbox*der)),'omega':omega(zbox),'certificate':row};catalog.append(record);added+=1;emit(prefix+'_new_real_pole',record)
            oldz=[mp.mpc(row['z']['real'],row['z']['imag']) for row in catalog if row['channel']==channel and row['sheet']==sheet];scale=mp.mpf(model.mass.numerator)/model.mass.denominator if model.mass else mp.mpf('.01');failures=0
            def derivative(z):return mp.diff(lambda v:model.H(v,ch,adjacent),z)
            coefficient=2*mp.pi*(1 if ch==0 else 6)*mp.mpf(model.poly[ch][2].numerator)/model.poly[ch][2].denominator/5*(4*scale)**mp.mpf('2.5');constant=(lo(model.A/2 if ch==0 else -model.A)+hi(model.A/2 if ch==0 else -model.A))/2;leading_scale=abs(coefficient/constant)**(mp.mpf(2)/3)
            emit(prefix+'_leading_seed_operands',{'monodromy_highest_beta_coefficient':text(coefficient),'constant':text(constant),'scale':text(leading_scale)})
            seeds=[leading_scale*mp.exp(2j*mp.pi*j/24) for j in range(1,24)]+[scale*mp.mpc(x,sign*mp.mpf(y)) for sign in [1,-1] for y in ['.0001','.001','.01','.1','.3','1','3','10'] for x in ['-.01','-.1','-1','-3','-10','.01','.1','1','2','3','4','5','10','30']]
            for seed in seeds:
                if added>=missing:break
                try:
                    z=mp.findroot(lambda v:model.H(v,ch,adjacent),seed,df=derivative,solver='newton',tol=mp.mpf('1e-80'),maxsteps=160)
                    z=mp.findroot(lambda z:model.H(z,ch,adjacent),z,df=derivative,solver='newton',tol=mp.mpf('1e-85'),maxsteps=100)
                except (ValueError,ZeroDivisionError):failures+=1;continue
                if not(0<abs(z.imag)<=mp.mpf('.001') and abs(z)<160) or any(abs(z-v)<mp.mpf('1e-18') for v in oldz):continue
                key=prefix+'_candidate'+str(added);emit(key+'_point',{'z':enc(z)});center=iv.mpc(iq(F(text(z.real))),iq(F(text(z.imag))));D=iq(F(text(min(mp.mpf('.01'),abs(z.imag)/4,abs(z)/4,abs(z-4*scale)/4))));square=center+iv.mpc(iv.mpf([-hi(D),hi(D)]),iv.mpf([-hi(D),hi(D)]));M=iv.mpf(hi(abs(model.H(square,ch,adjacent,True))));h=iq(F(1,10**30));value=model.H(center,ch,adjacent,True);der=(model.H(center+h,ch,adjacent,True)-model.H(center-h,ch,adjacent,True))/(2*h);de=hi(M*h*h/(D**3*(1-(h/D)**2)));der+=iv.mpc(iv.mpf([-de,de]),iv.mpf([-de,de]));radius=iq(F(1,10**22));margin=abs(der)*radius-abs(value)-M*(radius/D)**2/(1-radius/D);variation=hi(M/D*((1-radius/D)**(-2)-1));dbox=der+iv.mpc(iv.mpf([-variation,variation]),iv.mpf([-variation,variation]));zbox=center+iv.mpc(iv.mpf([-hi(radius),hi(radius)]),iv.mpf([-hi(radius),hi(radius)]));raw={'z':enc(z),'radius':text(hi(radius)),'analytic_radius':text(lo(D)),'H':box(value),'Hprime':box(der),'Cauchy_modulus_upper':text(hi(M)),'strict_Rouche_margin':[text(lo(margin)),text(hi(margin))]};emit(key+'_raw',raw);valid=lo(margin)>0;emit(key+'_assessment',{'one_simple_zero':valid})
                if not valid:raise ArithmeticError('New strip candidate needs a sharper enclosure; raw operands preserved.')
                record={'channel':channel,'sheet':sheet,'half_plane':int(mp.sign(z.imag)),'location':'new_nonreal_axis_strip','z':enc(z),'residue':enc(1/(z*derivative(z))),'root_rectangle':box(zbox),'residue_rectangle':box(1/(zbox*dbox)),'omega':omega(zbox),'certificate':raw};catalog.append(record);oldz.append(z);added+=1;emit(key+'_certified',record)
            emit(prefix+'_new_isolation_summary',{'saved_missing_count':missing,'newly_isolated':added,'failed_seeds':failures})
    emit('catalog',catalog);checks=[]
    for ch in ['FW','FR']:
        for sheet in ['physical','adjacent_plus1']:
            key=ch+'_'+sheet
            if key+'_alias' in census:emit(key+'_alias',census[key+'_alias']);continue
            for R in [40,80,160]:
                inside=[];ambiguous=[]
                for i,row in enumerate(catalog):
                    if row['channel']!=ch or row['sheet']!=sheet:continue
                    values=[list(map(F,row['root_rectangle'][part])) for part in ['real','imag']];pad=F(1,10**75)*(1+max(abs(v) for part in values for v in part));z=iv.mpc(iv.mpf([iq(values[0][0]-pad).a,iq(values[0][1]+pad).b]),iv.mpf([iq(values[1][0]-pad).a,iq(values[1][1]+pad).b]));rad=abs(z)
                    if hi(rad)<R:inside.append(i)
                    elif lo(rad)<=R:ambiguous.append(i)
                expected=census[key+'_R'+str(R)+'_assessment']['finite_nonzero_H_zero_count'];emit(key+'_R'+str(R)+'_raw',{'saved_count':expected,'isolated':len(inside),'inside_catalog_indices':inside,'ambiguous':ambiguous});valid=not ambiguous and len(inside)==expected;checks.append(valid);emit(key+'_R'+str(R)+'_assessment',{'all_counted_roots_accounted_for':valid})
    emit('coverage',{'finite_circular_counts_reconciled':all(checks),'root_records':len(catalog),'global_exterior_complete':False,'completed_searches_replayed':False})

if __name__=='__main__':main()
