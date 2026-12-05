"""Combine saved nonreal roots, new bank poles and saved Euclidean roots.

No completed root search or contour is repeated. Circular count reconciliation
explicitly reports any additional roots that still require isolation.
"""
import argparse,json,re
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_sharp_series_jet import SharpSeries
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi

def main():
    p=argparse.ArgumentParser();p.add_argument('--keyhole',type=Path,required=True);p.add_argument('--roots',type=Path,required=True);p.add_argument('--axis',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;census=json.loads(a.keyhole.read_text());old=json.loads(a.roots.read_text());axis=json.loads(a.axis.read_text());pop=census['scope']['population'];model=SharpSeries(dict(populations())[pop]);out={};catalog=[]
    def text(x):return mp.nstr(x,85)
    def box(z):return {'real':[text(lo(z.real)),text(hi(z.real))],'imag':[text(lo(z.imag)),text(hi(z.imag))]}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def omega(zbox):
        ans=[]
        for k in ['.01','.1','.5','1','2','5']:
            w=(zbox+iq(F(k))**2)**iq(F(1,2));ans.append({'k_over_Lambda':k,'plus':box(w),'minus':box(-w),'plus_Im_sign':1 if lo(w.imag)>0 else -1 if hi(w.imag)<0 else 0 if lo(w.imag)==hi(w.imag)==0 else None})
        return ans
    emit('scope',{'population':pop,'keyhole':str(a.keyhole),'nonreal_roots':str(a.roots),'Euclidean_roots':str(a.axis),'domain':'Physical and oriented +1 adjacent circular keyholes R=40,80,160, including their explicit analytic bank-pole detours. The unbounded exterior remains separate.','reuse':'Saved coordinates and their certificates are retained. Only newly included real-axis residue/omega enclosures and circular membership are evaluated.'})
    for key,row in old.items():
        match=re.fullmatch(r'(FW|FR)_(physical|adjacent_plus1)_bank(-?1)_root(\d+)',key)
        if not match:continue
        channel,sheet,bank,index=match.groups();raw=old[key[:key.rfind('_root')]+'_candidate'+index+'_raw'];copy=dict(row,channel=channel,source=str(a.roots),source_key=key,root_rectangle=raw['root_rectangle'],residue_rectangle=raw['residue_rectangle'],location='nonreal');catalog.append(copy)
    emit('reused_nonreal_roots',catalog)
    for key,row in census.items():
        match=re.fullmatch(r'(FW|FR)_(physical|adjacent_plus1)_R160_bank(-?1)_pole_\d+',key)
        if not match:continue
        channel,sheet,bank=match.groups();v=row['candidate'];left,right=map(F,v['real_z_bracket']);center=(left+right)/2;delta=(right-left)/2
        dl,du=map(F,v['H_prime_at_center']);pad=F(1,10**38)*(1+max(abs(dl),abs(du)));B=F(v['H_second_modulus_upper']);B+=F(1,10**38)*(1+abs(B));der=iv.mpf([iq(dl-pad-B*delta).a,iq(du+pad+B*delta).b]);zbox=iv.mpc(iv.mpf([iq(left).a,iq(right).b]),0);res=1/(zbox*der)
        record={'channel':channel,'sheet':sheet,'bank':int(bank),'location':'positive_real_bank','z':{'real':text((mp.mpf(left.numerator)/left.denominator+mp.mpf(right.numerator)/right.denominator)/2),'imag':'0'},'root_rectangle':box(zbox),'residue_rectangle':box(res),'omega':omega(zbox),'source':str(a.keyhole),'source_key':key,'derivative_enclosure':box(iv.mpc(der)),'saved_bank_Rouche_margin':v['Rouche_margin']};emit('bank_pole_'+str(len(catalog)),record);catalog.append(record)
    realrows=axis['R1_'+pop+'_roots']['sign_crossing_roots']
    for index,row in enumerate(realrows):
        q=F(row['Q2_over_Lambda2'])
        if q>=160:continue
        ch=0 if row['channel']=='spin2' else 1;z=-iq(q);D=iq(min(F(1,100),q/4));square=iv.mpc(z+iv.mpf([-hi(D),hi(D)]),iv.mpf([-hi(D),hi(D)]));M=iv.mpf(hi(abs(model.H(square,ch,0,True))));h=iq(F(1,10**28));value=model.H(z,ch,0,True);der=(model.H(z+h,ch,0,True)-model.H(z-h,ch,0,True))/(2*h);de=hi(M*h*h/(D**3*(1-(h/D)**2)));der+=iv.mpc(iv.mpf([-de,de]),iv.mpf([-de,de]));r=iq(F(1,10**20));margin=abs(der)*r-abs(value)-M*(r/D)**2/(1-r/D);variation=hi(M/D*((1-r/D)**(-2)-1));droot=der+iv.mpc(iv.mpf([-variation,variation]),iv.mpf([-variation,variation]));zbox=iv.mpc(z+iv.mpf([-hi(r),hi(r)]),iv.mpf(0));res=1/(zbox*droot)
        raw={'channel':['FW','FR'][ch],'reused_coordinate':row['z_over_Lambda2'],'radius':text(hi(r)),'H':box(value),'Hprime':box(der),'Cauchy_modulus_upper':text(hi(M)),'strict_Rouche_margin':[text(lo(margin)),text(hi(margin))]};emit('Euclidean_'+str(index)+'_raw',raw)
        valid=lo(margin)>0;emit('Euclidean_'+str(index)+'_assessment',{'one_simple_real_zero':valid})
        if not valid:continue
        record={'channel':['FW','FR'][ch],'sheet':'physical','location':'negative_real_Euclidean','z':{'real':row['z_over_Lambda2'],'imag':'0'},'root_rectangle':box(zbox),'residue_rectangle':box(res),'omega':omega(zbox),'source':str(a.axis),'source_index':index,'real_root_reason':'Reality and a unique zero in a disk symmetric about the real axis force the zero to be real.'};catalog.append(record)
    emit('catalog',catalog);comparisons=[]
    for channel in ['FW','FR']:
        for sheet in ['physical','adjacent_plus1']:
            prefix=channel+'_'+sheet
            if prefix+'_alias' in census:emit(prefix+'_alias',census[prefix+'_alias']);continue
            for R in [40,80,160]:
                rows=[v for v in catalog if v['channel']==channel and v['sheet']==sheet];inside=[];ambiguous=[]
                for index,row in enumerate(rows):
                    pairs=[list(map(F,row['root_rectangle'][part])) for part in ['real','imag']];pad=F(1,10**75)*(1+max(abs(x) for pair in pairs for x in pair));rebox=iv.mpf([iq(pairs[0][0]-pad).a,iq(pairs[0][1]+pad).b]);imbox=iv.mpf([iq(pairs[1][0]-pad).a,iq(pairs[1][1]+pad).b]);radius=abs(iv.mpc(rebox,imbox))
                    if hi(radius)<R:inside.append(index)
                    elif lo(radius)<=R:ambiguous.append(index)
                expected=census[prefix+'_R'+str(R)+'_assessment']['finite_nonzero_H_zero_count'];emit(prefix+'_R'+str(R)+'_operands',{'saved_winding_count':expected,'isolated_roots_inside':len(inside),'membership_ambiguous':ambiguous,'inside_catalog_rows':inside})
                valid=not ambiguous and len(inside)==expected;comparisons.append(valid);emit(prefix+'_R'+str(R)+'_assessment',{'all_counted_roots_accounted_for':valid,'unisolated_count':None if expected is None else expected-len(inside)})
    emit('coverage',{'finite_circular_counts_reconciled':all(comparisons),'root_records':len(catalog),'global_exterior_complete':False,'original_root_searches_replayed':0})

if __name__=='__main__':main()
