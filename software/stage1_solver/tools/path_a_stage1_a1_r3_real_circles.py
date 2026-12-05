"""Full-circle continuum certification of only unresolved real-pole seeds.

Reuse the comparison centers and wide-domain uncertainty operands already
computed. No previous Newton search or successful certificate is replayed.
"""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
from path_a_stage1_a1_r3_smooth_enclosed_logtail import EnclosedTower,point,symmetric,upper

def main():
    p=argparse.ArgumentParser();p.add_argument('--brackets',type=Path,required=True);p.add_argument('--prior',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;prior=json.loads(a.prior.read_text());data=json.loads(a.brackets.read_text());out={}
    def text(x):return mp.nstr(x,85)
    def box(z):return {'real':[text(lo(z.real)),text(hi(z.real))],'imag':[text(lo(z.imag)),text(hi(z.imag))]}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def scalar(s,up=False):
        x=iq(F(s));pad=iq(F(1,10**75))*(1+abs(x));return upper(x+pad) if up else iv.mpf(lo(x-pad))
    def readbox(row):
        parts=[]
        for name in ['real','imag']:
            l,r=row[name];parts.append(iv.mpf([scalar(l).a,scalar(r,True).b]))
        return iv.mpc(*parts)
    emit('scope',dict(prior['scope'],prior=str(a.prior),method='Full-circle comparison winding and uniform continuum Rouche inequality; only earlier unresolved local seeds are evaluated.'))
    reused={k:v for k,v in prior.items() if k.endswith('_certified')};emit('reused_certificates',reused);certified=[];unresolved=[]
    for tag in prior['coverage']['unresolved_seeds']:
        prefix=tag.rsplit('_root',1)[0];pop,channel=prefix.rsplit('_',1);ch=['FW','FR'].index(channel);model=EnclosedTower(data,prior['scope']['mesh'],dict(populations())[pop],ch)
        operands=prior.get(tag+'_uniform_operands')
        if operands is None:unresolved.append(tag);emit(tag+'_unresolved',prior.get(tag+'_unresolved'));continue
        center=point(mp.mpf(prior[tag+'_comparison_candidate']['z']['real']));D=scalar(operands['analytic_radius']);error=scalar(operands['full_H_uncertainty'],True);B=scalar(operands['comparison_second_derivative_upper'],True);M=scalar(operands['comparison_Cauchy_modulus_upper'],True);H0=readbox(operands['H_center']);der=readbox(operands['Hprime_center']);h=iq(F(1,10**25));small=iq(F(1,10**20));smallmargin=abs(der)*small-abs(H0)-B*small**2/2
        emit(tag+'_reused_padded_operands',{'center':box(center),'wide_radius':text(lo(D)),'uniform_continuum_error':text(hi(error)),'comparison_small_root_margin':[text(lo(smallmargin)),text(hi(smallmargin))]})
        success=False
        for factor in [2,3,4,6]:
            desired=mp.mpf(factor)*hi(error)/lo(abs(der));rad=iq(F(text(desired)));localD=D-rad
            emit(tag+'_radius_'+str(factor)+'_operand',{'radius':text(hi(rad)),'remaining_analytic_radius':text(lo(localD))})
            if hi(rad)>=lo(D)*mp.mpf('.8'):continue
            cache={};phase=iv.mpf(0);minimum=None;pieces=[];failed=False
            def circle(frac):
                theta=2*iv.pi*iq(frac);return center+rad*iv.mpc(iv.cos(theta),iv.sin(theta))
            def endpoint(frac):
                if frac not in cache:cache[frac]=model.H(circle(frac))
                return cache[frac]
            stack=[(F(j,16),F(j+1,16),0) for j in reversed(range(16))]
            while stack:
                left,right,depth=stack.pop();mid=(left+right)/2;cp=circle(mid);value=endpoint(mid)
                if hi(abs(value))<=lo(error):failed=True;emit(tag+'_radius_'+str(factor)+'_unresolved_point',{'turn':str(mid),'comparison_H':box(value)});break
                slope=(model.H(cp+h)-model.H(cp-h))/(2*h);slope+=symmetric(upper(M*h*h/(localD**3*(1-(h/localD)**2))))
                theta=iv.mpf([(2*iv.pi*iq(left)).a,(2*iv.pi*iq(right)).b]);delta=center+rad*iv.mpc(iv.cos(theta),iv.sin(theta))-cp;image=value+slope*delta+symmetric(upper(B*abs(delta)**2/2));lower=lo(abs(image))
                if lower>hi(error):
                    lv,rv=endpoint(left),endpoint(right);product=rv*iv.mpc(lv.real,-lv.imag);change=iv.atan2(product.imag,product.real)
                    if hi(change)-lo(change)<mp.mpf('1e-30'):
                        phase+=change;minimum=lower if minimum is None else min(minimum,lower);pieces.append({'left':str(left),'right':str(right),'modulus_lower':text(lower),'phase_increment':[text(lo(change)),text(hi(change))]});continue
                if depth>=60:failed=True;break
                stack.extend([(mid,right,depth+1),(left,mid,depth+1)])
            winding=phase/(2*iv.pi);key=tag+'_radius_'+str(factor)
            emit(key+'_raw',{'radius':text(hi(rad)),'completed_circle':not failed,'winding':[text(lo(winding)),text(hi(winding))],'comparison_modulus_lower':None if minimum is None else text(minimum),'segments':pieces})
            low,high=mp.ceil(lo(winding)),mp.floor(hi(winding));count=int(low) if not failed and low==high else None;emit(key+'_assessment',{'physical_zero_count':count})
            if count!=1 or lo(smallmargin)<=0:continue
            rootbox=iv.mpc(center.real+iv.mpf([-hi(rad),hi(rad)]),0);central=1/((center+symmetric(small))*(der+symmetric(upper(B*small))));minz=iv.mpf(lo(abs(rootbox)));minh=iv.mpf(minimum);re=upper(rad*error/(minz*minh*(minh-error)));residue=(central+symmetric(re)).real;omega=[]
            for k in ['.01','.1','.5','1','2','5']:
                w=(rootbox+iq(F(k))**2)**iq(F(1,2));omega.append({'k_over_kappa':k,'plus':box(w),'minus':box(-w),'plus_Im_sign':1 if lo(w.imag)>0 else 0 if lo(w.imag)==hi(w.imag)==0 else None})
            record={'population':pop,'channel':channel,'sheet':'physical','z_over_kappa2':box(rootbox),'comparison_center':box(center),'disk_radius':text(hi(rad)),'residue_times_hkappa2':box(iv.mpc(residue,0)),'residue_error_bound':text(hi(re)),'omega_over_ckappa':omega,'reality':'Conjugation symmetry and exactly one zero in the symmetric disk.','static_interpretation':'Oscillatory and boundary-prescription-dependent Fourier inverse; no decaying Yukawa assignment.'}
            emit(tag+'_certified',record);certified.append(tag);success=True;break
        if not success:unresolved.append(tag)
    emit('coverage',{'reused_certified_poles':len(reused),'newly_certified_poles':len(certified),'new_certified_keys':certified,'unresolved_seeds':unresolved,'global_zero_count':False,'complete_infinite_tail_uncertainty_retained':True})

if __name__=='__main__':main()
