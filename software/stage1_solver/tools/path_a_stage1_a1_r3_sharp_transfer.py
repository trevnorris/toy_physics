"""Transfer saved sharp-family bounds to fully outward continuum heat moments.

Only the new spectral uncertainty is computed. The already completed asymptotic
Rouche algebra is reused by set inclusion, not executed again.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi

def main():
    p=argparse.ArgumentParser();p.add_argument('--brackets',type=Path,required=True);p.add_argument('--audit',type=Path,required=True);p.add_argument('--mesh',type=int,required=True);p.add_argument('--old',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    mp.mp.dps=120;mp.iv.dps=110;iv=mp.iv;data=json.loads(a.brackets.read_text());audit=json.loads(a.audit.read_text());old=json.loads(a.old.read_text());out={}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    def enc(x):return [mp.nstr(lo(x),100),mp.nstr(hi(x),100)]
    def e1(x):
        if hi(x)<=50:
            N=220;v=-iv.euler-iv.log(x)-sum((-x)**j/(j*math.factorial(j)) for j in range(1,N+1));e=hi(x**(N+1)/((N+1)*math.factorial(N+1)))
        else:
            N=40;v=iv.exp(-x)/x*sum((-1)**j*math.factorial(j)/x**j for j in range(N));e=hi(iv.exp(-x)*math.factorial(N)/x**(N+1))
        return v+iv.mpf([-e,e])
    emit('scope',{'epsilon':data['continuum_operands']['epsilon'],'mesh':a.mesh,'input':str(a.brackets),'audit':audit['coverage'],'reuse':'Saved sharp Rouche estimates are transferred only when every newly rigorous positive-tower moment lies inside the original moment box.','E1_enclosures':['Taylor remainder <= x^(N+1)/((N+1)(N+1)!) for x>0, N=220.','Integral representation E1(x)=exp(-x)/x integral_0^infinity exp(-t)/(1+t/x) dt; geometric remainder <= exp(-x) N!/x^(N+1), N=40.'],'tail':'lambda_n >= (pi/L)^2*(n+1)^2-2. Gaussian majorant and geometric ratios include every n>80.'})
    if not audit['coverage']['all_evaluated_transfer_subtractions_strictly_signed'] or not audit['coverage']['finite_cell_phase_verified']:raise ArithmeticError('Input audit unresolved.')
    lower=data['lower_eigen_brackets_N'+str(a.mesh)]['brackets'][1:];upper=data['upper_eigen_brackets_N'+str(a.mesh)]['brackets'][1:];length=data['continuum_operands']['length_interval'];L=iv.mpf([iq(F(length[0])).a,iq(F(length[1])).b]);aa=(iv.pi/L)**2;N=len(lower);J=N+2;cache={}
    for mass in ['0','0.01','0.1','0.5']:
        r=iq(F(mass)**2);heatlo=heathi=rheathi=i1lo=i1hi=i2lo=i2hi=iv.mpf(0);rows=[]
        for lb,ub in zip(lower,upper):
            l=iq(F(lb['lower']))+r;h=iq(F(ub['upper']))+r
            for side,x in [('lo',h),('hi',l)]:
                ee=iv.exp(-x);one=ee-x*e1(x);two=(ee-x*one)/2
                if side=='lo':heatlo+=ee;i1lo+=one;i2lo+=two
                else:heathi+=ee;i1hi+=one;i2hi+=two
            rheathi+=h*iv.exp(-l)
        first=aa*J**2-2+r;ratio=iv.exp(-aa*(2*J+1));htail=iv.exp(-first)/(1-ratio);rtail=first*iv.exp(-first)/(1-2*ratio);itail=htail/first
        emit('mass_'+mass+'_tail_operands',{'first_lower_mass_squared':enc(first),'Gaussian_ratio':enc(ratio),'heat_tail_upper':enc(htail),'rheat_tail_upper':enc(rtail),'I1_I2_tail_upper':enc(itail)})
        if lo(first)<=1 or hi(2*ratio)>=1:raise ArithmeticError('Gaussian majorant domain not established.')
        values={'heat':iv.mpf([heatlo.a,(heathi+htail).b]),'rheat':iv.mpf([0,(rheathi+rtail).b]),'I1':iv.mpf([i1lo.a,(i1hi+itail).b]),'I2':iv.mpf([i2lo.a,(i2hi+itail).b])};cache[F(mass)]=values
        emit('mass_'+mass+'_complete_positive_tower', {k:enc(v) for k,v in values.items()})
    tag=data['continuum_operands']['epsilon'].replace('.','p');results=[]
    for name,species in populations():
        values=cache[F(species[0][2])]
        for channel in ['FW','FR']:
            key='R3sharp_eps'+tag+'_'+name+'_'+channel;prior=old[key+'_operands']['levels'][1]['moments'];margins={}
            for moment,current in values.items():
                left,right=map(F,prior[moment]);lp=F(0) if left==0 else F(1,10**90)*(1+abs(left));rp=F(0) if right==0 else F(1,10**90)*(1+abs(right))
                margins[moment]={'new_lower_minus_old_lower_upper':enc(iv.mpf(lo(current))-iq(left+lp)),'old_upper_lower_minus_new_upper':enc(iq(right-rp)-iv.mpf(hi(current)))}
            emit(key+'_containment_operands',margins)
            valid=all(F(v[x][0])>=0 for v in margins.values() for x in v);results.append(valid)
            emit(key+'_assessment',{'new_continuum_heat_box_inside_saved_box':valid,'saved_uniform_family_established':old[key+'_assessment']['uniform_family_established'],'saved_family_parameters':old[key+'_uniform_bounds'] if valid else None})
    emit('coverage',{'channels':len(results),'rigorous_continuum_transfer_established':all(results),'transfers':sum(results),'old_Rouche_jobs_replayed':0,'scope':'Uniform sharp-window high-index families only. No exhaustive exterior census follows.'})

if __name__=='__main__':main()
