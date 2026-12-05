"""Enclose full-continuum Euclidean poles seeded by saved R3-smooth grids."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
from path_a_stage1_a1_r3_smooth_enclosed_logtail import EnclosedTower,point,symmetric,upper

def main():
    p=argparse.ArgumentParser();p.add_argument('--brackets',type=Path,required=True);p.add_argument('--audit',type=Path,required=True);p.add_argument('--grid',type=Path,required=True);p.add_argument('--mesh',type=int,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;data=json.loads(a.brackets.read_text());audit=json.loads(a.audit.read_text());grid=json.loads(a.grid.read_text());out={}
    def text(x):return mp.nstr(x,85)
    def enc(z):return {'real':text(mp.re(z)),'imag':text(mp.im(z))}
    def box(z):return {'real':[text(lo(z.real)),text(hi(z.real))],'imag':[text(lo(z.imag)),text(hi(z.imag))]}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('scope',{'epsilon':data['continuum_operands']['epsilon'],'source_grid':str(a.grid),'mesh':a.mesh,'sheet':'physical','input_audit':audit['coverage'],'tail':'Full infinite KK tail with the independently verified O(log n) Pruefer spectral enclosure.','scope_limit':'Local certifications of grid-seeded Euclidean poles; grid seed enumeration is not a global no-missed-roots proof.'})
    if not audit['coverage']['all_evaluated_transfer_subtractions_strictly_signed'] or not audit['coverage']['finite_cell_phase_verified']:raise ArithmeticError('Continuum input audit unresolved.')
    count=0;unresolved=[]
    for pop,species in populations():
        rows=grid['population_'+pop+'_N65536']['rows']
        for ch,field in enumerate(['K2_E','K0s_E']):
            seeds=[]
            for left,right in zip(rows[:-1],rows[1:]):
                if mp.mpf(left[field]['real'])*mp.mpf(right[field]['real'])<0:seeds.append((mp.mpf(left['Q2_or_s_over_kappa2']),mp.mpf(right['Q2_or_s_over_kappa2'])))
            key=pop+'_'+['FW','FR'][ch];emit(key+'_saved_seed_intervals',[[text(l),text(r)] for l,r in seeds])
            if not seeds:continue
            model=EnclosedTower(data,a.mesh,species,ch);emit(key+'_tail_operands',{'lower_quadratic':[text(lo(model.lower_quadratic)),text(hi(model.lower_quadratic))],'upper_quadratic':[text(lo(model.upper_quadratic)),text(hi(model.upper_quadratic))],'Pruefer':{k:[text(lo(v)),text(hi(v))] for k,v in model.phase_tail_operands.items()},'Einstein_error':text(hi(model.A_error))})
            for index,(left,right) in enumerate(seeds):
                tag=key+'_root'+str(index)
                if right>=4*lo(model.minimum_tail_mass):emit(tag+'_unresolved',{'reason':'Seed lies beyond this rigorous tail-series disk.'});unresolved.append(tag);continue
                endvalues=[mp.re(model.H(-right,False)),mp.re(model.H(-left,False))];emit(tag+'_comparison_bracket',{'z_endpoints':[text(-right),text(-left)],'H_values':list(map(text,endvalues))})
                if endvalues[0]*endvalues[1]>=0:emit(tag+'_unresolved',{'reason':'Refined comparison function does not bracket a zero in the saved grid interval.'});unresolved.append(tag);continue
                z=mp.findroot(lambda x:mp.re(model.H(x,False)),(-right,-left),solver='bisect',tol=mp.mpf('1e-75'),maxsteps=400);emit(tag+'_comparison_candidate',{'z':enc(z),'H':enc(model.H(z,False))})
                center=point(z);D=iq(F(text(min(abs(z)/4,1+abs(z)/10))));wide=center+symmetric(D);finite,Cp,Cpp=model.integral_bounds(wide,subdivisions=32);tail=model.tail_uncertainty(wide);error=upper((model.A_error/2 if ch==0 else model.A_error)+model.scale*abs(wide)*(finite+tail));second=upper(model.scale*(2*Cp+abs(wide)*Cpp));M=upper(abs(model.H(wide)));hh=iq(F(1,10**25));H0=model.H(center);der=(model.H(center+hh)-model.H(center-hh))/(2*hh);der+=symmetric(upper(M*hh*hh/(D**3*(1-(hh/D)**2))))
                emit(tag+'_uniform_operands',{'analytic_radius':text(lo(D)),'full_H_uncertainty':text(hi(error)),'H_center':box(H0),'Hprime_center':box(der),'comparison_second_derivative_upper':text(hi(second)),'comparison_Cauchy_modulus_upper':text(hi(M))})
                certified=False
                for divisor in [1000,500,200,100,50,20,10,5,3,2]:
                    radius=D/divisor;margin=abs(der)*radius-abs(H0)-second*radius*radius/2-error;emit(tag+'_radius_'+str(divisor)+'_raw',{'radius':text(hi(radius)),'strict_Rouche_margin':[text(lo(margin)),text(hi(margin))]});valid=lo(margin)>0;emit(tag+'_radius_'+str(divisor)+'_assessment',{'one_simple_physical_zero':valid})
                    if not valid:continue
                    # Uniqueness and conjugation place this zero on the real axis.
                    zbox=iv.mpc(center.real+iv.mpf([-hi(radius),hi(radius)]),0);variation=upper(second*radius+error/(D-radius));dreal=der.real+iv.mpf([-hi(variation),hi(variation)]);residue=None if lo(dreal)<=0<=hi(dreal) else box(1/(zbox*dreal));omega=[]
                    for k in ['.01','.1','.5','1','2','5']:
                        w=(zbox+iq(F(k))**2)**iq(F(1,2));omega.append({'k_over_kappa':k,'plus':box(w),'minus':box(-w),'plus_Im_sign':1 if lo(w.imag)>0 else 0 if lo(w.imag)==hi(w.imag)==0 else None})
                    record={'population':pop,'channel':['FW','FR'][ch],'sheet':'physical','z_over_kappa2':box(zbox),'comparison_center':enc(z),'disk_radius':text(hi(radius)),'residue_times_hkappa2':residue,'actual_derivative_real_interval':[text(lo(dreal)),text(hi(dreal))],'omega_over_ckappa':omega,'reality':'Real coefficients and a unique zero in a conjugation-symmetric disk imply a real zero.','static_interpretation':'The spatial inverse meets a real Fourier-axis pole. Its potential is oscillatory and depends on a boundary prescription; no decaying Yukawa term is assigned.'};emit(tag+'_certified',record);certified=True;count+=1;break
                if not certified:unresolved.append(tag)
    emit('coverage',{'certified_local_Euclidean_poles':count,'unresolved_seeds':unresolved,'global_zero_count':False,'positive_KK_modes':80,'infinite_tail_retained':True})

if __name__=='__main__':main()
