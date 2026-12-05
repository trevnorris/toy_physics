"""A local continuum pole certificate for the full smooth bilayer KK sum."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
from path_a_stage1_a1_r3_smooth_enclosed_power import EnclosedTower,midpoint,point,symmetric,upper

def main():
    p=argparse.ArgumentParser();p.add_argument('--brackets',type=Path,required=True);p.add_argument('--audit',type=Path,required=True);p.add_argument('--mesh',type=int,required=True);p.add_argument('--population',required=True);p.add_argument('--channel',type=int,choices=[0,1],required=True);p.add_argument('--seed-index',type=int,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--candidate',type=Path);a=p.parse_args()
    mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;out={};brackets=json.loads(a.brackets.read_text());audit=json.loads(a.audit.read_text())
    def text(x):return mp.nstr(x,85)
    def enc(z):return {'real':text(mp.re(z)),'imag':text(mp.im(z))}
    def box(z):return {'real':[text(lo(z.real)),text(hi(z.real))],'imag':[text(lo(z.imag)),text(hi(z.imag))]}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('input_audit',audit['coverage'])
    if not audit['coverage']['all_evaluated_transfer_subtractions_strictly_signed']:raise ArithmeticError('A required interval transfer was not audited.')
    model=EnclosedTower(brackets,a.mesh,dict(populations())[a.population],a.channel)
    emit('scope',{'epsilon':brackets['continuum_operands']['epsilon'],'population':a.population,'channel':['FW','FR'][a.channel],'sheet':'physical','mesh':a.mesh,'finite_positive_modes':model.count,'tail_order':model.order,
                  'parent':'Exact authorized Friedrichs operator with Dirac doubling and Proca scalar at positive KK levels.',
                  'certificate':'Rouche comparison of the physical H=K/z with an affine function. Outward continuum eigenvalue brackets and the complete infinite-tail uncertainty remain in the comparison.',
                  'scope_limit':'One local disk is tested. No global census is inferred from a successful disk.'})
    emit('tail_operands',{'lambda_tail_minimum':[text(lo(model.minimum_tail_mass)),text(hi(model.minimum_tail_mass))],
         'I1_tail_interval':[text(lo(model.tail_I1)),text(hi(model.tail_I1))],
         'curvature_coefficient_intervals':[[text(lo(x)),text(hi(x))] for x in model.tail_coeff],
         'Einstein_central_interval':[text(lo(model.A)),text(hi(model.A))], 'Einstein_uncertainty_bound':text(hi(model.A_error))})
    lam=midpoint(model.mid[a.seed_index-1]);L=sum(map(mp.mpf,brackets['continuum_operands']['length_interval']))/2;center=2*mp.sqrt(lam);found=None
    if a.candidate:
        prior=json.loads(a.candidate.read_text());row=next(v for k,v in prior.items() if k.startswith('candidate_') and 'z' in v);found=mp.mpc(row['z']['real'],row['z']['imag']);emit('reused_candidate',{'source':str(a.candidate),'z':row['z']})
    for j,(shift,height) in enumerate([] if found is not None else ((s,h) for s in [0,mp.pi/(2*L),-mp.pi/(2*L),mp.pi/L] for h in [mp.mpf('.1'),mp.mpf('.3'),mp.mpf('.7'),mp.mpf('1.2')])):
        seed=center+shift+1j*height
        try:w=mp.findroot(lambda w:model.H(w*w,False),(seed,seed+mp.mpc('.03','.02')),tol=mp.mpf('1e-45'),maxsteps=80)
        except (ValueError,ZeroDivisionError) as e:
            emit('candidate_'+str(j),{'seed':enc(seed),'status':type(e).__name__});continue
        z=w*w;emit('candidate_'+str(j),{'seed':enc(seed),'z':enc(z),'comparison_H':enc(model.H(z,False))})
        if z.imag>mp.mpf('.001') and z.real>1 and abs(z)<4*lo(model.minimum_tail_mass):found=z;break
    if found is None:emit('coverage',{'local_certificate':False,'reason':'No candidate in the stated analytic tail domain.'});return
    z=found;center_iv=point(z);D=iq(F(text(min(z.imag/3,mp.mpf(1)+abs(z)/10))));zwide=center_iv+symmetric(D)
    M=upper(abs(model.H(zwide)));h=iq(F(1,10**25));H0=model.H(center_iv)
    Hprime=(model.H(center_iv+h)-model.H(center_iv-h))/(2*h);de=upper(M*h*h/(D**3*(1-(h/D)**2)));Hprime+=symmetric(de)
    finite_uncertainty,Cprime,Csecond=model.integral_bounds(zwide);tail_uncertainty=model.tail_uncertainty(zwide)
    total_uncertainty=(model.A_error/2 if a.channel==0 else model.A_error)+model.scale*upper(abs(zwide))*(finite_uncertainty+tail_uncertainty)
    second=upper(model.scale*(2*Cprime+abs(zwide)*Csecond))
    emit('local_operands',{'comparison_center':enc(z),'analytic_radius':text(lo(D)),'H_center_interval':box(H0),'Hprime_center_interval':box(Hprime),
         'central_Cauchy_modulus_bound':text(hi(M)),'central_second_derivative_bound':text(hi(second)),
         'finite_spectrum_curvature_uncertainty':text(hi(finite_uncertainty)),'infinite_tail_curvature_uncertainty':text(hi(tail_uncertainty)),
         'complete_H_uncertainty':text(hi(total_uncertainty))})
    certified=False
    for divisor in [100,50,20,10,5,3,2]:
        radius=D/divisor;margin=abs(Hprime)*radius-abs(H0)-second*radius**2/2-total_uncertainty
        emit('disk_'+str(divisor)+'_raw',{'radius':text(hi(radius)),'strict_Rouche_margin':[text(lo(margin)),text(hi(margin))]})
        valid=lo(margin)>0;emit('disk_'+str(divisor)+'_assessment',{'one_physical_simple_zero_in_disk':valid})
        if valid:
            rootbox=center_iv+symmetric(radius);variation=second*radius+total_uncertainty/(D-radius)
            derivative=Hprime+symmetric(upper(variation));residue=1/(rootbox*derivative)
            omega=[]
            for k in ['.01','.1','.5','1','2','5']:
                frequency=(rootbox+iq(F(k))**2)**iq(F(1,2));omega.append({'k_over_kappa':k,'plus_rectangle':box(frequency),'minus_rectangle':box(-frequency),'plus_Im_sign':1 if lo(frequency.imag)>0 else None})
            emit('certified_pole',{'z_rectangle':box(rootbox),'disk_center':enc(z),'disk_radius':text(hi(radius)),
                 'residue_times_hkappa2_rectangle':box(residue),'omega_over_ckappa':omega,
                 'conjugate_physical_pole':'Complex conjugation supplies the reflected disk and reflected residue.'})
            certified=True;break
    emit('coverage',{'local_certificate':certified,'global_census':False,'tail_truncated_without_error':False})

if __name__=='__main__':main()
