"""Continuum Rouche pole disks using full-circle comparison, not affine dominance."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
from path_a_stage1_a1_r3_smooth_enclosed_tight import EnclosedTower,point,symmetric,upper

def main():
    p=argparse.ArgumentParser();p.add_argument('--brackets',type=Path,required=True);p.add_argument('--audit',type=Path,required=True);p.add_argument('--candidate',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--mesh',type=int,required=True);a=p.parse_args()
    mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;prior=json.loads(a.candidate.read_text());scope=dict(prior['scope'],mesh=a.mesh);brackets=json.loads(a.brackets.read_text());audit=json.loads(a.audit.read_text());out={}
    def text(x):return mp.nstr(x,85)
    def box(z):return {'real':[text(lo(z.real)),text(hi(z.real))],'imag':[text(lo(z.imag)),text(hi(z.imag))]}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('input_audit',audit['coverage'])
    if not audit['coverage']['all_evaluated_transfer_subtractions_strictly_signed']:raise ArithmeticError('Input transfer audit is unresolved.')
    ch=['FW','FR'].index(scope['channel']);model=EnclosedTower(brackets,scope['mesh'],dict(populations())[scope['population']],ch)
    candidate={'z':prior['scope']['source_candidate']} if 'source_candidate' in prior['scope'] else prior.get('reused_candidate') or next(v for k,v in prior.items() if k.startswith('candidate_') and 'z' in v)
    seed=mp.mpc(candidate['z']['real'],candidate['z']['imag']);z=mp.findroot(lambda v:model.H(v,False),(seed,seed+mp.mpc('.001','.001')),tol=mp.mpf('1e-80'),maxsteps=80);emit('refined_comparison_zero',{'real':text(z.real),'imag':text(z.imag),'prior_mesh_candidate':candidate['z']});center=point(z);D=iq(F(text(z.imag/3)));wide=center+symmetric(D)
    emit('scope',dict(scope,method='Uniform physical-versus-comparison Rouche bound on a circle, whose comparison winding is enclosed by interval Taylor image homotopies.',candidate_source=str(a.candidate),source_candidate={'real':text(z.real),'imag':text(z.imag)}))
    finite,Cp,Cpp=model.integral_bounds(wide);tail=model.tail_uncertainty(wide)
    uncertainty=upper((model.A_error/2 if ch==0 else model.A_error)+model.scale*abs(wide)*(finite+tail))
    second=upper(model.scale*(2*Cp+abs(wide)*Cpp));M=upper(abs(model.H(wide)));h=iq(F(1,10**25));H0=model.H(center)
    derivative=(model.H(center+h)-model.H(center-h))/(2*h);derivative+=symmetric(upper(M*h*h/(D**3*(1-(h/D)**2))))
    small=iq(F(1,10**20));small_margin=abs(derivative)*small-abs(H0)-second*small*small/2
    emit('uniform_operands',{'analytic_radius':text(lo(D)),'finite_curvature_uncertainty':text(hi(finite)),'tail_curvature_uncertainty':text(hi(tail)),
         'full_H_uncertainty':text(hi(uncertainty)),'comparison_Hsecond_bound':text(hi(second)),'comparison_Cauchy_modulus_bound':text(hi(M)),
         'comparison_H_at_candidate':box(H0),'comparison_Hprime_at_candidate':box(derivative),'comparison_root_small_disk_radius':text(hi(small)),
         'comparison_root_small_disk_margin':[text(lo(small_margin)),text(hi(small_margin))]})
    emit('independent_verification_inputs',{'A':text((lo(model.A)+hi(model.A))/2),'mass_squared':str(model.mass),'finite_positive_midpoints':[text((lo(x)+hi(x))/2) for x in model.mid],'zero_polynomial':list(map(str,model.pzero)),'positive_polynomial':list(map(str,model.pplus)),'tail_coefficients':[text((lo(x*w)+hi(x*w))/2) for x,w in zip(model.tail_mid,model.weight_moments)],'scale':model.scale,'sample_points':[{'real':text(v.real),'imag':text(v.imag),'H':{'real':text(model.H(v,False).real),'imag':text(model.H(v,False).imag)},'Hprime':{'real':text(mp.diff(lambda v:model.H(v,False),v).real),'imag':text(mp.diff(lambda v:model.H(v,False),v).imag)}} for v in [z,z+mp.mpf('.7'),z+mp.mpc(0,'.7')]]})
    certified=False;best=None
    for fraction in [F(1,10),F(1,5),F(2,5),F(3,5),F(4,5)]:
        radius=D*iq(fraction);localD=D-radius;cache={};phase=iv.mpf(0);minimum=None;pieces=[];failed=False
        def circle(theta):return center+radius*iv.mpc(iv.cos(theta),iv.sin(theta))
        def endpoint(frac):
            if frac not in cache:cache[frac]=model.H(circle(2*iv.pi*iq(frac)))
            return cache[frac]
        stack=[(F(j,16),F(j+1,16),0) for j in reversed(range(16))]
        while stack:
            left,right,depth=stack.pop();mid=(left+right)/2;cp=circle(2*iv.pi*iq(mid));value=model.H(cp)
            if hi(abs(value))<=lo(uncertainty):
                emit('radius_'+str(fraction)+'_unresolved_point',{'fraction':str(mid),'comparison_value':box(value),'uncertainty':text(hi(uncertainty))});failed=True;break
            slope=(model.H(cp+h)-model.H(cp-h))/(2*h)
            slope+=symmetric(upper(M*h*h/(localD**3*(1-(h/localD)**2))))
            angle=iv.mpf([(2*iv.pi*iq(left)).a,(2*iv.pi*iq(right)).b]);delta=circle(angle)-cp
            image=value+slope*delta+symmetric(upper(second*abs(delta)**2/2));lower=lo(abs(image))
            if lower>hi(uncertainty):
                l,r=endpoint(left),endpoint(right);product=r*iv.mpc(l.real,-l.imag);change=iv.atan2(product.imag,product.real)
                if hi(change)-lo(change)<mp.mpf('1e-30'):
                    phase+=change;minimum=lower if minimum is None else min(minimum,lower)
                    pieces.append({'left':str(left),'right':str(right),'comparison_modulus_lower':text(lower),'phase_increment':[text(lo(change)),text(hi(change))]});continue
            if depth>=60:failed=True;emit('radius_'+str(fraction)+'_unresolved_segment',{'left':str(left),'right':str(right),'image':box(image)});break
            stack.extend([(mid,right,depth+1),(left,mid,depth+1)])
        key='radius_'+str(fraction);winding=phase/(2*iv.pi)
        emit(key+'_raw',{'radius':text(hi(radius)),'completed_circle':not failed,'comparison_winding_interval':[text(lo(winding)),text(hi(winding))],
                        'comparison_modulus_lower':None if minimum is None else text(minimum),'segments':pieces})
        low=mp.ceil(lo(winding));high=mp.floor(hi(winding));count=int(low) if not failed and low==high else None
        emit(key+'_assessment',{'physical_H_zero_count':count,'uniform_Rouche_inequality':not failed})
        if count==1 and lo(small_margin)>0:
            rootbox=center+symmetric(radius);central_residue=1/((center+symmetric(small))*(derivative+symmetric(upper(second*small))))
            minH=iv.mpf(minimum);minz=iv.mpf(lo(abs(rootbox)));residue_error=upper(radius*uncertainty/(minz*minH*(minH-uncertainty)))
            residue=central_residue+symmetric(residue_error);omega=[]
            for k in ['.01','.1','.5','1','2','5']:
                w=(rootbox+iq(F(k))**2)**iq(F(1,2));omega.append({'k_over_kappa':k,'plus_rectangle':box(w),'minus_rectangle':box(-w),'plus_Im_sign':1 if lo(w.imag)>0 else None})
            record={'z_rectangle':box(rootbox),'disk_radius':text(hi(radius)),'residue_times_hkappa2_rectangle':box(residue),
                 'residue_error_bound':text(hi(residue_error)),'residue_bound_method':'Cauchy integral of 1/(z H): the difference is bounded by r*epsilon/(min|z| min|Hc| (min|Hc|-epsilon)).',
                 'omega_over_ckappa':omega,'physical_conjugate':'The conjugate disk and residue follow from real coefficients.'}
            emit(key+'_certified_pole',record)
            if best is None or hi(residue_error)<best[0]:best=(hi(residue_error),record)
            certified=True
    if best:emit('certified_pole',best[1])
    emit('coverage',{'local_continuum_pole_certified':certified,'global_census':False,'finite_and_infinite_spectral_uncertainty_retained':True})

if __name__=='__main__':main()
