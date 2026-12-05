"""Sharp-window missing-origin contribution to the saved static Fourier result.

This evaluates only its omitted interval, not the completed Fourier job.
The error bound applies to this component of the defined comparison spectrum;
finite-mesh and floating-point errors of the full potential remain separate.
"""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
import sympy as sy
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r3_sharp_euclidean import SharpTower

def main():
    p=argparse.ArgumentParser();p.add_argument('--pilot',type=Path,required=True);p.add_argument('--grid',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=100;pilot=json.loads(a.pilot.read_text());grid=json.loads(a.grid.read_text());out={}
    def txt(x):return mp.nstr(x,85)
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    k,delta,b,c=sy.symbols('k delta b c',positive=True)
    identities={'k2_log':sy.integrate(k*k*sy.log(k*k),(k,0,delta)),'k4_log':sy.integrate(k**4*sy.log(k*k),(k,0,delta)),'k4_log_squared':sy.integrate(k**4*sy.log(k*k)**2,(k,0,delta))};emit('symbolic_integrals',{n:str(sy.simplify(v)) for n,v in identities.items()})
    emit('scope',{'source':str(a.pilot),'interval':['0','1e-6'],'method':'Analytic k log(k^2) primitive, exact positive-spectrum logarithmic constant, and a remainder bound using |sin x-x|<=|x|^3/6 and a uniform nonzero inverse-denominator bound.','scope_limit':'This bounds the missing-origin integral of the comparison spectrum. It does not certify total mesh, quadrature, Chebyshev, or rounding error.'})
    dd=mp.mpf('1e-6');L=-mp.log(dd**2);species=dict(populations());mass2=mp.mpf(pilot['scope']['base_mass_over_kappa'])**2
    def rat(x):return mp.mpf(x.numerator)/x.denominator
    for mesh in [32768,65536]:
        lam=list(map(mp.mpf,grid['Richardson_N'+str(mesh)]['positive_lambda_over_kappa2'][:64]));tower=SharpTower(grid['Richardson_N'+str(mesh)]['positive_lambda_over_kappa2'],grid['scope']['epsilon'],64);tail=tower.tail_bounds(mass2);tail0=mp.mpf(tail['omitted_I1_and_I0_upper']);I0=sum(mp.e1(x+mass2) for x in lam);derivative=sum(mp.exp(-x-mass2)/(x+mass2) for x in lam)+tail0;emit('mesh'+str(mesh)+'_complete_heat_tail',tail)
        for name in pilot['scope']['populations']:
            zero=[[F(0)]*3 for _ in range(2)];positive=[[F(0)]*3 for _ in range(2)]
            for spin,xi,m,n in species[name]:
                _,w,r=beta_weights(spin,xi)
                for ch,pv in enumerate([w,r]):zero[ch]=[x+n*y for x,y in zip(zero[ch],pv)];positive[ch]=[x+n*(2 if spin=='Dirac' else 1)*y for x,y in zip(positive[ch],pv)]
                if spin=='Maxwell':
                    _,w,r=beta_weights('scalar','0')
                    for ch,pv in enumerate([w,r]):positive[ch]=[x+n*y for x,y in zip(positive[ch],pv)]
            A=mp.mpf(pilot['mesh'+str(mesh)+'_Einstein']['A'][name]);parameters=[]
            for ch in range(2):
                zerob=sum(rat(zero[ch][ell])/(2*ell+1) for ell in range(3));b0=zerob if mass2==0 else mp.mpf(0)
                c0=(sum(rat(zero[ch][ell])*(2*sum(mp.mpf(1)/(2*j+1) for j in range(ell+1))-mp.euler)/(2*ell+1) for ell in range(3)) if mass2==0 else zerob*mp.e1(mass2))+sum(rat(positive[ch][ell])*I0/(2*ell+1) for ell in range(3));D=(1 if mass2==0 else mp.exp(-mass2)/mass2)*sum(abs(rat(zero[ch][ell]))/(2*(2*ell+1)*(2*ell+3)) for ell in range(3))+derivative*sum(abs(rat(positive[ch][ell]))/(2*(2*ell+1)*(2*ell+3)) for ell in range(3));constant_tail=tail0*sum(abs(rat(positive[ch][ell]))/(2*ell+1) for ell in range(3));factor=[4,6][ch];denfactor=[2,6][ch];cb=abs(c0)+constant_tail+D*dd**2;bl=abs(b0);eta=denfactor*dd**2*(cb+bl*L)/abs(A);raw={'log_coefficient_b':txt(b0),'constant_c':txt(c0),'curvature_remainder_bound_per_q':txt(D),'inverse_denominator_fraction_upper':txt(eta),'constant_omitted_KK_upper':txt(constant_tail)};emit('mesh'+str(mesh)+'_'+name+'_ch'+str(ch)+'_operands',raw)
                if eta>=1:raise ArithmeticError('Origin inverse-denominator comparison is inconclusive.')
                parameters.append((b0,c0,D,factor,denfactor,eta,constant_tail))
            for ir in range(17):
                radius=mp.power(10,-1+mp.mpf(3)*ir/16);correction=[];errors=[]
                for b0,c0,D,factor,denfactor,eta,constant_tail in parameters:
                    integral=-factor*radius/A**2*dd**3/3*(c0-b0*(mp.log(dd**2)-mp.mpf(2)/3));cb=abs(c0)+constant_tail+D*dd**2;bl=abs(b0);Q=cb+bl*L;moment2=dd**5/5*(Q**2+4*bl*Q/5+8*bl**2/25);moment1=dd**5/5*(abs(c0)+bl*L+2*bl/5);error=factor/A**2*(radius*(constant_tail*dd**3/3+D*dd**5/5+denfactor*moment2/(abs(A)*(1-eta)))+radius**3*moment1/6);correction.append(-2*integral/mp.pi);errors.append(2*error/mp.pi)
                phi=A*(2*correction[0]+correction[1])/3;psi=A*(correction[0]-correction[1])/3;bounds=[abs(A)*(2*errors[0]+errors[1])/3,abs(A)*(errors[0]+errors[1])/3];prior=list(map(mp.mpf,pilot[f'mesh{mesh}_r{ir}_d24_g24_N32_M96']['Phi_Psi_over_minus_GM_by_r'][name]));emit(f'mesh{mesh}_{name}_r{ir}',{'r_kappa':txt(radius),'Phi_Psi_origin_correction':list(map(txt,[phi,psi])),'origin_component_error_upper':list(map(txt,bounds)),'Phi_Psi_corrected':list(map(txt,[prior[0]+phi,prior[1]+psi]))})
    emit('coverage',{'spectral_mesh_pairs':2,'populations':len(pilot['scope']['populations']),'radii':17,'original_Fourier_job_replayed':False,'total_error_bound':False,'A_role':'Saved finite64 comparison normalization. The separately recorded omitted heat tail also bounds its difference from the infinite comparison tower; finite-mesh error remains separate.'})

if __name__=='__main__':main()
