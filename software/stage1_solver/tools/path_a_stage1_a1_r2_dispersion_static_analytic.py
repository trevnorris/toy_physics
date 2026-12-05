#!/usr/bin/env python3
"""Physical-sheet dispersion closure, derivative sum rule and static response."""
import argparse,json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import MetricKernel,populations
from path_a_stage1_a1_r2_response_derivative import Response,rat


def main():
    p=argparse.ArgumentParser();p.add_argument('--outer',type=Path,required=True);p.add_argument('--catalog',type=Path,required=True);p.add_argument('--regulator',required=True);p.add_argument('--population',required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=65;outer=json.loads(a.outer.read_text());catalog=json.loads(a.catalog.read_text());species=dict(populations())[a.population];model=Response(a.regulator,species,outer,a.population);direct=MetricKernel(a.regulator,species);out={}
    def enc(z):return {'real':mp.nstr(mp.re(z),60),'imag':mp.nstr(mp.im(z),60)}
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('scope',{'regulator':a.regulator,'population':a.population,'working_dps':65,'density':'Continuum rho=-Im(1/K)/pi plus separately counted pole distributions.','UV_contact':'Only the uniquely determined G(infinity) is separated as a delta-supported Fourier contact at r=0; no UV counterterm is added.','exterior_evaluation':'Exact logarithms/Taylor coefficients below the switch; saved convergent 12-term exterior expansion above it.','exterior_switch':mp.nstr(model.asymptotic_switch,30)})
    for z in [mp.mpc('-.001'),mp.mpc('-1'),mp.mpc('-1000'),mp.mpc('3','.7'),mp.mpc('20','-1')]:
        x=model.K(z);y=direct.lorentzian(z);emit('evaluator_'+str(z),{'z':enc(z),'differences':[enc(xx-yy) for xx,yy in zip(x,y)]})
    poles=[]
    for ch,channel in enumerate(['FW','FR']):
        key=a.regulator+'_'+a.population+'_'+channel+'_physical_catalog';row=catalog[key]
        emit('catalog_'+channel,row)
        if not row['count_matches']:raise RuntimeError('The pole catalog has not matched its independent count.')
        poles.append([(mp.mpc(r['z_over_Lambda2']['real'],r['z_over_Lambda2']['imag']),mp.mpc(r['residue_times_hLambda2']['real'],r['residue_times_hLambda2']['imag'])) for r in row['root_records']])
    if model.A==0:
        emit('ordinary_dispersion_and_static_domain',{'A':0,'simple_Einstein_pole':False,'ordinary_positive_Kallen_Lehmann_measure':'Not assumed: higher-order massless singularities or a z^2 log(-z) branch require explicit infrared distribution analysis.','static_potential':'No ordinary Newton normalization. Infrared homogeneous/boundary terms must be analyzed before assigning absolute Phi/Psi.','retarded_response':'Handled separately by the full analytic inverse, without this simple-pole dispersion decomposition.'});return
    R0=[2/model.A,-1/model.A];nodes=sorted({mp.mpf(0),mp.mpf('.0001'),mp.mpf('.001'),mp.mpf('.01'),mp.mpf('.1'),mp.mpf('.5'),mp.mpf(1),mp.mpf(2),mp.mpf(4),mp.mpf(8),mp.mpf(16),mp.mpf(32),mp.mpf(128),mp.mpf(512),*[2*mp.sqrt(rat(m)) for m in model.entries if m>0]});nodes.append(mp.inf)
    for ch,channel in enumerate(['FW','FR']):
        for q in ['0.1','1','10']:
            z=-mp.mpf(q)
            for derivative in [0,1]:
                def integrand(mu):
                    if mu==0 or mp.isinf(mu):return mp.mpf(0)
                    return (-1 if derivative else 1)*2*mu*model.rho(mu*mu,ch)/(z-mu*mu)**(derivative+1)
                value,error=mp.quad(integrand,nodes,error=True,maxdegree=8)
                pole=((-1 if derivative else 1)*R0[ch]/z**(derivative+1)+sum(((-1 if derivative else 1)*res/(z-root)**(derivative+1)) for root,res in poles[ch]));contact=model.contact[ch] if not derivative else 0;observed=-model.derivative(z)[ch]/model.K(z)[ch]**2 if derivative else 1/model.K(z)[ch]
                emit('dispersion_'+channel+'_q'+q+'_derivative'+str(derivative),{'z':enc(z),'continuum_integral':enc(value),'quadrature_estimate':mp.nstr(error,15),'pole_terms':enc(pole),'fixed_contact':enc(contact),'direct_G_or_derivative':enc(observed),'closure_difference':enc(contact+pole+value-observed),'sum_rule':'G-prime(z)=-sum R/(z-zp)^2-integral rho(s)/(z-s)^2' if derivative else 'G(z)=G(infinity)+sum R/(z-zp)+integral rho(s)/(z-s)'})
    tachyons=[{'channel':'spin2' if ch==0 else 'spin0','z':enc(z),'static_wavenumber_over_Lambda':enc(mp.sqrt(-z)),'residue':enc(res)} for ch in range(2) for z,res in poles[ch] if abs(mp.im(z))<mp.mpf('1e-40') and mp.re(z)<0]
    if tachyons:
        emit('static_potential_domain',{'Euclidean_poles':tachyons,'Phi_Psi':'Oscillatory and boundary-prescription dependent; no unique Fourier inverse on the real momentum axis is assigned. No decaying Yukawa form is used.','radial_range_requested':['0.1','100']});return
    for j in range(17):
        r=mp.power(10,mp.mpf(-1)+mp.mpf(3)*j/16);responses=[]
        for ch in range(2):
            def integrand(mu):
                if mu==0 or mp.isinf(mu):return mp.mpf(0)
                return 2*mu*model.rho(mu*mu,ch)*mp.exp(-r*mu)
            continuum,error=mp.quad(integrand,nodes,error=True,maxdegree=8);pole=R0[ch]+sum(res*mp.exp(-r*mp.sqrt(z)) for z,res in poles[ch]);responses.append(continuum+pole)
            emit('static_basis_r'+str(j)+'_ch'+str(ch),{'rLambda':mp.nstr(r,60),'continuum':enc(continuum),'pole_part':enc(pole),'quadrature_estimate':mp.nstr(error,15),'square_root_branch':'Re(sqrt(zp))>0, uniquely selected by the real-q Fourier transform when no Euclidean pole exists.'})
        phi=model.A*(2*responses[0]+responses[1])/3;psi=model.A*(responses[0]-responses[1])/3
        emit('potential_r'+str(j),{'rLambda':mp.nstr(r,60),'Phi_over_minus_GM_over_r':enc(phi),'Psi_over_minus_GM_over_r':enc(psi),'G_definition':'c^4/(16 pi A); its sign is retained, not imposed.'})


if __name__=='__main__':main()
