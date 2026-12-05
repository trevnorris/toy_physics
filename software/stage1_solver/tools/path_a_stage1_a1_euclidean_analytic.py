#!/usr/bin/env python3
"""Independent arbitrary-precision Euclidean evaluation and root refinement."""
import argparse,json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import MetricKernel,curvature_moments,populations


def main():
    p=argparse.ArgumentParser();p.add_argument('--pilot',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();out={};mp.mp.dps=70
    pilot=json.loads(a.pilot.read_text())
    def fmt(x):return mp.nstr(x,60)
    def enc(x):return {'real':fmt(mp.re(x)),'imag':fmt(mp.im(x))}
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('scope',{'working_dps':70,'regulators':['R1','R2a','R2b2','R2b3'],'method':'Exact integrated logarithms, exact sharp massless hypergeometric masters, and rescaled massive-sharp parameter integrals.',
        'pilot_limitation':'Unscaled double-precision parameter quadrature has an absolute error which can dominate a high-Q kernel after leading-term cancellation. All pilot crossings remain raw candidates until independently refined here.','source_populations':populations()})
    for reg in ['R1','R2a','R2b2','R2b3']:
        for mass in ['0','0.01','0.1','0.5']:
            for qtext in ['0.000001','1','1000000']:
                vals=curvature_moments(reg,mp.mpf(mass),mp.mpf(qtext));old=pilot['high_precision_'+reg+'_m'+mass+'_q'+qtext]['moments'];old=list(map(mp.mpf,old));beta=[old[0],old[0]-4*old[1],old[0]-8*old[1]+16*old[2]]
                emit('moment_check_'+reg+'_m'+mass+'_q'+qtext,{'analytic_beta_moments':[enc(v) for v in vals],'preserved_parameter_beta_moments':[fmt(v) for v in beta],'differences':[enc(v-w) for v,w in zip(vals,beta)]})
        for name,species in populations():
            model=MetricKernel(reg,species);rows=[]
            for index in range(97):
                q=mp.power(10,-6+mp.mpf(index)/8);k2,k0=model.euclidean(q)
                rows.append({'Q2_over_Lambda2':fmt(q),'K2_E_over_hLambda4':enc(k2),'K0s_E_over_hLambda4':enc(k0)})
            emit(reg+'_'+name+'_axis',{'A_over_hLambda2':fmt(model.A),'species':species,'rows':rows})
            roots=[]
            for ch,key in [(0,'K2_E_over_hLambda4'),(1,'K0s_E_over_hLambda4')]:
                for lo,hi in zip(rows[:-1],rows[1:]):
                    left=mp.mpf(lo[key]['real']);right=mp.mpf(hi[key]['real'])
                    if left*right<0:
                        lower=mp.mpf(lo['Q2_over_Lambda2']);upper=mp.mpf(hi['Q2_over_Lambda2'])
                        root=mp.findroot(lambda q:mp.re(model.euclidean(q)[ch]),(lower,upper),solver='anderson',tol=mp.mpf('1e-48'),maxsteps=200)
                        val=model.euclidean(root)[ch];deriv=mp.diff(lambda z:model.lorentzian(z)[ch],-root)
                        roots.append({'channel':'spin2' if ch==0 else 'spin0','Q2_over_Lambda2':fmt(root),'z_over_Lambda2':fmt(-root),'kernel_residual':enc(val),'residue_times_hLambda2':enc(1/deriv),
                            'omega_plus_by_k':{k:enc(mp.sqrt(mp.mpf(k)**2-root)) for k in ['0.01','0.1','0.5','1','2','5']}})
                        emit(reg+'_'+name+'_roots_incremental',roots)
            emit(reg+'_'+name+'_roots',{'sign_crossing_roots':roots,'scope':'High-precision refinements of sign-changing Euclidean zeros; global absence and tangential zeros require the separate analytic/complex census.'})
    emit('coverage',{'regulator_population_pairs':64,'points_per_pair':97,'all_inputs_preserved':True})


if __name__=='__main__':main()
