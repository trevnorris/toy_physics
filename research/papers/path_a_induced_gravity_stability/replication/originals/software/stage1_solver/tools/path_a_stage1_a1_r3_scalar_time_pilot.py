"""New early-time scalar spin-2 Bromwich reference with saved mesh comparison."""
import json
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_r3_scalar_time_kernel import ScalarTimeKernel
mp.mp.dps=140
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};journal=(D/'r3_scalar_time_pilot.raw.jsonl').open('x')
def enc(z):return {'real':mp.nstr(mp.re(z),95),'imag':mp.nstr(mp.im(z),95)}
def emit(k,v):
    out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def checkpoint():(D/'r3_scalar_time_pilot.json').write_text(json.dumps(out,indent=2)+'\n')
grid=json.loads((D/'r3_smooth_grid_eps0p1.json').read_text())
emit('scope',{'population':'Pop-S0_m0','epsilon':'0.1','channel':'FW','regulator':'R3-smooth','unit':'G=c/(h*kappa^3), t in1/(c*kappa), k in kappa, h=hbar*c/(32*pi^2).','method':'Direct de Hoog Bromwich inversion of the complete quadratic-reference tower. Exact simple origin pole is subtracted and restored. The actual spectrum is represented by preserved refined estimates; mesh differences remain explicit.','causality':'Analytic scalar physical-sheet classification gives no nonzero pole here and a causal inverse. Values at negative time are exactly0 from that analytic construction, not from numeric clipping.','scope_limit':'Early-time numerical pilot only. Independent cut/time-stepping and broader populations remain required.'})
for mesh in [32768,65536]:
    model=ScalarTimeKernel(grid[f'Richardson_N{mesh}']['positive_lambda_over_kappa2'],'0.1')
    emit(f'mesh{mesh}_parameters',{'N':model.N,'tail_polynomial':[mp.nstr(x,110) for x in [model.a,model.b,model.c]],'tail_start':model.J,'curvature_series_order':model.order,'quadratic_tail_order':model.P,'A':mp.nstr(model.A,110),'origin_residue':mp.nstr(model.R0,110),'coefficient_precision':140})
    for j,z in enumerate([mp.mpc(-1,1),mp.mpc(-100,10),mp.mpc(100,30),mp.mpc(-100000,1000)]):emit(f'mesh{mesh}_kernel{j}',{'z':enc(z),'K2':enc(model.K(z)),'tail_envelope':model.tail_envelope(z),'finite_series_envelope':model.finite_series_envelope(z)})
    checkpoint()
    for ks in ['.01','.1','.5','1','2','5']:
        k=mp.mpf(ks)
        for ts in ['1','3','10']:
            t=mp.mpf(ts);previous=None
            for degree in [48,72,96,144]:
                mp.mp.dps=140;points=[];finite_bounds=[]
                def fun(p):
                    z=-p*p-k*k;points.append(abs(z));finite_bounds.append(mp.mpf(model.finite_series_envelope(z)['finite_log_series_remainder']));return model.regular_inverse(p,k)
                value=mp.invertlaplace(fun,t,method='dehoog',degree=degree);mp.mp.dps=140
                exact=-model.R0*mp.sin(k*t)/k;difference=None if previous is None else abs(value-previous)
                emit(f'mesh{mesh}_k{ks}_t{ts}_degree{degree}',{'k_over_kappa':ks,'t_ckappa':ts,'degree':degree,'regular_continuum':enc(value),'restored_origin':enc(exact),'full_G':enc(value+exact),'order_difference':None if difference is None else mp.nstr(difference,95),'largest_z_modulus':mp.nstr(max(points),95),'largest_finite_curvature_series_remainder':mp.nstr(max(finite_bounds),95),'uniform_quadratic_tail_envelope':model.tail_envelope(max(points))})
                checkpoint();previous=value
emit('coverage',{'thicknesses':1,'population_channels':1,'k_values':6,'positive_times':3,'Bromwich_orders':[48,72,96,144],'spectral_meshes':2,'independent_time_domain_check_complete':False,'rigorous_total_response_error':False,'global_Stage_A1_complete':False});checkpoint();journal.close()
