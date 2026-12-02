#!/usr/bin/env python3
"""Local first-law derivatives, coupling/frequency turns, conjugation and boundaries."""
import argparse,json,resource
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from path_b_b1_bvp import solve,encode

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text())
    out={'base_commit':cfg['base_commit'],'first_law':[],'turns':{},'raw_trials':[]}
    def emit(label,row):
        out['kernel_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
        ar.output.write_text(json.dumps(out,default=encode,indent=2)+'\n')
        print(json.dumps({label:row},default=encode),flush=True)
    def checked(row):
        out['raw_trials'].append(row);emit('raw_trial',{k:v for k,v in row.items() if k not in ['r','y']})
        if row['status']:raise RuntimeError('BVP check did not converge; raw emitted')
        return row
    for req in cfg['sources']:
        rows=json.loads(Path(req['path']).read_text())['rows']
        for index in req.get('indices',range(len(rows))):
            row=rows[index]
            if row['status']:continue
            for delta in ([1e-4,5e-5] if abs(row['wp']-.75)<1e-10 else [1e-4]):
                sides=[]
                for sign in [-1,1]:
                    w=row['wp']+sign*delta
                    sides.append(checked(solve(row['eta'],row['alpha'],w,wm=w if row['kind']=='neutral' else row['wm'],R=row['R'],previous=row,kind=row['kind'])))
                dQ=(sides[1]['Q_hat']-sides[0]['Q_hat'])/(2*delta);dE=(sides[1]['E_hat']-sides[0]['E_hat'])/(2*delta)
                result={'source':req['path'],'index':index,'kind':row['kind'],'eta':row['eta'],'w':row['wp'],'delta':delta,'dQ_dw':dQ,'dE_dw':dE,'ratio':dE/(row['wp']*dQ)}
                out['first_law'].append(result);emit('first_law',result)
    for name,source,seedindex,free,bounds in cfg['turns']:
        seed=json.loads(Path(source).read_text())['rows'][seedindex];trials=[]
        def objective(F):
            row=checked(solve(seed['eta'],seed['alpha'],seed['wp'],wm=seed['wm'],R=seed['R'],previous=seed,kind='charged',fixed_f0=F,free=free))
            trials.append(row)
            return -row['alpha'] if free=='alpha' else row['wp']
        opt=minimize_scalar(objective,bounds=bounds,method='bounded',options={'xatol':2e-8})
        best=min(trials,key=lambda z:-z['alpha'] if free=='alpha' else z['wp'])
        out['turns'][name]={'optimizer_success':bool(opt.success),'optimizer_message':str(opt.message),'optimizer_f0':float(opt.x),'state':best,'bracket':bounds}
        emit('turn',{k:v for k,v in out['turns'][name].items() if k!='state'})
    plus=json.loads(Path(cfg['charged_representative']).read_text())['rows'][0]
    seed=dict(plus);yy=np.asarray(seed['y']).copy();yy[[2,3,4,5]]=yy[[4,5,2,3]];yy[6:8]*=-1;seed['y']=yy
    minus=checked(solve(plus['eta'],plus['alpha'],plus['wp'],wm=plus['wp'],R=plus['R'],previous=seed,kind='conjugate'))
    r=np.linspace(0,plus['R'],10001);yp=np.array([np.interp(r,plus['r'],z) for z in plus['y']]);ym=np.array([np.interp(r,minus['r'],z) for z in minus['y']]);ym[[2,3,4,5]]=ym[[4,5,2,3]];ym[6:8]*=-1
    out['charge_conjugation']={'max_profile_difference':float(np.max(np.abs(ym-yp))),'energy_difference':minus['E_hat']-plus['E_hat'],'Qp_minus_Qm_partner':plus['Qp_hat']-minus['Qm_hat'],'partner':minus}
    emit('conjugation',{k:v for k,v in out['charge_conjugation'].items() if k!='partner'})
    # Independent, non-telescoping stress check on a separately sampled profile.
    out['boundary_checks']=[]
    for source in cfg['boundary_sources']:
        row=json.loads(Path(source).read_text())['rows'][0];r=np.linspace(.05,row['R'],20001)
        # Cubic Hermite reconstruction from field values AND stored derivatives.
        from scipy.interpolate import CubicHermiteSpline
        y=np.asarray(row['y']);rr=np.asarray(row['r']);sp=[CubicHermiteSpline(rr,y[i],y[i+1]) for i in [0,2,4,6]]
        u,fp,fm,a=[f(r) for f in sp];du,dp,dm,da=[f(r,1) for f in sp]
        eta,al=row['eta'],row['alpha'];vp,vm=row['wp']-a,row['wm']+a
        V=(u*u-1)**2/(8*eta**2)+u*u*(fp*fp+fm*fm);K=vp*vp*fp*fp+vm*vm*fm*fm
        Trr=.5*du*du+dp*dp+dm*dm-V+K-da*da/(2*al)
        Ttt=-.5*du*du-dp*dp-dm*dm-V+K+da*da/(2*al)
        direct=np.gradient(Trr,r,edge_order=2)+2*(Trr-Ttt)/r
        record={'source':source,'stress_divergence_by_profile_differentiation_max_interior':float(np.max(np.abs(direct[2:-2]))),
            'surface_4piR3Trr':row['surface_stress'],'integrated_trace_box':row['trace_box_direct'],
            'tail_trace':row['I_E_tail'],'finite_box_trace_minus_surface':row['trace_box_direct']-row['surface_stress'],
            'analytic_tail_from_flux':row['R']**3*2*np.pi*row['boundary'][7]**2/al,'tail_from_volume_charge':row['I_E_tail'],
            'Robin_residual':row['a_robin_residual'],'Gauss_flux':row['gauss_boundary_flux'],'Gauss_volume':row['gauss_volume_integral']}
        out['boundary_checks'].append(record);emit('boundary',record)
    emit('completion',True)
if __name__=='__main__':main()
