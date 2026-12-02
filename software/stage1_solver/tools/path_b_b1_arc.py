#!/usr/bin/env python3
"""Pseudo-arclength continuation in full radial profiles and physical frequency."""
import argparse,json,resource
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp,simpson,cumulative_trapezoid
from scipy.special import expit,logit
from path_b_b1_bvp import ode,measure,encode

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args()
    cfg=json.loads(ar.input.read_text());source=json.loads(Path(cfg['source']).read_text())['rows']
    old,prev=[source[i] for i in cfg['seed_indices']];R=prev['R'];eta=prev['eta'];alpha=prev['alpha'];wm=prev['wm']
    out={'base_commit':cfg['base_commit'],'rows':[],'method':'profile-frequency pseudo-arclength; w=expit(parameter) only enforces 0<w<1 during Newton'}
    for step in range(cfg['max_steps']):
        r=np.linspace(0,R,1601)
        yprev=np.array([np.interp(r,prev['r'],z) for z in prev['y']]);yold=np.array([np.interp(r,old['r'],z) for z in old['y']])
        tangent=yprev-yold;tw=prev['wp']-old['wp'];scale=np.sqrt(simpson(np.sum(tangent[[0,2,6]]**2,axis=0),x=r)+tw*tw)
        tangent/=scale;tw/=scale;ds=cfg['step_size']
        def fields(x,values):return np.array([np.interp(x,r,z) for z in values])
        def fun(x,y,p):
            w=float(expit(p[0]));base=ode(x,y[:8],[],eta,alpha,w,wm)
            tangent_at=fields(x,tangent);old_at=fields(x,yprev)
            arc=np.sum((y[[0,2,6]]-old_at[[0,2,6]])*tangent_at[[0,2,6]],axis=0)
            return np.vstack([base,arc])
        def bc(left,right,p):
            w=float(expit(p[0]));u,du,fp,dp,fm,dm,a,da=right[:8];k=np.sqrt(1-w*w);km=np.sqrt(1-wm*wm);C=R*a
            return np.array([left[1],left[3],left[5],left[7],du+(1/eta+1/R)*(u-1),
                dp+(k+(1+w*C/k)/R)*fp,dm+(km+(1-wm*C/km)/R)*fm,R*da+a,
                left[8],right[8]+(w-prev['wp'])*tw-ds])
        guess=yprev+ds*tangent
        arcguess=cumulative_trapezoid(np.sum((guess[[0,2,6]]-yprev[[0,2,6]])*tangent[[0,2,6]],axis=0),x=r,initial=0)
        guess=np.vstack([guess,arcguess]);wguess=prev['wp']+ds*tw
        S=np.diag([0,-2,0,-2,0,-2,0,-2,0]);sol=solve_bvp(fun,bc,r,guess,p=[logit(wguess)],S=S,tol=2e-9,max_nodes=50000)
        w=float(expit(sol.p[0]));full_sol=sol.sol;sol.sol=lambda x:full_sol(x)[:8];sol.y=sol.y[:8]
        row=measure(sol,eta,alpha,w,wm,R,2e-9,'charged');row['arc_step']=step;row['arc_step_size']=ds
        out['rows'].append(row);out['kernel_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
        ar.output.write_text(json.dumps(out,default=encode,indent=2)+'\n')
        print(json.dumps({k:v for k,v in row.items() if k not in ['r','y']},default=encode),flush=True)
        if row['status']:raise RuntimeError('arclength method failed; raw state retained; do not retry automatically')
        old,prev=prev,row
        if w>cfg['stop_frequency']:break
    print(json.dumps({'completion':True,'kernel_hwm_bytes':out['kernel_hwm_bytes']}),flush=True)
if __name__=='__main__':main()
