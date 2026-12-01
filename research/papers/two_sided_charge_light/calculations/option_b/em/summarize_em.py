#!/usr/bin/env python3
"""Reduce the completed standard-Maxwell controls; no evolution or target tests.

Point-charge LW diagnostics are separately labeled approximations for Gaussian
supports and nonrelativistic assigned support mass. The torus cross-check itself
requires no open-space comparator or self-mass approximation.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def interpolate(times, positions, velocities, t):
    """Piecewise cubic Hermite position and analytic derivative at recorded times."""
    j=min(max(int(np.searchsorted(times,t,side='right')-1),0),len(times)-2)
    h=times[j+1]-times[j];u=(t-times[j])/h
    x=((2*u**3-3*u**2+1)*positions[j]+(u**3-2*u**2+u)*h*velocities[j]
       +(-2*u**3+3*u**2)*positions[j+1]+(u**3-u**2)*h*velocities[j+1])
    v=((6*u*u-6*u)*positions[j]/h+(3*u*u-4*u+1)*velocities[j]
       +(-6*u*u+6*u)*positions[j+1]/h+(3*u*u-2*u)*velocities[j+1])
    return x,v


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    cfg=json.loads(a.input.read_text());root=a.input.resolve().parents[3];rows=[];inputs={}
    execution_path=root/cfg['execution_status_file'];execution=json.loads(execution_path.read_text());inputs[cfg['execution_status_file']]=sha(execution_path)
    if execution.get('problems'):raise ValueError('Execution provenance has unresolved structural/containment problems')
    execution_rows={r['name']:r for r in execution['records']}
    def emit(**r):rows.append(r);print(json.dumps(r,allow_nan=True),flush=True)
    for name,path in cfg['runs'].items():
        f=root/path;d=json.loads(f.read_text());inputs[path]=sha(f)
        if d['status']!='completed':raise ValueError('Input control is not complete: '+name)
        process=execution_rows[name]
        if process['result_sha256']!=inputs[path]:raise ValueError('Execution record does not pin this completed output: '+name)
        emit(test='execution_status',name=name,numerical_completion=process['numerical_completion'],process_status=process['process_status'],guard_child_exit_code=process['guard_child_outcome']['exitCode'],guard_outer_outcome=process['guard_outer_outcome'],observed_outer_launcher=process['observed_outer_launcher'],scope=process['interpretation'])
        physical=d['config']['physical'];samples=[r for r in d['rows'] if r['test']=='sample'];setup=next(r for r in d['rows'] if r['test']=='setup')
        t=np.array([s['t'] for s in samples]);X=np.array([s['X'] for s in samples]);vel=np.array([s['velocity'] for s in samples])
        q=np.array(physical['charges']);eps=physical['epsilon'];L=physical['L'];c=setup['c_gamma'];mass=np.array(physical['body_masses'])+np.array(setup['EM_mass_open_benchmark'])
        emit(test='inventory',name=name,L=L,N=physical['N'],dx=L/physical['N'],dt=setup['dt'],sample_times=t.tolist(),
             source_result=path,source_result_sha256=inputs[path],source_script_sha256=d['source_sha256'])
        for row in d['rows']:
            if row['test']=='frozen_dual_comparison':emit(name=name,**row)
        local=[]
        for s in samples:
            if not cfg['window'][0]<=s['t']<=cfg['window'][1]:continue
            now=s['t'];xx=np.asarray(s['X']);vv=np.asarray(s['velocity']);acc=np.asarray(s['acceleration']);uniform=np.asarray(s['uniform_E']);n=(xx[1]-xx[0])/np.linalg.norm(xx[1]-xx[0]);dist=np.linalg.norm(xx[1]-xx[0])
            for body in range(2):
                partner=1-body
                def delay(tr):
                    xr,_=interpolate(t,X[:,partner],vel[:,partner],tr)
                    return now-tr-np.linalg.norm(xx[body]-xr)/c
                lo,hi=0.,now
                if delay(lo)<=0:
                    raise ValueError('Late-window point comparator needs pre-initial source history')
                for unused in range(80):
                    mid=(lo+hi)/2
                    if delay(mid)>0:lo=mid
                    else:hi=mid
                    if mid==lo and np.nextafter(lo,np.inf)>=hi:break
                tr=(lo+hi)/2;xr,vr=interpolate(t,X[:,partner],vel[:,partner],tr);dr=xx[body]-xr;R=np.linalg.norm(dr);nh=dr/R;beta=float(nh@vr/c)
                factor=(dist/R)**2*(1-float(vr@vr)/c**2)/(1-beta)**2
                fpoint=q[body]*q[partner]/(4*np.pi*eps)*factor*(xx[body]-xx[partner])/dist**3
                fstatic=np.array(s['instantaneous_partner_static_force'])[body]
                frozen=np.array(s['frozen_partner_static_force'])[body]
                dr0=xx[body]-X[0,partner];point0=q[body]*q[partner]*dr0/(4*np.pi*eps*np.linalg.norm(dr0)**3)
                images=frozen-point0
                ar=float(acc[body]@n);au=float(q[body]*uniform@n/mass[body]);point_a=float(fpoint@n/mass[body]);box_a=float(fstatic@n/mass[body])*factor;image_a=float((fpoint+images)@n/mass[body]);partner_force=np.array(s['electric_force_by_source'])[body,partner]+np.array(s['magnetic_force_by_source'])[body,partner]
                r=dict(test='LW_diagnostic',name=name,L=L,body=body+1,t=now,t_ret=tr,retarded_equation_residual=float(delay(tr)),R_ret=float(R),LW_factor=float(factor),uniform_E=uniform.tolist(),uniform_E_times_volume=(uniform*L**3).tolist(),
                       uniform_opposition_percent_static=float(-100*q[body]*(uniform@n)/(fstatic@n)),
                       live_over_open_point_LW=float(ar/point_a),live_over_open_point_LW_plus_uniform=float(ar/(point_a+au)),
                       live_over_box_rescaled_LW=float(ar/box_a),live_over_box_rescaled_LW_plus_uniform=float(ar/(box_a+au)),
                       live_over_source_frozen_image_LW=float(ar/image_a),live_over_source_frozen_image_LW_plus_uniform=float(ar/(image_a+au)),
                       partner_force_over_open_point_LW=float((partner_force@n)/(fpoint@n)),
                       source_speed_over_c=float(np.linalg.norm(vr)/c),target_speed_over_c=float(np.linalg.norm(vv[body])/c),
                       source_transverse_velocity=float(np.linalg.norm(vr-nh*(nh@vr))))
                emit(**r);local.append(r)
        for body in [1,2]:
            ss=[r for r in local if r['body']==body]
            r=dict(test='window',name=name,L=L,N=physical['N'],body=body,window=cfg['window'],sample_times=[x['t'] for x in ss],statistic='arithmetic mean of pointwise ratios over integer samples; no fit or image correction of evolved fields')
            for key in ['live_over_open_point_LW','live_over_open_point_LW_plus_uniform','live_over_box_rescaled_LW','live_over_box_rescaled_LW_plus_uniform','live_over_source_frozen_image_LW','live_over_source_frozen_image_LW_plus_uniform','partner_force_over_open_point_LW']:
                r[key+'_mean']=float(np.mean([x[key] for x in ss]))
                r[key+'_minus_one_mean']=r[key+'_mean']-1
            for key in ['uniform_opposition_percent_static']:
                r[key+'_min']=min(x[key] for x in ss);r[key+'_max']=max(x[key] for x in ss)
            emit(**r)
        final=samples[-1]
        emit(test='box_endpoint',name=name,L=L,N=physical['N'],dx=L/physical['N'],t=final['t'],uniform_E=final['uniform_E'],uniform_E_times_volume=(np.array(final['uniform_E'])*L**3).tolist(),dipole_displacement=np.sum(q[:,None]*(np.asarray(final['X'])-X[0]),axis=0).tolist(),separation=final['separation'])
    e1=[r for r in rows if r['test']=='box_endpoint' and r['name'].startswith('e1_')]
    for a1,a2 in zip(e1,e1[1:]):
        efirst=abs(a1['uniform_E'][0]);esecond=abs(a2['uniform_E'][0]);factor=(a1['L']/a2['L'])**3
        emit(test='box_pair',first=a1['name'],second=a2['name'],uniform_E_magnitude_ratio=esecond/efirst,inverse_volume_ratio=factor,
             uniform_effective_power=-math.log(esecond/efirst)/math.log(a2['L']/a1['L']),dipole_displacement_ratio=abs(a2['dipole_displacement'][0]/a1['dipole_displacement'][0]),
             identity='E0=-dipole_displacement/(epsilon L^3); trajectory-dependent dipole prevents exact L^-3 scaling between freely evolving runs')
    result={'review':'author-written post-baseline supplement reduction; not yet independently reviewed','input_sha256':inputs,'source_sha256':sha(__file__),'config_sha256':sha(a.input),'config':cfg,
            'scope':'Independent torus E,B dynamics are compared directly to frozen dual trajectories. Separate point-charge LW diagnostics use cubic-Hermite interpolation of the integer-time output and a bracketed retarded-time solve; finite Gaussian self-force, support acceleration, initial periodic images and nonrelativistic dressed-mass approximation remain. No target or convergence trend is asserted.', 'rows':rows}
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2,allow_nan=True)+'\n')
    def finite(x):
        if isinstance(x,float):return math.isfinite(x)
        if isinstance(x,dict):return all(finite(v) for v in x.values())
        if isinstance(x,list):return all(finite(v) for v in x)
        return True
    if not finite(rows):raise FloatingPointError('Nonfinite diagnostics emitted and saved before failure')
if __name__=='__main__':main()
