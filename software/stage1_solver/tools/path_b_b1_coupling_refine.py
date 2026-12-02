#!/usr/bin/env python3
"""Refine an observed coupling turn using its adjacent saved scan states."""
import argparse,json,resource
from pathlib import Path
from scipy.optimize import minimize_scalar
from path_b_b1_bvp import solve,encode

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text())
    rows=[x for x in json.loads(Path(cfg['source']).read_text())['rows'] if not x['status']]
    index=max(range(len(rows)),key=lambda j:rows[j]['alpha']);seed=rows[index]
    out={'base_commit':cfg['base_commit'],'raw_trials':[],'scan_maximum':{k:v for k,v in seed.items() if k not in ['r','y']}}
    def emit(key,value):
        out['kernel_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
        ar.output.write_text(json.dumps(out,default=encode,indent=2)+'\n');print(json.dumps({key:value},default=encode),flush=True)
    emit('scan_maximum',out['scan_maximum'])
    if index in [0,len(rows)-1]:raise RuntimeError('scan did not bracket a maximum; emitted before guard')
    bounds=(rows[index-1]['fp0'],rows[index+1]['fp0']);out['f0_bracket']=bounds
    def objective(F):
        row=solve(seed['eta'],seed['alpha'],seed['wp'],R=seed['R'],previous=seed,kind='charged',fixed_f0=F,free='alpha')
        out['raw_trials'].append(row);emit('raw_trial',{k:v for k,v in row.items() if k not in ['r','y']})
        if row['status']:raise RuntimeError('refinement BVP failed; raw state emitted')
        return -row['alpha']
    opt=minimize_scalar(objective,bounds=bounds,method='bounded',options={'xatol':2e-8})
    best=max(out['raw_trials'],key=lambda x:x['alpha']);out['refined_state']=best;out['optimizer']={'success':bool(opt.success),'message':str(opt.message),'central_amplitude':float(opt.x)}
    emit('coupling_turn_summary',{'optimizer':out['optimizer'],'f0_bracket':bounds,'state':{k:v for k,v in best.items() if k not in ['r','y']}})
if __name__=='__main__':main()
