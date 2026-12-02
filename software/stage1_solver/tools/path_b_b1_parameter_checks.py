#!/usr/bin/env python3
"""First-law tangents in regular branch coordinates at a frequency fold."""
import argparse,json,resource
from pathlib import Path
from path_b_b1_bvp import solve,encode

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);ar=p.parse_args();cfg=json.loads(ar.input.read_text())
    out={'base_commit':cfg['base_commit'],'rows':[],'raw_trials':[]}
    for request in cfg['states']:
        row=json.loads(Path(request['source']).read_text())['rows'][request['index']];delta=request['delta'];trials=[]
        for side in [-1,1]:
            if row['kind']=='charged':
                trial=solve(row['eta'],row['alpha'],row['wp'],wm=row['wm'],R=row['R'],previous=row,kind='charged',fixed_f0=row['fp0']+side*delta,free='wp')
            else:
                trial=solve(row['eta'],row['alpha'],row['wp'],wm=row['wm'],R=row['R'],previous=row,kind='partial',ratio=row['fm0']/row['fp0']+side*delta)
            trials.append(trial);out['raw_trials'].append(trial)
            ar.output.write_text(json.dumps(out,default=encode,indent=2)+'\n')
            print(json.dumps({'raw_trial':{k:v for k,v in trial.items() if k not in ['r','y']}},default=encode),flush=True)
            if trial['status']:raise RuntimeError('regular-coordinate tangent failed; raw emitted')
        qp=(trials[1]['Qp_hat']-trials[0]['Qp_hat'])/(2*delta);qm=(trials[1]['Qm_hat']-trials[0]['Qm_hat'])/(2*delta);dE=(trials[1]['E_hat']-trials[0]['E_hat'])/(2*delta)
        dw=(trials[1]['wp']-trials[0]['wp'])/(2*delta)
        result={'request':request,'kind':row['kind'],'eta':row['eta'],'w':row['wp'],'parameter':'fplus0' if row['kind']=='charged' else 'fminus0/fplus0','dQp_dparameter':qp,'dQm_dparameter':qm,'dE_dparameter':dE,'dw_dparameter':dw,'first_law_ratio':dE/(row['wp']*qp+row['wm']*qm),'dQ_dw':(qp+qm)/dw if dw else None}
        out['rows'].append(result);out['kernel_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
        ar.output.write_text(json.dumps(out,default=encode,indent=2)+'\n');print(json.dumps(result),flush=True)
if __name__=='__main__':main()
