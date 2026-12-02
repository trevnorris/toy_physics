#!/usr/bin/env python3
"""Full discrete l=0 spectra including instantaneous Gauss elimination."""
import argparse,json,resource
from pathlib import Path
import numpy as np
from scipy.linalg import eig,eigvals
from path_b_b1_radial import stationary,observables,initial,laplacians

def enc(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    raise TypeError(type(x).__name__)

def spectrum(state,channel):
    r,h,u,f,a=state['r'],state['h'],state['u'],state['f'],state['a'];N=len(r)
    eta,w,alpha=state['eta'],state['w'],state['alpha']
    d2=laplacians(N,state['R'])[2].toarray();Id=np.eye(N);Z=np.zeros((N,N));diag=np.diag
    if channel=='opposite':
        # Frame frequency zero for the unoccupied species; D0^- = d_tau-i*a.
        K=d2-diag(u*u);A=np.block([[1j*diag(a),Id],[K,1j*diag(a)]])
        frequencies=1j*eigvals(A,check_finite=False)
        order=np.argsort(np.abs(frequencies));frequencies=frequencies[order]
        return {'signed_Omega_real':frequencies.real,'signed_Omega_imag':frequencies.imag,
            'Omega2_real':(frequencies**2).real,'Omega2_imag':(frequencies**2).imag,
            'max_abs_Im_Omega':float(np.max(np.abs(frequencies.imag))),
            'phase_zero_modes_from_broken_global_U1':0,'lowest_signed_modes':frequencies.real[:12]}
    v=w-a if channel=='breathing' else np.full(N,w)
    if channel=='symmetric':alpha=0.
    if channel=='antisymmetric':alpha=state.get('material_alpha',.01)
    K=d2-diag(u*u)
    # (-d_r^2)^-1 with regular origin and Coulomb Neumann for r*b outside.
    Green=h*np.minimum(r[:,None],r[None,:])
    Pb=2*alpha*Green@diag(f)
    fPb=diag(f)@Pb;vfPb=diag(v)@fPb
    if channel in ('symmetric','breathing'):
        Hu=-d2+diag((3*u*u-1)/(2*eta**2)+2*f*f)
        B=np.block([[Id,Z,Z],[Z,-diag(v),Id],[Z,K,diag(v)]])
        C=np.block([[-Hu,diag(-4*u*f),Z],[Z,diag(v)-fPb@diag(v),Id+fPb],
            [diag(-2*u*f),K-vfPb@diag(v),-diag(v)+vfPb]])
        phase=np.r_[np.zeros(N),r*f,r*v*f]
    else:
        B=np.block([[-diag(v),Id],[K,diag(v)]])
        C=np.block([[diag(v)-fPb@diag(v),Id+fPb],[K-vfPb@diag(v),-diag(v)+vfPb]])
        phase=np.r_[r*f,r*v*f]
    matrix=-B@C
    vals,vec=eig(matrix,check_finite=False)
    order=np.lexsort((np.abs(vals.imag),vals.real));vals=vals[order];vec=vec[:,order]
    zero_tol=5e-8;complex_tol=5e-7
    stable=np.where((vals.real>zero_tol)&(np.abs(vals.imag)<complex_tol))[0]
    unstable=np.where((vals.real<-zero_tol)&(np.abs(vals.imag)<complex_tol))[0]
    selection=int(unstable[0] if len(unstable) else stable[0]) if len(stable)+len(unstable) else None
    result={'Omega2_real':vals.real,'Omega2_imag':vals.imag,
        'lowest_positive_Omega2':vals.real[stable[:10]],'negative_Omega2':vals.real[unstable],
        'complex_Omega2':[[float(z.real),float(z.imag)] for z in vals if abs(z.imag)>=complex_tol],
        'numerical_zero_Omega2':[[float(z.real),float(z.imag)] for z in vals if abs(z)<zero_tol],
        'classification_tolerances':{'zero_Omega2':zero_tol,'imag_Omega2':complex_tol},
        'phase_kernel_residual_max':float(np.max(np.abs(B@phase))),
        'phase_zero_modes_from_broken_global_U1':1,
        'minimum_nonzero_Omega2':float(vals.real[selection]) if selection is not None else None,
        'max_Im_Omega':float(np.max(np.abs(np.sqrt(vals.astype(complex)).imag))),
        'matrix_dimension':len(vals)}
    if selection is not None:
        ev=vec[:,selection].real;ev/=np.max(np.abs(ev))
        result['selected_even_eigenvector']=ev;result['selected_Omega2']=float(vals[selection].real)
        result['selected_eigen_residual']=float(np.linalg.norm(matrix@ev-vals[selection]*ev)/np.linalg.norm(ev))
    return result

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args()
    cfg=json.loads(ar.input.read_text());out={'base_commit':cfg['base_commit'],'states':[]}
    for req in cfg['states']:
        row=json.loads(Path(req['source']).read_text())['rows'][req['index']]
        state=stationary(row,req['N'],req['R']);state['material_alpha']=row['alpha']
        uref,fref,aref=initial(row,state['r'])
        result={'source':req,'eta':row['eta'],'kind':row['kind'],'w':row['wp'],'N':req['N'],'R':req['R'],
            'newton_residual':state['newton_residual'],'newton_history':state['newton_history'],
            'profile_discrepancy_max':{'u':float(np.max(np.abs(state['u']-uref))),'f':float(np.max(np.abs(state['f']-fref))),'a':float(np.max(np.abs(state['a']-aref)))},
            'FD_integrals':observables(state),'BVP_integrals':{k:row[k] for k in ['E_hat','Q_hat','I_grad','I_pot','I_kin','I_E_box','I_E_tail','I_E_full']},'channels':{}}
        # Emit the independent stationary result before any convergence guard.
        out['states'].append(result);ar.output.parent.mkdir(parents=True,exist_ok=True)
        ar.output.write_text(json.dumps(out,default=enc,indent=2)+'\n')
        print(json.dumps({k:v for k,v in result.items() if k!='channels'},default=enc),flush=True)
        if state['newton_residual']>1e-8:raise RuntimeError('FD Newton residual; emitted before guard')
        channels=['symmetric','antisymmetric'] if row['kind']=='neutral' else ['breathing','opposite']
        for channel in channels:
            result['channels'][channel]=spectrum(state,channel)
            print(json.dumps({'channel':channel,**{k:v for k,v in result['channels'][channel].items() if k not in ['Omega2_real','Omega2_imag','selected_even_eigenvector','signed_Omega_real','signed_Omega_imag']}},default=enc),flush=True)
        result['background']={k:state[k] for k in ['r','u','f','a','h','eta','w','alpha']}
        out['kernel_hwm_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
        ar.output.write_text(json.dumps(out,default=enc,indent=2)+'\n')
    print(json.dumps({'completion':True,'kernel_hwm_bytes':out['kernel_hwm_bytes']}),flush=True)
if __name__=='__main__':main()
