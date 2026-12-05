#!/usr/bin/env python3
"""Prescribed R3 Friedrichs spectrum and sharp/smooth KK moment truncation.

Finite elements act on f with weighted stiffness and consistent mass. A
separate Dirichlet finite-difference Schrödinger discretization acts on psi.
Raw eigenvalues, including the numerical zero-mode error, are never patched.
"""
import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse
from scipy.linalg import eigh_tridiagonal
from scipy.sparse.linalg import eigsh
from scipy.special import exp1


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();cfg=json.loads(a.input.read_text())['R3'];out={}
    a.output.parent.mkdir(parents=True,exist_ok=True)
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
        print(json.dumps({'key':k,'value':v},sort_keys=True,allow_nan=False),flush=True)
    emit('scope',{'operator':'-(W f_y)_y = (lambda/kappa^2) W f',
        'domain':'finite weighted energy on (-y_c,y_c); no extra bulk scattering field',
        'massless_mode':'exact continuum f=constant; numerical eigenvalue retained separately',
        'source':'user-authorized localized matter operators, superseding theta-background fluctuation as the matter tower'})
    mp.mp.dps=70
    for eps_text in cfg['eps']:
        eps=float(eps_text);aa=eps/(1+eps);yc=np.arcsinh(1/np.sqrt(aa))
        meshes=[]
        for ne in cfg['fem_elements']:
            y=np.linspace(-yc,yc,ne+1);h=y[1]-y[0]
            nodes,weights=leggauss(cfg['gauss_points_per_element'])
            positions=(y[:-1,None]+y[1:,None])/2+h*nodes[None,:]/2
            t=aa*np.sinh(positions)**2;W=((1-t)/(1+t))**2
            phi0=(1-nodes)/2;phi1=(1+nodes)/2
            iw=(W@weights)*h/2
            m00=(W@(weights*phi0*phi0))*h/2
            m11=(W@(weights*phi1*phi1))*h/2
            m01=(W@(weights*phi0*phi1))*h/2
            stiffness=iw/h**2
            kd=np.r_[stiffness,0]+np.r_[0,stiffness]
            md=np.r_[m00,0]+np.r_[0,m11]
            K=sparse.diags([-stiffness,kd,-stiffness],[-1,0,1],format='csc')
            M=sparse.diags([m01,md,m01],[-1,0,1],format='csc')
            count=cfg['eigenvalues_per_mesh']
            values,vec=eigsh(K,k=count,M=M,sigma=-1e-8,which='LM',tol=2e-12,
                             v0=np.linspace(1,2,ne+1))
            order=np.argsort(values);values=values[order];vec=vec[:,order]
            residuals=[]
            for j in range(count):
                kv=K@vec[:,j];mv=M@vec[:,j]
                residuals.append(float(np.linalg.norm(kv-values[j]*mv)/(np.linalg.norm(kv)+abs(values[j])*np.linalg.norm(mv)+1)))
            row={'elements':ne,'lambda_over_kappa2':values.tolist(),'normalized_algebraic_residuals':residuals,
                 'constant_f_stiffness_residual_inf':float(np.max(np.abs(K@np.ones(ne+1)))),
                 'zero_mode_rayleigh_quotient':float(np.sum(K@np.ones(ne+1))/np.sum(M@np.ones(ne+1))),
                 'mass_norm_gram_max_difference':float(np.max(np.abs(vec.T@(M@vec)-np.eye(count))))}
            emit('eps_'+eps_text+'_FEM_'+str(ne),row);meshes.append(row)
        for ne in cfg['independent_FD_intervals']:
            y=np.linspace(-yc,yc,ne+1)[1:-1];h=2*yc/ne;t=np.sinh(y)**2
            V=-4*aa*(1+(2-3*aa)*t-2*aa*t*t)/((1+aa*t)**2*(1-aa*t))
            values=eigh_tridiagonal(2/h**2+V,-np.ones(ne-2)/h**2,select='i',
                                    select_range=(0,cfg['eigenvalues_per_mesh']-1),eigvals_only=True)
            emit('eps_'+eps_text+'_FD_'+str(ne),{'intervals':ne,'lambda_over_kappa2':values.tolist(),
                 'potential_min_max':[float(np.min(V)),float(np.max(V))],
                 'raw_difference_from_finest_FEM':(values-np.array(meshes[-1]['lambda_over_kappa2'])).tolist()})
        vals=np.array(meshes[-1]['lambda_over_kappa2'])
        indices=np.flatnonzero(vals>np.log(1e16))
        if not len(indices):
            emit('eps_'+eps_text+'_truncation_unresolved',{'computed_eigenvalues':len(vals),'criterion_reached':False})
            continue
        N=int(indices[0]);moment_rows=[]
        for nmodes in [N+1,2*N+1,4*N+1]:
            if nmodes>len(vals):continue
            # The first term is the supplied analytic zero mode; all measured
            # discretization errors remain visible above, rather than being edited.
            spectrum=[mp.mpf(0)]+[mp.mpf(str(x)) for x in vals[1:nmodes]]
            sharp=[];smooth=[]
            for x in spectrum:
                sharp.append(mp.mpf(1) if x==0 else mp.exp(-x)-x*mp.e1(x))
                def xlog(v):return mp.mpf(0) if v==0 else v*mp.log(v)
                smooth.append(xlog(x+2)-2*xlog(x+1)+xlog(x))
            moment_rows.append({'N_max':nmodes-1,'sharp_I1_sum_over_kappa2':mp.nstr(sum(sharp),50),
                                'smooth_n2_I1_sum_over_kappa2':mp.nstr(sum(smooth),50)})
        emit('eps_'+eps_text+'_KK_truncation',{'initial_N_max':N,'initial_exp_minus_lambda':float(np.exp(-vals[N])),
             'zero_mode_used_in_loop_moment':'analytic lambda0=0; numerical value not overwritten',
             'massless_scalar_EH_moment_sums':moment_rows,
             'heat_trace_samples':[{'s_kappa2':x,'sum_N':float(1+np.exp(-x*vals[1:N+1]).sum()),
                                    'sum_2N':float(1+np.exp(-x*vals[1:2*N+1]).sum())}
                                   for x in [1e-6,1e-4,0.01,1]],
             'y_c':float(yc),'mesh_pair_changes_first_20':[
                 {'coarse':meshes[j]['elements'],'fine':meshes[j+1]['elements'],
                  'fine_minus_coarse':(np.array(meshes[j+1]['lambda_over_kappa2'][:20])-np.array(meshes[j]['lambda_over_kappa2'][:20])).tolist()}
                 for j in range(len(meshes)-1)]})
    emit('coverage',{'eigenvalue_precision':'double precision discretizations; raw convergence and algebraic errors retained',
         'moment_precision':'70 decimal arithmetic on measured eigenvalues, not a claim of 70-digit eigenvalues',
         'full_nonlocal_KK_loop_kernels':'not computed by this spectrum script',
         'smooth_window_warning':'The exponential criterion at s*kappa^2=1 does not itself bound the integrated small-s tail.'})


if __name__=='__main__':main()
