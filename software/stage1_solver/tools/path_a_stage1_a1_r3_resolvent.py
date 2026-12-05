#!/usr/bin/env python3
"""Smooth KK EH moment from a resolvent trace, without a low-mode cutoff.

Use the consistent Dirichlet finite-difference factorization with the exact
positive ground-state samples b_i: diagonal=(b_(i-1)+b_(i+1))/(h^2 b_i),
off-diagonal=-1/h^2. This converges to -d_y^2+b''/b and has the supplied
ground state algebraically. It changes no continuum potential or eigenvalue.

The exact identity I1_smooth(lambda)=integral_0^2 triangle(v)/(lambda+v) dv
turns the complete discrete spectrum into a linear-time determinant derivative.
Mesh and quadrature refinement are reported independently.
"""
import argparse
import json
from pathlib import Path
import mpmath as mp


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--epsilon',required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();a.output.parent.mkdir(parents=True,exist_ok=True);out={};mp.mp.dps=50
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps({'key':k,'value':v},sort_keys=True),flush=True)
    def trace(diagonal,off2,v):
        pivot=diagonal[0]+v;derivative=mp.mpf(1);answer=derivative/pivot
        for d in diagonal[1:]:
            newderivative=1+off2*derivative/pivot**2
            pivot=d+v-off2/pivot;derivative=newderivative
            answer+=derivative/pivot
        return answer
    N=32;length=mp.mpf(2);h=length/N;v=mp.mpf(1)/7
    diagonal=[2*mp.cos(mp.pi/N)/h**2]*(N-1)
    spectral=sum(1/(4/h**2*(mp.sin(j*mp.pi/(2*N))**2-mp.sin(mp.pi/(2*N))**2)+v) for j in range(1,N))
    determinant=trace(diagonal,1/h**4,v)
    emit('trace_instrument_comparison',{'preparation':'sine ground state on a length-2 interval; N=32; shift=1/7',
        'explicit_discrete_eigenvalue_sum':mp.nstr(spectral,48),'determinant_derivative':mp.nstr(determinant,48),
        'difference':mp.nstr(determinant-spectral,12)})
    eps=mp.mpf(a.epsilon);aa=eps/(1+eps);yc=mp.asinh(1/mp.sqrt(aa))
    quads={}
    for order in (32,64):
        nodes,weights=mp.gauss_quadrature(order,'legendre')
        quads[order]=[(nodes[j],weights[j]) for j in range(order)]
    emit('scope',{'epsilon':a.epsilon,'y_c':mp.nstr(yc,48),'working_dps':50,
        'identity':'sum_n I1(lambda_n)=integral_0^1 v Tr(H+v)^-1 dv + integral_1^2 (2-v) Tr(H+v)^-1 dv',
        'analytic_zero_mode_part':mp.nstr(2*mp.log(2),48),
        'discretization':'Ground-state factorized Dirichlet finite difference; continuum operator unaltered',
        'claim_limit':'Continuum estimates require the recorded mesh refinement; no finite mesh is called an exact continuum spectrum.'})
    for N in [512,1024,2048,4096,8192]:
        h=2*yc/N
        b=[mp.mpf(0)]
        for j in range(1,N):
            y=yc*(mp.mpf(2)*j/N-1);t=aa*mp.sinh(y)**2
            b.append((1-t)/(1+t))
        b.append(mp.mpf(0))
        diagonal=[(b[j-1]+b[j+1])/(h*h*b[j]) for j in range(1,N)]
        off2=1/h**4
        residual=max(abs(diagonal[j-1]*b[j]-(b[j-1]+b[j+1])/h**2) for j in range(1,N))
        emit('grid_'+str(N),{'intervals':N,'ground_state_residual_inf':mp.nstr(residual,12),
             'diagonal_min':mp.nstr(min(diagonal),24),'off_diagonal':mp.nstr(-1/h**2,24)})
        for order in ([32,64] if N==8192 else [32]):
            positive=mp.mpf(0)
            for x,w in quads[order]:
                low=(x+1)/2;high=(x+3)/2
                positive+=w/2*(low*(trace(diagonal,off2,low)-1/low)
                               +(2-high)*(trace(diagonal,off2,high)-1/high))
            value=positive+2*mp.log(2)
            emit('moment_N'+str(N)+'_q'+str(order),{'intervals':N,'quadrature_order':order,
                 'smooth_I1_sum_over_kappa2':mp.nstr(value,48),
                 'positive_mode_contribution':mp.nstr(positive,48)})
            if not mp.isfinite(value):raise RuntimeError('Nonfinite resolvent moment; raw output retained')
    emit('coverage',{'smooth_scalar_massless_EH_moment':'complete discrete resolvent trace with mesh/quadrature refinement',
         'full_nonlocal_KK_form_factors':'not evaluated in this script','Wolfram_independent_resolvent':'outstanding'})


if __name__=='__main__':main()
