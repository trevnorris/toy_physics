#!/usr/bin/env python3
"""Continuum Sturm--Liouville brackets from bounding step potentials.

Dirichlet comparison on the full interval supplies lower eigenvalues. Restrict
the form domain by one endpoint cell on each side, and bound the potential
above there, to supply upper eigenvalues. The singular endpoint is retained
in the lower comparison and excluded only in the variational upper trial
domain. Neither comparison replaces the physical operator.
"""
import argparse,json
from pathlib import Path
import numpy as np
import mpmath as mp
import sympy as s


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--epsilon',required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();out={};mp.mp.dps=120;mp.iv.dps=100
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    rat=s.Rational(a.epsilon);ar=rat/(1+rat);t=s.symbols('t');potential=4*(2*t*t+(3*ar-2)*t-ar)/((1+t)**2*(1-t))
    numerator=s.factor(s.together(s.diff(potential,t)).as_numer_denom()[0]);isolated=s.Poly(numerator,t).intervals(eps=s.Rational(1,10**75))
    def ivrat(v):return mp.iv.mpf(str(s.numer(v)))/mp.iv.mpf(str(s.denom(v)))
    aa=ivrat(ar);yc=mp.iv.ln(1/mp.iv.sqrt(aa)+mp.iv.sqrt(1/aa+1))
    def ends(v):return mp.mpf(v._mpi_[0]),mp.mpf(v._mpi_[1])
    def pv(x):return 4*(2*x*x+(3*aa-2)*x-aa)/((1+x)**2*(1-x))
    critical=[]
    for (lo,hi),mult in isolated:
        if hi>0 and lo<1:
            low=ivrat(lo);high=ivrat(hi);interval=mp.iv.mpf([low.a,high.b]);critical.append((interval,pv(interval)))
    length=float(sum(ends(2*yc))/2)
    emit('continuum_operands',{'epsilon':a.epsilon,'a_squared':str(ar),'V_in_t':str(potential),'t_definition':'a^2*sinh(y)^2; 0<=t<1',
        'critical_polynomial':str(numerator),'critical_root_intervals':[[str(lo),str(hi),mult] for (lo,hi),mult in isolated],
        'length_interval':[mp.nstr(x,95) for x in ends(2*yc)],'potential_interval_precision':100,
        'comparison':'V_lower<=V on full Dirichlet interval; V<=V_upper on the shortened Dirichlet trial interval. Min-max gives lambda_n(lower)<=lambda_n(physical)<=lambda_n(upper).',
        'zero_mode':'The physical lambda_0 is exactly 0. Comparison operators retain their own unmodified ground eigenvalues.'})
    def make_bounds(N):
        values=[]
        for j in range(N//2+1):
            if j==0:values.append(mp.iv.mpf(0))
            elif j==N//2:values.append(mp.iv.mpf(1))
            else:
                y=yc*(2*j)/N;sh=(mp.iv.exp(y)-mp.iv.exp(-y))/2;values.append(aa*sh*sh)
        lower=[];upper=[]
        for j,(left,right) in enumerate(zip(values[:-1],values[1:])):
            candidates=[pv(left)]
            if j+1<N//2:candidates.append(pv(right))
            for root,val in critical:
                if ends(root)[1]>=ends(left)[0] and ends(root)[0]<=ends(right)[1]:candidates.append(val)
            low=min(ends(v)[0] for v in candidates);lower.append(float(np.nextafter(float(low),-np.inf)))
            high=max(ends(v)[1] for v in candidates) if j+1<N//2 else mp.inf
            upper.append(float(np.nextafter(float(high),np.inf)))
        return np.array(lower[::-1]+lower),np.array(upper[-2::-1]+upper[:-1])
    def shoot(energies,pot,h,return_log=False):
        energies=np.atleast_1d(energies);psi=np.zeros_like(energies);der=np.ones_like(energies);counts=np.zeros_like(energies,dtype=int);logs=np.zeros_like(energies)
        for vv in pot:
            d=energies-vv;k=np.sqrt(abs(d));kh=k*h;osc=d>=0
            co=np.where(osc,np.cos(kh),np.cosh(kh));si=np.where(osc,np.sinc(kh/np.pi)*h,np.sinh(kh)/np.where(k==0,1,k))
            nxt=co*psi+si*der;nder=-d*si*psi+co*der
            counts+=(psi*nxt<0);scale=np.maximum(np.maximum(abs(nxt),abs(nder)),1e-200)
            psi=nxt/scale;der=nder/scale;logs+=np.log(scale)
        return (np.log(abs(psi))+logs) if return_log else (counts,psi)
    def eigenvalues(pot,h,count):
        ell=len(pot)*h;idx=np.arange(1,count+1);free=(idx*np.pi/ell)**2
        lo=free+np.min(pot)-1e-9;hi=free+np.max(pot)+1e-9
        # Every cell has oscillatory phase < pi in this spectral range, so its
        # endpoint sign change counts exactly its possible interior node.
        phase=float(np.sqrt(max(hi[-1]-np.min(pot),0))*h)
        if phase>=np.pi:raise RuntimeError('Step too wide for the explicit node-count rule')
        for iteration in range(52):
            mid=(lo+hi)/2;nodes,_=shoot(mid,pot,h);below=nodes<idx;lo=np.where(below,mid,lo);hi=np.where(below,hi,mid)
        return lo,hi,phase
    def interval_characteristic(energy,pot,h):
        iv=mp.iv
        ee=iv.mpf(str(energy));minimum=iv.mpf(float(np.min(pot)));k0=iv.sqrt(ee-minimum+1);phase=iv.mpf(0)
        for vv in pot:
            d=ee-iv.mpf(float(vv));dl,dh=ends(d)
            if dl>0:
                kk=iv.sqrt(d);co=iv.cos(kk*h);si=iv.sin(kk*h)/kk
            elif dh<0:
                kk=iv.sqrt(-d);ex=iv.exp(kk*h);co=(ex+1/ex)/2;si=(ex-1/ex)/(2*kk)
            else:
                x=d*h*h;co=sum((-x)**j/mp.factorial(2*j) for j in range(17));si=h*sum((-x)**j/mp.factorial(2*j+1) for j in range(17));error=ends(abs(x)**17/iv.mpf(mp.factorial(34)))[1];co+=iv.mpf([-error,error]);si+=h*iv.mpf([-error,error])
            left,right=ends(phase);center=iv.mpf(str((left+right)/2));radius=ends(abs(phase-center))[1];sn=iv.sin(center);cs=iv.cos(center);newpsi=co*sn+k0*si*cs;newder=-d*si*sn/k0+co*cs
            increment=iv.atan2(newpsi*cs-newder*sn,newpsi*sn+newder*cs)
            if ends(increment)[0]<=-ends(iv.pi)[0] or ends(increment)[1]>=ends(iv.pi)[0]:
                emit('ambiguous_phase_increment',{'energy':str(energy),'phase':[mp.nstr(x,95) for x in ends(phase)],'increment':[mp.nstr(x,95) for x in ends(increment)]});raise RuntimeError('The exact phase increment was not isolated.')
            sn=iv.sin(phase);cs=iv.cos(phase)
            # det(M)=1. This cancellation-preserving expression is the exact
            # squared norm of M*(sin(theta),cos(theta)); the angular derivative
            # is its reciprocal. It avoids Cartesian interval wrapping.
            norm2=1+si*si*(k0*k0-d)*cs*cs+si*si*(d*d/(k0*k0)-d)*sn*sn+2*co*si*(k0-d/k0)*sn*cs
            if ends(norm2)[0]<=0:
                emit('unresolved_phase_derivative',{'energy':str(energy),'norm_squared':[mp.nstr(x,95) for x in ends(norm2)]});raise RuntimeError('The interval phase derivative is not bounded.')
            propagated=ends(iv.mpf(str(radius))/norm2)[1];phase=center+increment+iv.mpf([-propagated,propagated])
        quotient=phase/iv.pi;loq,hiq=ends(quotient);lower=int(mp.floor(loq));upper=int(mp.floor(hiq));nodes=lower if lower==upper else None
        return nodes,[mp.nstr(x,95) for x in ends(phase)]
    for N in [4096,8192]:
        lower,upper=make_bounds(N);h=length/N;row={'intervals':N,'h':h,'lower_potential':lower.tolist(),'upper_potential_on_shortened_domain':upper.tolist()}
        emit('comparison_operators_'+str(N),row)
        for side,pot in [('lower',lower),('upper',upper)]:
            lo,hi,phase=eigenvalues(pot,h,81)
            # New meshes only. Outward interval phase propagation includes the
            # exact interval length and every transfer-roundoff contribution.
            checked=[]
            for n in range(81):
                center=mp.mpf(float((lo[n]+hi[n])/2));delta=mp.mpf('1e-8')*(1+abs(center));left=center-delta;right=center+delta
                nleft,fl=interval_characteristic(left,pot,2*yc/N);nright,fr=interval_characteristic(right,pot,2*yc/N)
                item={'n':n,'lower':mp.nstr(left,95),'upper':mp.nstr(right,95),'left_node_count':nleft,'right_node_count':nright,'left_phase_interval':fl,'right_phase_interval':fr};checked.append(item);emit(side+'_eigen_bracket_N'+str(N)+'_n'+str(n),item)
            emit(side+'_eigen_brackets_N'+str(N),{'maximum_cell_phase':phase,'brackets':checked,'working_dps':100,
                'rounding_scope':'Potential extrema, interval domain length, and all angular transfer steps are enclosed with outward interval arithmetic. Indexed nodes are inferred only when the whole final phase/pi interval lies between the same pair of integers.'})
            bad=[v for v in checked if v['left_node_count']!=v['n'] or v['right_node_count']!=v['n']+1]
            emit(side+'_node_count_discrepancies_N'+str(N),bad)
            if bad:raise RuntimeError('Independent high-precision node counts did not bracket the indexed spectrum; raw data retained')
    emit('tail_enclosures',{'lower_eigen_bound':'lambda_n >= (pi*(n+1)/L)^2-2 for the specified eps values; physical lambda_0=0',
        'upper_eigen_bound':'For any 0<delta<L/2, lambda_n <= (pi*(n+1)/(L-2*delta))^2 + max_[delta,L-delta] V.',
        'tail_rule':'I0_smooth and I1_smooth are positive decreasing Laplace integrals. Sum their values at upper eigen bounds for a lower tail bound and at lower eigen bounds for an upper tail bound.',
        'coverage':'New comparison spectra through n=80 at N4096 and N8192, with interval Sturm-phase verification. Original completed spectra and comparison runs are not replayed.'})


if __name__=='__main__':main()
