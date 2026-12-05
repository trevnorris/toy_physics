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
    ap=argparse.ArgumentParser();ap.add_argument('--epsilon',required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();out={};mp.mp.dps=80;mp.iv.dps=65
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
        'length_interval':[mp.nstr(x,75) for x in ends(2*yc)],'potential_interval_precision':65,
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
    def mp_characteristic(energy,pot,h):
        psi=mp.mpf(0);der=mp.mpf(1);nodes=0;lastsign=0
        for vv in pot:
            d=energy-mp.mpf(float(vv));k=mp.sqrt(abs(d))
            if d>=0:co=mp.cos(k*h);si=h if k==0 else mp.sin(k*h)/k
            else:co=mp.cosh(k*h);si=mp.sinh(k*h)/k
            nxt=co*psi+si*der;nder=-d*si*psi+co*der
            sign=mp.sign(nxt)
            if sign and lastsign and sign!=lastsign:nodes+=1
            if sign:lastsign=sign
            scale=max(abs(nxt),abs(nder));psi=nxt/scale;der=nder/scale
        return nodes,psi
    for N in [128,256,512,1024]:
        lower,upper=make_bounds(N);h=length/N;row={'intervals':N,'h':h,'lower_potential':lower.tolist(),'upper_potential_on_shortened_domain':upper.tolist()}
        emit('comparison_operators_'+str(N),row)
        for side,pot in [('lower',lower),('upper',upper)]:
            lo,hi,phase=eigenvalues(pot,h,81)
            # Explicit wider enclosures are independently checked using 80-digit
            # transfer matrices and node counts at both bracket endpoints.
            checked=[]
            for n in range(81):
                center=mp.mpf(float((lo[n]+hi[n])/2));delta=mp.mpf('1e-8')*(1+abs(center));left=center-delta;right=center+delta
                nleft,fl=mp_characteristic(left,pot,mp.mpf(h));nright,fr=mp_characteristic(right,pot,mp.mpf(h))
                checked.append({'n':n,'lower':mp.nstr(left,65),'upper':mp.nstr(right,65),'left_node_count':nleft,'right_node_count':nright,'left_characteristic_scaled':mp.nstr(fl,20),'right_characteristic_scaled':mp.nstr(fr,20)})
            emit(side+'_eigen_brackets_N'+str(N),{'maximum_cell_phase':phase,'brackets':checked,'working_dps':80,
                'rounding_scope':'Potential extrema were enclosed with interval arithmetic before outward binary64 conversion. Transfer verification uses arbitrary precision; interval propagation of transfer roundoff is not claimed.'})
            bad=[v for v in checked if v['left_node_count']!=v['n'] or v['right_node_count']!=v['n']+1]
            emit(side+'_node_count_discrepancies_N'+str(N),bad)
            if bad:raise RuntimeError('Independent high-precision node counts did not bracket the indexed spectrum; raw data retained')
    emit('tail_enclosures',{'lower_eigen_bound':'lambda_n >= (pi*(n+1)/L)^2-2 for the specified eps values; physical lambda_0=0',
        'upper_eigen_bound':'For any 0<delta<L/2, lambda_n <= (pi*(n+1)/(L-2*delta))^2 + max_[delta,L-delta] V.',
        'tail_rule':'I0_smooth and I1_smooth are positive decreasing Laplace integrals. Sum their values at upper eigen bounds for a lower tail bound and at lower eigen bounds for an upper tail bound.',
        'coverage':'Comparison spectra through n=80 with four mesh refinements. The full KK kernel evaluation uses these preserved bounds separately.'})


if __name__=='__main__':main()
