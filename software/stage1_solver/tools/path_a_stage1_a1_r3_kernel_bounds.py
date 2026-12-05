#!/usr/bin/env python3
"""Full Euclidean bilayer kernel enclosures, with an infinite smooth KK tail.

The potential-comparison spectra give mesh bounds, not fitted eigenvalues.
The smooth tail is enclosed by elementary integrals of comparison quadratics.
Saved 70-digit zero-mode kernels are reused without re-integrating them.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
from scipy.integrate import quad_vec
from scipy.special import exp1
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations,weights,parse_fraction


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--brackets',type=Path,required=True);ap.add_argument('--axis',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();out={};mp.mp.dps=70
    brackets=json.loads(a.brackets.read_text());axis=json.loads(a.axis.read_text());eps=float(brackets['continuum_operands']['epsilon']);aa=eps/(1+eps)
    length=float(brackets['continuum_operands']['length_interval'][0]);weyl=(np.pi/length)**2;cut=80
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'key':k,'value':v},allow_nan=False),flush=True)
    def quadratic_integral(power,start,qa,qb,qc):
        t=start+qb/(2*qa);d=qc/qa-(qb/(2*qa))**2;ratio=d/(t*t)
        if abs(ratio)<.125:
            if power==1:return sum((-ratio)**j/(2*j+1) for j in range(24))/(qa*t)
            return sum((j+1)*(-ratio)**j/(2*j+3) for j in range(24))/(qa*qa*t**3)
        if d>0:root=math.sqrt(d);one=math.atan(root/t)/root
        else:root=math.sqrt(-d);one=math.atanh(root/t)/root
        if power==1:return one/qa
        return (one-t/(t*t+d))/(2*qa*qa*d)
    def tail_smooth(power,x,N=cut):
        # Physical n>N; n starts at zero for the exact ground state.
        # Lower eigen: a(n+1)^2-2. Upper eigen is bounded by the quadratic below.
        upper_b=4*weyl+8*aa;upper_c=weyl*(6+4/(N+1)+1/(N+1)**2)+8*aa
        lo=quadratic_integral(power,N+1,weyl,upper_b,upper_c+x+2)
        hi=quadratic_integral(power,N,weyl,2*weyl,weyl-2+x)
        return lo,hi
    def tail_sharp(x,N=cut):
        first=weyl*(N+2)**2-2+x;ratio=math.exp(-weyl*(2*N+5))
        return 0.,max(float(np.nextafter(0.,1.)),math.exp(-first)/(first*(1-ratio)))
    def I0(x,window):
        if window=='sharp':return exp1(x)
        return np.log1p(1/(x*(x+2)))
    def I1(x,window):
        x=np.asarray(x);result=np.empty_like(x);zero=x==0;positive=~zero
        if window=='sharp':
            result[zero]=1.;result[positive]=np.exp(-x[positive])-x[positive]*exp1(x[positive]);return result
        result[zero]=2*math.log(2);large=x>16;small=positive&~large
        xx=x[large];result[large]=sum((-1)**j*(2**(j+2)-2)/((j+1)*(j+2)*xx**(j+1)) for j in range(24))
        xx=x[small];result[small]=(xx+2)*np.log1p(1/(xx+1))-xx*np.log1p(1/xx)
        return result
    def interval_linear(coef,lower,upper):
        return sum(c*(lo if c>=0 else hi) for c,lo,hi in zip(coef,lower,upper)),sum(c*(hi if c>=0 else lo) for c,lo,hi in zip(coef,lower,upper))
    def scalar_interval(c,lo,hi):return (c*lo,c*hi) if c>=0 else (c*hi,c*lo)
    emit('tail_derivation',{'epsilon':eps,'positive_modes_retained':cut,'L':length,
        'potential_lower_bound':'V>=-2 for the specified eps; V+2=[2(1-t)^3+4*a^2*(3t-1)]/[(1+t)^2(1-t)]',
        'upper_trial_domain':'delta=L/(2(n+1)); convexity of t(y)=a^2*sinh(y)^2 gives 1-t(y_c-delta)>=1/(n+1); hence V<=8*a^2*(n+1) on the shortened interval.',
        'eigen_lower':'(pi*(n+1)/L)^2-2','eigen_upper':'pi^2*(n+1)^4/(L^2*n^2)+8*a^2*(n+1)',
        'quadratic_upper_for_n_above_N':'(pi/L)^2*n^2+[4*(pi/L)^2+8*a^2]*n+(pi/L)^2*(6+4/(N+1)+1/(N+1)^2)+8*a^2',
        'smooth_moment_bounds':'1/(x+2)<=I1_smooth(x)<=1/x; 1/(x+2)^2<=I0_smooth(x)<=1/x^2. Monotone sum/integral bounds enclose the infinite tail.',
        'mesh_scope':'Min-max comparison eigenvalue brackets plus their independent 80-digit node-count checks; floating quadrature estimates are reported separately from the variational enclosure.',
        'zero_mode_source':str(a.axis),'no_replayed_zero_mode_integrals':True})
    # Save tail-only convergence at N,2N,4N before applying population weights.
    for N in [20,40,80]:
        emit('tail_moment_enclosure_N'+str(N),{'I1_positive_tail':list(tail_smooth(1,0,N)),'I0_positive_tail_at_shift1':list(tail_smooth(2,1,N))})
    poprows=populations();qrows=axis['R1_Pop-S0_m0_axis']['rows'];qvalues=np.array([float(row['Q2_over_Lambda2']) for row in qrows])
    for mesh in [128,256,512,1024]:
        lower=np.array([max(0.,float(row['lower'])) for row in brackets['lower_eigen_brackets_N'+str(mesh)]['brackets'][1:cut+1]])
        upper=np.array([float(row['upper']) for row in brackets['upper_eigen_brackets_N'+str(mesh)]['brackets'][1:cut+1]])
        emit('physical_eigen_enclosure_N'+str(mesh),{'lower':lower.tolist(),'upper':upper.tolist(),'physical_zero_mode':0,'nonnegative_intersection':'The lower bound is intersected with the nonnegative spectrum proved by Q-dagger-Q; no measured eigenvalue is altered.'})
        for window,reg in [('sharp','R1'),('smooth','R2b2')]:
            moments={};eh={}
            for mass in ['0','0.01','0.1','0.5']:
                m2=float(mass)**2;tail=(tail_sharp(m2) if window=='sharp' else tail_smooth(1,m2))
                eh[mass]=(float(sum(I1(upper+m2,window)))+tail[0],float(sum(I1(lower+m2,window)))+tail[1])
                vals=[]
                for q in qvalues:
                    scale=1+q
                    def fun(alpha):
                        beta=1-2*alpha;x=m2+q*alpha*(1-alpha)
                        tail=tail_sharp(x) if window=='sharp' else tail_smooth(2,x)
                        lo=float(sum(I0(upper+x,window)))+tail[0];hi=float(sum(I0(lower+x,window)))+tail[1]
                        return 2*scale*np.array([lo,beta*beta*lo,beta**4*lo,hi,beta*beta*hi,beta**4*hi])
                    points=sorted({0.,.5,*[min(.5,v/q) for v in [1e-5,.001,.1,1,10,100,1000]]})
                    value,error=quad_vec(fun,0,.5,epsabs=2e-11,epsrel=2e-11,points=points,limit=1500)
                    value=value/scale;err=float(error/scale)
                    vals.append({'lower':(value[:3]-err).tolist(),'upper':(value[3:]+err).tolist(),'quadrature_error_estimate':err})
                moments[mass]=vals
                emit(window+'_mass'+mass+'_N'+str(mesh),{'positive_EH_enclosure':eh[mass],'curvature_beta_moment_enclosures':vals})
            for name,species in poprows:
                zero=axis[reg+'_'+name+'_axis'];AZ=float(zero['A_over_hLambda2']);aplus=mp.mpf(0);wp=[mp.mpf(0)]*3;rp=[mp.mpf(0)]*3
                mass=species[0][2]
                for spin,xi,m,n in species:
                    aa0,ww,rr=weights(spin,parse_fraction(xi));number=n*(2 if spin=='Dirac' else 1)
                    aplus+=number*aa0;wp=[v+number*w for v,w in zip(wp,ww)];rp=[v+number*r for v,r in zip(rp,rr)]
                    if spin=='Maxwell':
                        sa,sw,sr=weights('scalar',0);aplus+=n*sa;wp=[v+n*w for v,w in zip(wp,sw)];rp=[v+n*r for v,r in zip(rp,sr)]
                ap_lo,ap_hi=scalar_interval(float(aplus),*eh[mass]);Alo=AZ+ap_lo;Ahi=AZ+ap_hi;rows=[]
                for index,q in enumerate(qvalues):
                    zrow=zero['rows'][index];k2zero=float(zrow['K2_E_over_hLambda4']['real']);k0zero=float(zrow['K0s_E_over_hLambda4']['real']);mom=moments[mass][index]
                    Clo,Chi=interval_linear(list(map(float,wp)),mom['lower'],mom['upper']);Blo,Bhi=interval_linear(list(map(float,rp)),mom['lower'],mom['upper'])
                    rows.append({'Q2_over_kappa2':float(q),'K2_E_over_hkappa4_enclosure':[k2zero+q*ap_lo/2-q*q*Chi,k2zero+q*ap_hi/2-q*q*Clo],
                        'K0s_E_over_hkappa4_enclosure':[k0zero+q*ap_lo+6*q*q*Blo,k0zero+q*ap_hi+6*q*q*Bhi],
                        'positive_KK_C_over_h_enclosure':[Clo,Chi],'positive_KK_B_over_h_enclosure':[Blo,Bhi]})
                emit(window+'_'+name+'_N'+str(mesh),{'A_over_hkappa2_enclosure':[Alo,Ahi],'positive_tower_A1':mp.nstr(aplus,60),'positive_tower_beta_W':[mp.nstr(v,60) for v in wp],'positive_tower_beta_R':[mp.nstr(v,60) for v in rp],'rows':rows})
    emit('coverage',{'populations':16,'windows':2,'meshes':4,'axis_points':len(qvalues),'infinite_smooth_tail':'enclosed analytically; not exponentially truncated','complex_poles_and_real_time':'separate calculation'})


if __name__=='__main__':main()
