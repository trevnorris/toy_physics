#!/usr/bin/env python3
"""Four-dimensional regulator/population Euclidean kernels from full weights.

Adaptive parameter quadrature precedes root finding. Independent 60-digit
parameter integrals check selected axis points. No completed job is replayed.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq
from scipy.special import exp1
import mpmath as mp


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();out={}
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'key':k,'value':v},allow_nan=False),flush=True)
    def xlog(x):return 0. if x==0 else x*math.log(x)
    def regulator(reg,m):
        r=m*m
        if reg=='R1':return None
        if reg=='R2a':
            masses=np.array([r,2.,4.,6.]);co=np.r_[1.,np.linalg.solve(np.array([[1,1,1],[2,4,6],[4,16,36]],float),-np.array([1,r,r*r]))]
        else:
            n=int(reg[-1]);masses=r+np.arange(n+1);co=np.array([(-1)**j*math.comb(n,j) for j in range(n+1)])
        return masses,co
    def moments(reg,m):
        if reg=='R1':return 1. if m==0 else math.exp(-m*m)-m*m*exp1(m*m)
        masses,co=regulator(reg,m);return sum(c*xlog(x) for c,x in zip(co,masses))
    def integrals(reg,m,q):
        spec=regulator(reg,m)
        def fun(alpha):
            t=alpha*(1-alpha);x=m*m+t*q
            if reg=='R1':v=exp1(x);dv=-math.exp(-x)/x
            elif reg=='R2b2':v=math.log1p(1/(x*(x+2)));dv=-2/(x*(x+1)*(x+2))
            elif reg=='R2b3':
                # Ratio equals 1+(2x+3)/(x*(x+2)^3), avoiding large-x log cancellation.
                v=math.log1p((2*x+3)/(x*(x+2)**3));dv=-6/(x*(x+1)*(x+2)*(x+3))
            else:
                masses,co=spec;y=masses+t*q
                # At large q, cancel the first two Taylor terms algebraically.
                base=y[-1]
                if base>64:
                    shifts=(masses-masses[-1])/base
                    v=-sum(c*(math.log1p(d)-d+d*d/2) for c,d in zip(co,shifts))
                    dv=-sum(c*(-d**3/(1+d)) for c,d in zip(co,shifts))/base
                else:v=-np.dot(co,np.log(y));dv=-np.dot(co,1/y)
            return 2*np.array([v,t*v,t*t*v,t*dv,t*t*dv,t*t*t*dv])
        points=sorted({0.,.5,*[min(.5,x/q) for x in [1e-5,.001,.1,1,10]]})
        value,error=quad_vec(fun,0,.5,epsabs=2e-13,epsrel=2e-12,points=points,limit=1000)
        return value,float(error)
    def weights(spin,xi=0.):
        if spin=='scalar':return (1/6-xi,np.array([1/24,-1/3,2/3]),np.array([xi*xi/2-1/72,1/9-xi,5/18]))
        if spin=='Dirac':return (1/3,np.array([1/12,1/3,-8/3]),np.array([-1/36,7/18,-10/9]))
        return (-2/3,np.array([-1/6,4/3,4/3]),np.array([1/18,-4/9,5/9]))
    populations=[]
    for m in [0.,.01,.1,.5]:populations.append(('Pop-S0_m'+str(m),[('scalar',0.,m,1)]))
    for xi in [-.5,1/12,1/6]:
        for m in [0.,.1]:populations.append(('Pop-Sxi_xi'+str(xi)+'_m'+str(m),[('scalar',xi,m,1)]))
    for m in [0.,.1]:populations.append(('Pop-D_m'+str(m),[('Dirac',0.,m,1)]))
    populations.extend([('Pop-M',[('Maxwell',0.,0.,1)]),('Pop-PathB',[('scalar',0.,0.,5),('Maxwell',0.,0.,1)]),('Pop-Mix1',[('scalar',0.,0.,4),('Dirac',0.,0.,1),('Maxwell',0.,0.,1)]),('Pop-Mix2',[('scalar',0.,0.,10),('Dirac',0.,0.,1),('Maxwell',0.,0.,1)])])
    qs=np.logspace(-6,6,145);cache={}
    def integral(reg,m,q):
        key=(reg,m,float(q))
        if key not in cache:cache[key]=integrals(reg,m,float(q))
        return cache[key]
    def evaluate(reg,species,q):
        AA=CC=BB=CP=BP=0.;err=0.
        for spin,xi,m,number in species:
            aa,w,r=weights(spin,xi);vals,e=integral(reg,m,q);AA+=number*aa*moments(reg,m)
            CC+=number*np.dot(w,vals[:3]);BB+=number*np.dot(r,vals[:3]);CP+=number*np.dot(w,vals[3:]);BP+=number*np.dot(r,vals[3:]);err+=number*e
        return {'A_over_hLambda2':AA,'C_over_h':CC,'B_over_h':BB,'K2_E_over_hLambda4':q*(AA/2-q*CC),'K0s_E_over_hLambda4':q*(AA+6*q*BB),
            'dK2_dQ2':AA/2-2*q*CC-q*q*CP,'dK0s_dQ2':AA+12*q*BB+6*q*q*BP,'parameter_quadrature_error_norm':err}
    emit('scope',{'regulators':['R1','R2a','R2b2','R2b3'],'h':'hbar*c/(32*pi^2)','points':len(qs),'populations':[{'name':name,'species':sp} for name,sp in populations],
        'source':'Polynomial weights exactly reduced from the saved nonlocal heat form factors; no local expansion substituted.',
        'monotonicity_scope':'Derivative samples and bracketed crossings; isolated even-multiplicity zeros are not excluded by sampling alone.'})
    for reg in ['R1','R2a','R2b2','R2b3']:
        for name,species in populations:
            rows=[{'Q2_over_Lambda2':float(q),**evaluate(reg,species,q)} for q in qs]
            emit(reg+'_'+name+'_axis',rows)
            zeros=[];turns=[]
            for channel,key,dkey in [('spin2','K2_E_over_hLambda4','dK2_dQ2'),('spin0','K0s_E_over_hLambda4','dK0s_dQ2')]:
                for low,high in zip(rows[:-1],rows[1:]):
                    if low[key]*high[key]<0:
                        root=brentq(lambda q:evaluate(reg,species,q)[key],low['Q2_over_Lambda2'],high['Q2_over_Lambda2'],xtol=1e-12,rtol=1e-13)
                        raw=evaluate(reg,species,root);deriv=raw[dkey]*(1 if channel=='spin2' else -1)
                        zeros.append({'channel':channel,'Q2_over_Lambda2':root,'z_over_Lambda2':-root,'residue_times_hLambda2':1/deriv,'raw_evaluation':raw})
                    if low[dkey]*high[dkey]<0:
                        root=brentq(lambda q:evaluate(reg,species,q)[dkey],low['Q2_over_Lambda2'],high['Q2_over_Lambda2'],xtol=1e-12,rtol=1e-13)
                        turns.append({'channel':channel,'Q2_over_Lambda2':root,'raw_evaluation':evaluate(reg,species,root)})
            emit(reg+'_'+name+'_axis_features',{'sign_crossing_zeros':zeros,'derivative_crossings':turns,'static_potential_if_zero':'oscillatory/boundary-prescription-dependent; no decaying Yukawa assignment' if zeros else 'no sampled sign crossing; global zero exclusion still requires analytic or contour evidence'})
    # Different quadrature engine and precision at widely separated axis points.
    mp.mp.dps=60
    for reg in ['R1','R2a','R2b2','R2b3']:
        for mtext in ['0','0.01','0.1','0.5']:
            m=mp.mpf(mtext)
            for qtext in ['0.000001','1','1000000']:
                q=mp.mpf(qtext)
                if reg=='R2a':
                    mats=[m*m,mp.mpf(2),mp.mpf(4),mp.mpf(6)];co=[mp.mpf(1),-(m*m-4)*(m*m-6)/8,(m*m-2)*(m*m-6)/4,-(m*m-2)*(m*m-4)/8]
                elif reg!='R1':
                    n=int(reg[-1]);mats=[m*m+j for j in range(n+1)];co=[(-1)**j*math.comb(n,j) for j in range(n+1)]
                def fun(alpha,j):
                    t=alpha*(1-alpha);x=m*m+t*q
                    if x==0:return mp.mpf(0)
                    if reg=='R1':v=mp.e1(x)
                    else:v=-sum(c*mp.log(vv+t*q) for c,vv in zip(co,mats))
                    return 2*t**j*v
                splits=sorted({mp.mpf(0),mp.mpf('.5'),*[min(mp.mpf('.5'),mp.mpf(x)/q) for x in ['.00001','.001','.1','1','10']]})
                vals=[mp.quad(lambda alpha:fun(alpha,j),splits) for j in range(3)]
                low,_=integral(reg,float(m),float(q))
                emit('high_precision_'+reg+'_m'+mtext+'_q'+qtext,{'moments':[mp.nstr(v,58) for v in vals],'double_precision_moments':low[:3].tolist(),'differences':[mp.nstr(vals[j]-mp.mpf(float(low[j])),15) for j in range(3)],'working_dps':60})
    emit('coverage',{'regulator_population_pairs':64,'Euclidean_axis_points_per_pair':145,'complex_census':'separate calculation','R3':'separate KK calculation'})


if __name__=='__main__':main()
