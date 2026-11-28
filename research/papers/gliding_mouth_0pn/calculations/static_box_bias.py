"""Reviewer: static periodic-box bias of the held-width two-mouth preparation, by an independent route:
1/k^2 = int_0^inf exp(-tau k^2) dtau => separable products of truncated 1D theta sums (same odd-N mode set).
Compares J_box and F_box/F_open with the runs' recorded preparation values, then extends to large L."""
import json,numpy as np
from scipy.integrate import quad
rho,Dp=1.0,0.02;R=np.array([1.,4.]);s2=(R/np.sqrt(np.pi))**2
def theta(u,L,N,r=0.,deriv=False):
    n=np.arange(-(N-1)//2,(N-1)//2+1);k=2*np.pi*n/L;e=np.exp(-u*k*k)
    return np.sum(-k*e*np.sin(k*r)) if deriv else np.sum(e*np.cos(k*r))
def Jbox(i,j,d,L,N,deriv=False):
    s=0.5*(s2[i]+s2[j]);r=d if i!=j else 0.
    f=lambda tau: (theta(s+tau,L,N,r,deriv)*theta(s+tau,L,N)**2-(0 if deriv else 1))
    tmax=60*(L/(2*np.pi))**2
    val=quad(f,0,tmax,limit=2000,points=[1,10,100,1000])[0]
    return val/L**3
def ratio(d,L,N):
    J=np.array([[Jbox(0,0,d,L,N),Jbox(0,1,d,L,N)],[Jbox(1,0,d,L,N),Jbox(1,1,d,L,N)]])
    q=np.linalg.solve(J,[Dp,Dp]);Fb=rho*q.prod()*abs(Jbox(0,1,d,L,N,True))
    Ji=np.array([[1/(4*np.pi*R[0]),1/(4*np.pi*d)],[1/(4*np.pi*d),1/(4*np.pi*R[1])]]);qi=np.linalg.solve(Ji,[Dp,Dp]);Fo=rho*qi.prod()/(4*np.pi*d*d)
    return J,q,Fb/Fo
from pathlib import Path
M=str(Path(__file__).resolve().parents[1] / 'evidence/research/pde_ledger_v3/_measurements/zero_pn_effective_wave_')
for name in ('z05_d40','z05_d40_box','z05_d40_box384','z05_d80','z05_d80_box','z05_d80_box384'):
    p=json.load(open(M+name+'.json'));c=p['config'];pr=p['rows'][0]
    J,q,rat=ratio(c['separation'],c['L'],c['N'])
    print('%-15s L=%d N=%d  J_box(indep)=%s  J_box(run)=%s  D(indep)=%s D(run)=%s  Fbox/Fopen indep=%.10f run=%.10f'%(name,c['L'],c['N'],np.array2string(J.ravel(),precision=10),np.array2string(np.array(pr['J_box']).ravel(),precision=10),np.array2string(rho*q,precision=8),np.array2string(np.array(pr['D_static_box']),precision=8),rat,pr['box_force_ratio_to_open']))
print('Extension to larger boxes (dx ~ 0.75, odd N):')
for d in (40.,80.):
    for L in (192,384,768,1536,3072,6144):
        N=int(L/0.75)|1;J,q,rat=ratio(d,L,N)
        print('  d=%g L=%5d N=%5d  Fbox/Fopen-1=%+.6f   (Fbox/Fopen-1)*L=%+.3f'%(d,L,N,rat-1,(rat-1)*L))
