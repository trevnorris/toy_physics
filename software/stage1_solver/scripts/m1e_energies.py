"""Five-dimensional homogeneous benchmarks and width scan of the lattice vacuum energy."""
import csv
from itertools import combinations_with_replacement
from math import pi
import numpy as np
from scipy.integrate import quad
from scipy.special import i0e
from numpy.polynomial.chebyshev import chebval2d
from numpy.polynomial.legendre import leggauss
from m1e_response import OUT,write_csv
from m1e_census import PRIMARY
from m1e_lattice_bz import Table,EDGES,bounds
from m1e_lattice_kernel import backgrounds


def energy_nodes(n):
    x,w=leggauss(n)
    u=(x+1)/2
    w/=2
    t=np.array(list(combinations_with_replacement(range(n),3)))
    mult=np.where(t[:,0]==t[:,2],1,np.where((t[:,0]==t[:,1])|(t[:,1]==t[:,2]),3,6))
    for j,r in enumerate(u):
        p=np.column_stack((pi*r*u[t],np.full(len(t),pi*r)))
        yield (2*np.sin(p/2)**2).sum(axis=1),np.sum(np.sin(p)**2,axis=1),4*r**3*w[j]*w[t].prod(axis=1)*mult


def energies(table,n):
    ids=[0]+[20+8*i for i in range(len(table.spec))]
    total=np.zeros(len(ids))
    for b,d,weight in energy_nodes(n):
        for lo,hi,c in zip(EDGES,EDGES[1:],table.coeffs):
            i=(b>=lo)&(b<hi)
            if not i.any():
                continue
            bi=b[i]
            xx=2*np.log(bi/lo)/np.log(hi/lo)-1 if hi<=.2 else 2*(bi-lo)/(hi-lo)-1
            low,span=bounds(bi)
            yy=np.clip(2*(d[i]-low)/span-1,-1,1)
            total+=chebval2d(xx,yy,c[:,:,ids])@weight[i]
    return total*np.array([-2]+[1. if k=="z" else .5 for k in table.spec])


def benchmarks():
    rows=[]
    root=OUT.parent/"model_m_stage1b_pilot_data"
    with (root/"scalar_bessel.csv").open() as f:
        table={float(r["m"]):float(r["logdet"]) for r in csv.DictReader(f)}
    ref=table[.1]-table[1.]
    for tol in (1e-10,1e-12):
        f=lambda t: np.exp(-.01*t)*np.expm1(-.99*t)*i0e(2*t)**5/t
        value,error=quad(f,0,np.inf,epsabs=tol,epsrel=tol)
        rows.append(dict(field="complex scalar",order=tol,Delta_f=value,archive=ref,residual=value-ref,
                         integration_error=error))
    with (root/"wilson_pressure.csv").open() as f:
        ref=next(float(r["free_excess_in_minus_out"]) for r in csv.DictReader(f)
                 if int(r["nodes"])==56 and float(r["m0"])==0 and float(r["m1"])==.1)
    for n in (24,40,56):
        # Integrate fifth angle analytically: H=A-B cos(p5), since r=1.
        x,w=leggauss(n)
        c=np.cos(pi*(x+1)/2)
        w/=2
        c3=np.array(np.meshgrid(c,c,c,indexing="ij"))
        b=(1-c3).sum(axis=0)
        sn=(1-c3**2).sum(axis=0)
        weights=w[:,None,None]*w[None,:,None]*w[None,None,:]
        val=0.
        for ci,wi in zip(c,w):
            u=b+1-ci
            d=sn+1-ci**2
            def logmean(mass):
                a=u+1+mass
                A=a*a+1+d
                return np.log((A+np.sqrt(((a-1)**2+d)*((a+1)**2+d)))/2)
            val+=wi*np.sum(weights*(-2)*(logmean(-.1)-logmean(.1)))
        rows.append(dict(field="Wilson Dirac",order=n,Delta_f=val,archive=ref,residual=val-ref,
                         integration_error=""))
    write_csv("homogeneous_benchmarks.csv",rows)
    if abs(rows[-1]["residual"]/ref)>=1e-8 or abs(rows[1]["residual"]/rows[1]["archive"])>=1e-8:
        raise ArithmeticError("homogeneous benchmark")


def main():
    benchmarks()
    for family,length in PRIMARY.items():
        rows=[]
        for width in (4,5.5,6.5,8):
            mass,spec=backgrounds(family,width,length,1.)
            tab=Table(mass,spec,1.,0.,True)
            for n in (24,32,48):
                for sec,val in zip(("psi",*spec),energies(tab,n)):
                    rows.append(dict(family=family,Lw=length,H=width,s=1,N_par=n,sector=sec,E_ex_a4=val))
        write_csv(f"energy_scan_{family}.csv",rows)


if __name__=="__main__":
    main()

