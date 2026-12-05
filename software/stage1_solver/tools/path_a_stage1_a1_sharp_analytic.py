#!/usr/bin/env python3
"""Exact master reduction and finite-contour census for a required sharp case.

Preparation: R1, Pop-S0, xi=0, m=0, spin 2. This is one building block,
not a claim of coverage of the population/regulator census.
"""
import argparse
import json
from pathlib import Path
import mpmath as mp
import sympy as sp


def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();out={}
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps({'key':k,'value':v}),flush=True)
    q,F,J=sp.symbols('q f J1');J2=sp.Rational(2,3)*(F+sp.Rational(1,2)-q*J/4)
    J3=sp.Rational(2,5)*(F+sp.Rational(1,4)-q*J2/4)
    fclosed=sp.hyper([1],[sp.Rational(3,2)],-q/4)
    jclosed=-sp.EulerGamma-sp.log(q)+2+q*sp.hyper([1,1],[2,sp.Rational(5,2)],-q/4)/6
    emit('symbolic_reduction',{'preparation':'R1, Pop-S0, m=0, xi=0, spin 2; hbar*c/(32*pi^2) factored out',
        'Jn_definition':'Jn(q)=integral_1^infinity ds s^(-n) f(s*q)',
        'recurrence':'(n-1/2) Jn + q J(n-1)/4 = f(q)+1/(2*(n-1))',
        'f':str(fclosed),'J1':str(jclosed),'J2':str(J2),'J3':str(sp.expand(J3)),
        'K2_E':str(sp.expand((sp.Rational(1,2)-J3)/2)),
        'J1_derivative_difference':str(sp.simplify(sp.diff(jclosed,q)+fclosed/q)),
        'sheet_definition':'Principal Log(q), q=-z; sheet 2 reached from upper timelike z across its cut replaces Log(q) by Log(q)-2*pi*i in the lower-z half-plane.'})
    mp.mp.dps=55
    def enc(v):
        return {'real':mp.nstr(mp.re(v),50),'imag':mp.nstr(mp.im(v),50)}
    def master(q,sheet=0):
        f=mp.hyp1f1(1,mp.mpf('1.5'),-q/4)
        j=-mp.euler-mp.log(q)+2+q*mp.hyper([1,1],[2,mp.mpf('2.5')],-q/4)/6+2*mp.pi*1j*sheet
        j2=mp.mpf(2)/3*(f+mp.mpf('.5')-q*j/4)
        j3=mp.mpf(2)/5*(f+mp.mpf('.25')-q*j2/4)
        return j2,j3
    def kernel(z,sheet=0):return (master(-z,sheet)[1]-mp.mpf('.5'))/2
    def derivative(z,sheet=0):
        q=-z;j2,j3=master(q,sheet)
        return -(mp.mpf('.25')-j3/2-q*j2/4)/(2*q)
    for qv in ['0.000001','0.01','1','100','1000000']:
        x=mp.mpf(qv);j2,j3=master(x)
        emit('Euclidean_'+qv,{'q':qv,'K2_E_over_prefactor':mp.nstr((mp.mpf('.5')-j3)/2,50)})
    roots=[]
    for n in [0,1,2,3,4,5,10,20,50]:
        seed=mp.mpc(6*mp.log(8*mp.pi*(n+1))-4*mp.log(8*mp.sqrt(mp.pi)),8*mp.pi*n+7*mp.pi)
        try:
            root=mp.findroot(kernel,(seed,seed+1),tol=mp.mpf('1e-45'),maxsteps=100)
            row={'asymptotic_index_seed':n,'seed':enc(seed),'z':enc(root),'sheet':'physical','K2_over_prefactor':enc(kernel(root)),
                 'residue_times_prefactor':enc(1/derivative(root)),
                 'omega_c_Lambda_k0':enc(mp.sqrt(root)),
                 'omega_c_Lambda_by_k':{k:enc(mp.sqrt(root+mp.mpf(k)**2)) for k in ['0.01','0.1','0.5','1','2','5']}}
            roots.append(root);emit('root_seed_'+str(n),row)
        except ValueError as error:emit('root_seed_'+str(n),{'seed':enc(seed),'numerical_failure':str(error)})
    # Integrate the actual logarithmic derivative, not just sampled phase jumps.
    for height in [40,80,160]:
        points=[mp.mpc(-10,1),mp.mpc(40,1),mp.mpc(40,height),mp.mpc(-10,height),mp.mpc(-10,1)]
        edges=[]
        for j,(start,end) in enumerate(zip(points[:-1],points[1:])):
            value,error=mp.quad(lambda t:(end-start)*derivative(start+t*(end-start))/kernel(start+t*(end-start)),[0,mp.mpf('.25'),mp.mpf('.5'),mp.mpf('.75'),1],error=True)
            edges.append(value);emit('contour_'+str(height)+'_edge_'+str(j),{'integral':enc(value),'quadrature_error_estimate':mp.nstr(error,10)})
        winding=sum(edges)/(2j*mp.pi)
        emit('contour_'+str(height),{'vertices':[enc(z) for z in points],'winding_integral':enc(winding),
            'nearest_integer':str(mp.nint(mp.re(winding))),'distance_to_nearest_integer':mp.nstr(abs(winding-mp.nint(mp.re(winding))),15),
            'scope':'Finite rectangle on the physical sheet; no branch point or cut lies inside. A finite set of rectangles is not a global no-missed-poles proof.'})
    emit('coverage',{'all_regulators_and_populations':False,'Bromwich_inversion':'not evaluated by this script','asymptotic_zero_completeness':'requires a separate remainder argument'})


if __name__=='__main__':main()
