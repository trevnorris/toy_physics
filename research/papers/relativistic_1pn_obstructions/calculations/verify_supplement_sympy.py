#!/usr/bin/env python3
"""Paired dimensional arithmetic and remaining display identities, SymPy."""
import argparse,json,hashlib
from pathlib import Path
import sympy as s
from sympy.printing.mathematica import mathematica_code

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();spec=json.loads(Path(a.input).read_text());rows=[]
    def emit(key,value):rows.append({'id':key,'kind':'exact','expression':mathematica_code(s.simplify(value))})
    registry={k:s.Matrix([s.Rational(x) for x in v['dimension']]) for k,v in spec['symbols'].items()};zero=s.zeros(5,1)
    def dimension(expr):
        if expr.is_Number or expr==s.pi:return zero
        if expr.is_Symbol:return registry[str(expr)]
        if expr.is_Mul:return sum((dimension(x) for x in expr.args),zero)
        if expr.is_Pow:
            if not expr.exp.is_number:
                if dimension(expr.base)==zero and dimension(expr.exp)==zero:return zero
                raise ValueError('Dimensioned variable exponent')
            return dimension(expr.base)*expr.exp
        if expr.is_Add:
            dims=[dimension(x) for x in expr.args]
            if any(d!=dims[0] for d in dims):raise ValueError('Inhomogeneous sum: '+str(expr))
            return dims[0]
        raise ValueError('Unparsed dimensional operation: '+str(expr))
    local={k:s.Symbol(k) for k in registry}
    for row in spec['checks']:
        for side in ['lhs','rhs']:
            vec=dimension(s.sympify(row[side],locals=local))
            for i,val in enumerate(vec):emit('dim.'+row['id']+'.'+side+'.'+str(i),val)
    # Re-evaluate the 110 inherited expression-bearing checks under the retained registry.
    for i,row in enumerate(spec['inherited']):
        if 'expression' in row:
            vec=dimension(s.sympify(row['expression'],locals=local))
            for j,val in enumerate(vec):emit('inherited.'+str(i)+'.'+str(j),val)
    x,y,z,t=s.symbols('x y z t',real=True);sig=s.Symbol('sig',positive=True);amp,om,gg,cg=s.symbols('amp om gg cg',positive=True);coords=[x,y,z]
    gauss=s.exp(-(x*x+y*y+z*z)/(2*sig**2))/(2*s.pi*sig**2)**s.Rational(3,2)
    env=s.Function('env')(t);quad=amp*env*s.Matrix([[s.cos(om*t),s.sin(om*t),0],[s.sin(om*t),-s.cos(om*t),0],[0,0,0]])
    rho=sum(quad[i,j]*s.diff(gauss,coords[i],coords[j])/2 for i in range(3) for j in range(3))
    current=s.Matrix([-sum(s.diff(quad[i,j],t)*s.diff(gauss,coords[j])/2 for j in range(3)) for i in range(3)])
    stress=quad.diff(t,2)*gauss/2
    emit('source.continuity',s.diff(rho,t)+sum(s.diff(current[i],coords[i]) for i in range(3)))
    for i in range(3):emit('source.momentum'+str(i),s.diff(current[i],t)+sum(s.diff(stress[i,j],coords[j]) for j in range(3)))
    # Integration by parts against 1,x_a,x_a x_b avoids a special Gaussian realization.
    for name,poly in [('monopole',s.Integer(1)),('dipole',x),('quadrupole',x*y)]:emit('source.moment_'+name,sum(quad[i,j]*s.diff(poly,coords[i],coords[j])/2 for i in range(3) for j in range(3)))
    qsteady=quad.subs(env,1);emit('source.third_norm',s.trace(qsteady.diff(t,3).T*qsteady.diff(t,3)))
    ramp=35*z**4-84*z**5+70*z**6-20*z**7
    for j in range(4):
        for end in [0,1]:emit('source.ramp'+str(j)+str(end),s.diff(ramp,z,j).subs(z,end))
    # Conformal null cone, trace/energy boost and virial closure.
    speed,beta,omega=s.symbols('speed beta omega',positive=True)
    emit('laue.trace_boost',s.sqrt(1-beta**2));emit('laue.energy_boost',1/s.sqrt(1-beta**2))
    kin,ue=s.symbols('kin ue');emit('laue.virial_trace_shift',(-kin).subs(kin,-ue/2)-(kin+ue).subs(kin,-ue/2))
    emit('conformal.null_speed',s.solve(omega**2*(cg**2-speed**2),speed)[0])
    # Metric rotational potential, angular dependence computed by a three-dimensional curl.
    jx,jy,jz,cc=s.symbols('jx jy jz cc');spin=s.Matrix([jx,jy,jz]);pos=s.Matrix(coords);r=s.sqrt(pos.dot(pos));potential=gg*spin.cross(pos)/(cc**2*r**3)
    curl=s.Matrix([s.diff(potential[2],y)-s.diff(potential[1],z),s.diff(potential[0],z)-s.diff(potential[2],x),s.diff(potential[1],x)-s.diff(potential[0],y)])
    target=gg*(3*pos*spin.dot(pos)/r**2-spin)/(cc**2*r**3)
    for i in range(3):emit('metric.curl'+str(i),curl[i]);emit('metric.curl_residual'+str(i),curl[i]-target[i])
    # Exact Gaussian radial kernels: verify Poisson/biharmonic and outgoing Helmholtz equations.
    rr,kk=s.symbols('rr kk',positive=True);source=s.exp(-rr**2/(2*sig**2))/(2*s.pi*sig**2)**s.Rational(3,2)
    ak=s.erf(rr/(s.sqrt(2)*sig))/(4*s.pi*rr)
    ck=((rr+sig**2/rr)*s.erf(rr/(s.sqrt(2)*sig))+s.sqrt(2/s.pi)*sig*s.exp(-rr**2/(2*sig**2)))/(8*s.pi)
    fk=s.exp(-sig**2*kk**2/2)/(8*s.pi*rr)*(s.exp(s.I*kk*rr)*s.erfc((-rr-s.I*kk*sig**2)/(s.sqrt(2)*sig))-s.exp(-s.I*kk*rr)*s.erfc((rr-s.I*kk*sig**2)/(s.sqrt(2)*sig)))
    lap=lambda e:s.diff(rr*e,rr,2)/rr
    emit('tt.poisson_residual',lap(ak)+source);emit('tt.biharmonic_residual',lap(ck)-ak);emit('tt.helmholtz_residual',s.expand(lap(fk)+kk*kk*fk+source))
    ftwo=(ak-fk)/kk**2;ffour=ck/kk**2-ftwo/kk**2
    emit('tt.ftwo_residual',lap(ftwo)-fk);emit('tt.ffour_residual',lap(ffour)-ftwo)
    # Homogeneous radial-derivative structure of the TT polar contraction.
    f0,f1,f2,f3,f4=s.symbols('f0 f1 f2 f3 f4');emit('tt.polar_kernel',f0-2*f1/rr+f2/rr**2-f3/rr**3)
    # Phase-space Jacobian gives each multipole's frequency threshold.
    massfreq,ww=s.symbols('massfreq ww',positive=True)
    for ell in range(3):emit('radiation.phase'+str(ell),(s.sqrt(ww**2-massfreq**2)/ww)**(2*ell+1))
    rho3,qtol=s.symbols('rho3 qtol',positive=True);lmed=cc/s.sqrt(4*s.pi*gg*rho3);emit('density.Lmed',lmed);emit('density.floor',s.solve((lmed/rr)**2-qtol,rho3)[0])
    result={'engine':'SymPy','version':s.__version__,'rows':rows,'complete':True,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(Path(a.input).read_bytes()).hexdigest()};Path(a.output).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'records':len(rows)}))

if __name__=='__main__':main()
