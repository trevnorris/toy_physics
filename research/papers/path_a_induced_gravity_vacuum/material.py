"""Principal matrices, dimensional terms and variations from the material equations."""
import sympy as S

def symbols_from_stress(vacuum_sign=1):
    """First variation of the conservation PDE at a rest event in normal coordinates."""
    rv,rp,b,w,eta,s,k=S.symbols("rv rp b w eta s k")
    vel=S.Matrix(S.symbols("vx vy vz"))
    fields=[rv,rp,*vel]
    u=S.Matrix([S.sqrt(1+vel.dot(vel)),*vel])
    rest=dict.fromkeys(vel,0)
    metric=S.diag(1,-1,-1,-1)
    # Differentiate the mixed tensor; raise its lower spatial index for momentum.
    mixed=(1+w)*rp*u*(u.T*metric)+(vacuum_sign*rv-w*rp)*S.eye(4)
    def covector(mu):
        vacuum=rv if mu==0 else S.S.Zero
        return S.Matrix([vacuum,mixed[mu,0]-vacuum_sign*vacuum,*[-mixed[mu,j] for j in range(1,4)]])
    def tangent(eqs):
        return eqs.jacobian(fields).subs(rest).subs(rp,b/(1+w))
    jt=tangent(covector(0))
    jx=tangent(covector(1))
    source=tangent(S.Matrix([eta*rv,-vacuum_sign*eta*rv,0,0,0]))
    longitudinal=(s*jt+S.I*k*jx+source)[:3,:3]*S.diag(1,1,1/b)
    return jt,longitudinal

def pressure(coupling,legendre=1):
    q,qmin,qz,mu,X,c,xi,delta=S.symbols("q qmin qz mu X c xi delta")
    potential=xi*(q-qmin)**2/2
    L=c*X+X**2-potential+q*coupling+legendre*mu*q-delta
    stationary=S.solve(S.diff(L,q),q)[0]
    offset=(mu*q-potential).subs(q,qz)
    return S.factor((L.subs(q,stationary)-offset).subs(qmin,qz-mu/xi))

def dimensions(fault=None):
    # Independent M,L,T,Q data; density units of the comparison stress are fixed.
    declared={"A":(1,1,-2,0),"h":(1,3,-2,0),"length":(0,1,0,0),"psi":(S.S.Half,S.S.Half,-1,0),
              "xi":(-1,5,-2,0),"q":(1,-3,0,0),"g":(-1,3,0,0),"X":(1,-1,-2,0),
              "beta":(-S.S.Half,3*S.S.Half,-1,0)}
    terms=[{"A":1,"length":-2},{"h":1,"length":-4},{"psi":2,"length":-2},
           {"xi":1,"q":2},{"g":1,"X":1,"q":1},{"beta":1,"psi":1,"q":1}]
    if fault is not None:
        row,symbol,power=fault
        terms[row][symbol]=power
    target=S.Matrix([1,-1,-2,0])
    return [sum((S.Matrix(declared[k])*p for k,p in term.items()),S.zeros(4,1))-target for term in terms]

def angular_weights(x,v):
    q=S.Rational
    return [v**4/24,(x-q(1,4))**2/2+(x-q(1,4))*v**2/4+5*v**4/288,
            v**2/4-v**4/6,v**2/24-5*v**4/72,q(1,4)-v**2/2+v**4/12,-q(1,48)+v**2/24+5*v**4/144]

def angular(poly,v,u,f):
    moments=[f]
    for degree in (1,2):
        moments.append(2*(1-(2*degree-1)*moments[-1])/u)
    return sum(poly.expand().coeff(v,2*i)*m for i,m in enumerate(moments))

