"""FLRW characteristic and metric-source terms from covariant linearization."""
from pathlib import Path
import json
import sys
import sympy as s


def main(dest):
    dest.touch(exist_ok=False)
    def emit(name, payload):
        line=json.dumps({"object":name,"value":payload},default=str)
        with dest.open("a") as out:
            out.write(line+"\n")
        print(line,flush=True)
    t,x,y,z=s.symbols("x0 x y z"); coords=[t,x,y,z]
    P,S,d,h=[s.Function(name)(t,z) for name in ("Phi","Psi","deltaX","h12")]
    a,X=[s.Function(name)(t) for name in ("a","X")]
    tag,K=s.symbols("s K")
    U=s.Function("V")
    vol=a**3
    dv=vol*(P-3*S)
    gi=[1,-1/a**2,-1/a**2,-1/a**2]
    dgi=[-2*P,-2*S/a**2,-2*S/a**2,-2*S/a**2]
    base=sum(s.diff(vol*g*s.diff(X,i),i) for g,i in zip(gi,coords))
    linear=sum(s.diff((dv*g+vol*dg)*s.diff(X,i)+vol*g*s.diff(d,i),i)
               for g,dg,i in zip(gi,dgi,coords))
    kg=s.expand(K*(linear/vol-dv*base/vol**2)+s.diff(U(X),X,2)*d)
    on_bg=s.expand(kg.subs(s.diff(X,t,2),-3*s.diff(a,t)*s.diff(X,t)/a-s.diff(U(X),X)/K))
    emit("linear_scalar_FLRW",{"volume_first_variation":dv,"KG_off_background":kg,
         "KG_on_background":on_bg,"density_perturbation":K*(s.diff(X,t)*s.diff(d,t)-P*s.diff(X,t)**2)+s.diff(U(X),X)*d,
         "potential_dependent_metric_source_remains_if_rolling":on_bg.subs({d:0}).doit()})
    # Linear Riemann convention of E2. Use metric compatibility for dGamma, then contract dRicci.
    bg=s.diag(1,-a*a,-a*a,-a*a)
    iv=bg.inv(); perturb=s.zeros(4)
    perturb[1,2]=perturb[2,1]=-a*a*h
    dinv=-iv*perturb*iv
    def conn(inverse,metric,i,j,k):
        return sum(inverse[i,m]*(s.diff(metric[m,k],coords[j])+s.diff(metric[m,j],coords[k])
                   -s.diff(metric[j,k],coords[m]))/2 for m in range(4))
    from functools import lru_cache
    @lru_cache(None)
    def G(i,j,k):
        return conn(iv,bg,i,j,k)
    @lru_cache(None)
    def dg(i,j,k):
        return conn(dinv,bg,i,j,k)+conn(iv,perturb,i,j,k)
    def ric(i,j,first):
        b=dg if first else G
        val=sum(s.diff(b(k,i,j),coords[k])-s.diff(b(k,i,k),coords[j]) for k in range(4))
        def bilinear(f,g):
            return sum(f(k,k,m)*g(m,i,j)-f(k,j,m)*g(m,i,k) for k in range(4) for m in range(4))
        return -val-(bilinear(dg,G)+bilinear(G,dg) if first else bilinear(G,G))
    mixed=s.simplify(iv[1,1]*ric(1,2,True)+dinv[1,2]*ric(2,2,False))
    emit("linear_tensor_FLRW",{"delta_mixed_G12":mixed})
    f=s.Function("f")(x,y,z)
    lap=sum(s.diff(f,i,2) for i in [x,y,z])
    eta=s.diag(1,-1,-1,-1)
    extra=s.Matrix(4,4,lambda i,j:-eta[i,j]*lap-s.diff(f,coords[i],coords[j]))
    emit("unfixed_reservoir_response",{"identically_conserved_flat_stress":extra,
         "divergence":[sum(eta[i,i]*s.diff(extra[i,j],coords[i]) for i in range(4)) for j in range(4)],
         "Psi_source_shift":extra[0,0],"Phi_source_shift":extra[0,0]+sum(extra[i,i] for i in (1,2,3))})


if __name__=="__main__":
    main(Path(sys.argv[1]))
