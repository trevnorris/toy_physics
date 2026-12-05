"""Independent first variation of the Einstein tensor and the mixed total stress divergence."""
import sympy as s
from path_a_stage3_a3b_common import Ledger
out=Ledger("metric_sympy")
t,x=s.symbols("t x");k=s.symbols("k",positive=True)
a,phi,psi,v,rho,p,dr,dp= [s.Function(i)(t) for i in ("a","Phi","Psi","v","rho","P","dr","dp")]
g=s.diag(1,-a*a,-a*a,-a*a);dg=s.diag(2*phi,2*a*a*psi,2*a*a*psi,2*a*a*psi)
inv=g.inv();di=-inv*dg*inv
def der(expr,j,order):
    return s.diff(expr,t) if j==0 else (s.I*k*expr if order and j==1 else 0)
ids=range(4)
def gc(mat,upper,order):
    return [[[sum(upper[i,l]*(der(mat[l,b],c,order)+der(mat[l,c],b,order)-der(mat[b,c],l,order)) for l in ids)/2 for c in ids] for b in ids] for i in ids]
c=gc(g,inv,0);left=gc(dg,inv,1);right=gc(g,di,0)
dc=[[[s.factor(left[i][j][l]+right[i][j][l]) for l in ids] for j in ids] for i in ids]
def ric(i,j,linear):
    z=dc if linear else c
    r=sum(der(z[l][i][j],l,linear)-der(z[l][i][l],j,linear) for l in ids)
    for l in ids:
        for m in ids:
            r+=z[l][l][m]*c[m][i][j]-z[l][j][m]*c[m][i][l]
            if linear:r+=c[l][l][m]*dc[m][i][j]-c[l][j][m]*dc[m][i][l]
    return s.factor(r)
r=s.Matrix(4,4,lambda i,j:ric(i,j,False));d=s.Matrix(4,4,lambda i,j:ric(i,j,True))
mixed=di*r+inv*d
# E2 G carries a minus sign. Multiplying the entire E2 Einstein equation by -1 gives these operators.
ein=mixed-s.eye(4)*s.trace(mixed)/2
H=a.diff(t)/a;V=psi.diff(t)+H*phi
press=psi.diff(t,2)+H*(phi.diff(t)+3*psi.diff(t))+(2*H.diff(t)+3*H**2)*phi
expected=[-2*(k*k*psi/a**2+3*H*V),2*s.I*k*V,-2*press]
out.emit("einstein_variation",constraint=[s.factor(ein[i,j]-e) for (i,j),e in zip(((0,0),(0,1),(1,1)),expected)],
         transverse_minus_longitudinal=s.factor(ein[2,2]-ein[1,1]),E2_G00_background=s.factor(-(inv*r-s.eye(4)*s.trace(inv*r)/2)[0,0]))
stress=s.diag(rho,-p,-p,-p);dt=s.diag(dr,-dp,-dp,-dp);dt[0,1]=-(rho+p)*a*v;dt[1,0]=(rho+p)*v/a
def divergence(j):
    return s.factor(sum(der(dt[i,j],i,1)+sum(c[i][i][l]*dt[l,j]+dc[i][i][l]*stress[l,j]-c[l][i][j]*dt[i,l]-dc[l][i][j]*stress[i,l] for l in ids) for i in ids))
energy=dr.diff(t)+3*H*(dr+dp)+(rho+p)*(s.I*k*v/a-3*psi.diff(t))
moment=-a*((rho+p)*v.diff(t)+((rho+p).diff(t)+4*H*(rho+p))*v)-s.I*k*(dp+(rho+p)*phi)
out.emit("total_conservation",energy_residual=s.factor(divergence(0)-energy),momentum_residual=s.factor(divergence(1)-moment))
