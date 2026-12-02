#!/usr/bin/env python3
"""Fresh tensor contractions, cubic EH gauge identity, cavity integrals and flat pullback."""
import sys,json,itertools
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import cli,write,guarded
import sympy as s
R=s.Rational;eta=s.diag(1,-1,-1,-1);sg=[1,-1,-1,-1];checks=[]
def ck(id,expr):
 v=s.simplify(expr);checks.append({'id':id,'category':'algebraic','value':str(v),'ok':v==0,'negative_control':False})
def gamma(h,p):return [[[s.I*sg[a]*(p[b]*h[a,c]+p[c]*h[a,b]-p[a]*h[b,c])/2 for c in range(4)] for b in range(4)] for a in range(4)]
def gamma2(h,G):return [[[-sum(sg[a]*h[a,d]*G[d][b][c] for d in range(4)) for c in range(4)] for b in range(4)] for a in range(4)]
def contract(metric,G,H):
 return sum(metric[m,n]*(G[a][m][b]*H[b][n][a]-G[a][m][n]*H[b][a][b]) for m,n,a,b in itertools.product(range(4),repeat=4))
def quad(h,p,j,q):return contract(eta,gamma(h,p),gamma(j,q))+contract(eta,gamma(j,q),gamma(h,p))
def cubic(hs,ps):
 gs=[gamma(h,p) for h,p in zip(hs,ps)];ans=0
 for i,j,k in itertools.permutations(range(3)):
  dinv=s.trace(eta*hs[i])*eta/2-eta*hs[i]*eta
  ans+=contract(dinv,gs[j],gs[k])+contract(eta,gamma2(hs[i],gs[j]),gs[k])+contract(eta,gs[k],gamma2(hs[i],gs[j]))
 return s.expand(ans)
def main():
 root,out=cli();guarded()
 basis=[]
 for a in range(4):
  for b in range(a,4):
   h=s.zeros(4);h[a,b]=1;h[b,a]=1;basis.append(h)
 mom=s.Matrix([5,1,2,1]);K=s.Matrix(10,10,lambda i,j:quad(basis[i],mom,basis[j],-mom))
 for a in range(4):
  xi=s.eye(4)[:,a];hg=s.I*(mom*xi.T+xi*mom.T);vec=s.Matrix([hg[i,j] for i in range(4) for j in range(i,4)])
  for i,v in enumerate(K*vec):ck(f'E2-Hessian-gauge-{a}-{i}',v)
 ck('E2-Hessian-rank',K.rank()-6)
 h=s.Matrix([[2,1,0,-1],[1,3,2,0],[0,2,-1,1],[-1,0,1,2]])
 j=s.Matrix([[1,0,2,1],[0,-2,1,3],[2,1,2,0],[1,3,0,-1]])
 for n,(p0,p1) in enumerate([(s.Matrix([2,1,-1,0]),s.Matrix([1,0,2,1])),(s.Matrix([1,2,0,1]),s.Matrix([-2,1,1,0]))]):
  p2=-p0-p1
  for a in range(4):
   cov=s.eye(4)[:,a];up=eta*cov;hg=s.I*(p0*cov.T+cov*p0.T)
   def lie(field,p):return s.I*(up.dot(p)*field+p0*(field*up).T+(field*up)*p0.T)
   lhs=cubic([hg,h,j],[p0,p1,p2]);rhs=quad(lie(h,p1),p0+p1,j,p2)+quad(lie(j,p2),p0+p2,h,p1)
   ck(f'E2-cubic-Ward-{n}-{a}',lhs+rhs)
 # Flat pullback t_new=t+e*x*y. Compute the full Ricci tensor at general x,y.
 t,x,y,z,e=s.symbols('t x y z e',real=True);coords=[t,x,y,z]
 Jac=s.eye(4);Jac[0,1]=e*y;Jac[0,2]=e*x;g=Jac.T*eta*Jac;inv=s.simplify(g.inv())
 G=[[[s.simplify(sum(inv[a,d]*(s.diff(g[d,c],coords[b])+s.diff(g[d,b],coords[c])-s.diff(g[b,c],coords[d])) for d in range(4))/2) for c in range(4)] for b in range(4)] for a in range(4)]
 Ric=s.Matrix(4,4,lambda b,d:s.simplify(sum(s.diff(G[a][b][d],coords[a])-s.diff(G[a][b][a],coords[d])+sum(G[a][a][l]*G[l][b][d]-G[a][d][l]*G[l][b][a] for l in range(4)) for a in range(4))))
 for i,v in enumerate(Ric):ck('E2-pullback-flat-'+str(i),v)
 # Compute linear Einstein contribution of the second-order metric h2, in opposite-R convention.
 h2=s.diff(g,e,2).subs(e,0)/2;htrace=s.trace(eta*h2);box=lambda f:sum(sg[a]*s.diff(f,coords[a],2) for a in range(4))
 Rlin=s.Matrix(4,4,lambda a,b:-R(1,2)*(sum(sg[d]*(s.diff(h2[d,b],coords[d],coords[a])+s.diff(h2[d,a],coords[d],coords[b])) for d in range(4))-box(h2[a,b])-s.diff(htrace,coords[a],coords[b])))
 Ein=Rlin-eta*s.trace(eta*Rlin)/2
 target=s.diag(-1,0,0,1)
 for i,v in enumerate(Ein-target):ck('E2-pseudotensor-'+str(i),v)
 # Scalar cubic cavity: separable exact normalized gradient integrals.
 xx=s.symbols('xx',real=True);modes=[(2,1,1),(1,2,1),(1,1,2)]
 def overlap(n,m,da,db):
  fn=s.sqrt(2)*s.sin(n*s.pi*xx);fm=s.sqrt(2)*s.sin(m*s.pi*xx)
  return s.integrate((s.diff(fn,xx) if da else fn)*(s.diff(fm,xx) if db else fm),(xx,0,1))
 for pol,H in [('plus',s.diag(1,-1,0)),('cross',s.Matrix([[0,1,0],[1,0,0],[0,0,0]]))]:
  mat=s.zeros(3)
  for i,n in enumerate(modes):
   for j,m in enumerate(modes):
    mat[i,j]=-sum(H[a,b]*s.prod(overlap(n[d],m[d],d==a,d==b) for d in range(3)) for a in range(3) for b in range(3) if H[a,b])/(12*s.pi**2)
  target=[-R(1,4),0,R(1,4)] if pol=='plus' else [-32/(27*s.pi**2),0,32/(27*s.pi**2)]
  ev=list(mat.eigenvals());ck('probe-scalar-spectrum-'+pol,s.expand(s.prod(z-v for v in ev)-s.prod(z-v for v in target)))
 # Maxwell electric/curl overlaps from divergence-free PEC vector modes.
 # A_i = polarization_i cos(n_i*pi*x_i) prod_{j!=i} sin(n_j*pi*x_j).
 vecm=[]
 for n in modes:
  nv=s.Matrix(n);e1=s.Matrix([-n[1],n[0],0]);e1=e1/s.sqrt(e1.dot(e1));e2=nv.cross(e1)/s.sqrt(nv.dot(nv))
  vecm.extend([(n,e1),(n,e2)])
 def inttrig(n,m,cos1,cos2):
  f1=s.cos(n*s.pi*xx) if cos1 else s.sin(n*s.pi*xx);f2=s.cos(m*s.pi*xx) if cos2 else s.sin(m*s.pi*xx)
  return s.integrate(f1*f2,(xx,0,1))
 from functools import lru_cache
 inttrig=lru_cache(None)(inttrig)
 for pol,H in [('plus',s.diag(1,-1,0)),('cross',s.Matrix([[0,1,0],[1,0,0],[0,0,0]]))]:
  mat=s.zeros(6)
  for i,(n,ei) in enumerate(vecm):
   bi=s.Matrix(n).cross(ei)*s.pi
   for j,(m,ej) in enumerate(vecm):
    bj=s.Matrix(m).cross(ej)*s.pi;electric=0;magnetic=0
    for a in range(3):
     for b in range(3):
      if H[a,b]:
       electric+=H[a,b]*ei[a]*ej[b]*s.prod(inttrig(n[d],m[d],d==a,d==b) for d in range(3))
       magnetic+=H[a,b]*bi[a]*bj[b]*s.prod(inttrig(n[d],m[d],d!=a,d!=b) for d in range(3))
    mat[i,j]=s.simplify(8*(magnetic+6*s.pi**2*electric)/(12*s.pi**2))
  vals=[-R(1,4),-R(1,4),0,0,R(1,4),R(1,4)] if pol=='plus' else [-68/(27*s.pi**2),-32/(27*s.pi**2),0,0,32/(27*s.pi**2),68/(27*s.pi**2)]
  ck('probe-Maxwell-spectrum-'+pol,mat.charpoly(z).as_expr().subs(mat.charpoly(z).gen,z)-s.prod(z-v for v in vals))
 write(out,{'engine':'SymPy','version':s.__version__,'scope':'Exact finite momentum Ward contractions, full flat Hessian, pullback curvature, and cavity boundary integrals. Not an all-background nonlinear proof.','checks':checks})
 print(json.dumps({'checks':len(checks),'failed':[x['id'] for x in checks if not x['ok']]}))
 if not all(x['ok'] for x in checks):raise SystemExit(1)
if __name__=='__main__':main()
