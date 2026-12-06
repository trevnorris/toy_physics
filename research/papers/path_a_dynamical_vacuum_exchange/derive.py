"""First variations of the Routhian, stress and global scale."""
import sympy as S
from tensor import pressure,symbols_from_stress,dimensions
from common import ROOT,guard,write

def main():
    guard()
    X,bx,dx,g,beta,phi,delta,qz,xi=S.symbols("X bx dx g beta phi delta qz xi")
    p=pressure(g*X);phase=pressure(beta*phi)
    def kinetic(P):return S.diff(2*X*S.diff(P,X)-P,X)
    out={"shift":p,"phase":phase,"shift_slope":S.diff(2*X*S.diff(p,X)-p,delta),
         "phase_tadpole":-S.diff(phase,phi).subs(phi,0),"ablate_flux":pressure(g*X,0)-p}
    P=bx*X+dx*X**2;px=S.diff(P,X);K=kinetic(P)
    star=S.solve(px,X)[0]
    out.update(cs=px/K,Kzero=K.subs(X,0),star=star,Kstar=K.subs(X,star),csstar=(px/K).subs(X,star),
               fold=S.solve(K,X)[0])
    b,w,rv,pr,v,rvx,prx,acc,potx,eta,step,k,t,amp=S.symbols("b w rv pr v rvx prx acc potx eta step k t amp")
    # Normal coordinates; the first-order connection adds the lapse force b*Phi_x.
    G=S.diag(1,-1);U=S.Matrix([S.sqrt(1+v*v),v])
    def force(sign):
        stress=b*U*(U.T*G)+(sign*rv-pr)*S.eye(2)
        div=S.diff(stress[0,1],v).subs(v,0)*acc+S.diff(stress[1,1],rv)*rvx+S.diff(stress[1,1],pr)*prx
        return -b*S.solve(div,acc)[0]
    jt,long=symbols_from_stress()
    out.update(euler=force(1),newton_momentum=-(force(1)+b*potx),acoustic=long.det(),
               time_det=jt.det(),ablate_vacuum=force(-1)-force(1))
    x,y=S.symbols("x y");f=S.Function("profile")(x,y);clock=-S.log(f)/eta
    out["geodesic_curl"]=S.diff(S.diff(clock,x),y)-S.diff(S.diff(clock,y),x)
    supply=-eta*step*S.exp(-eta*t);dv=amp*S.exp(-eta*t)
    velocity=-S.I*k*dv/supply
    dpvar=S.Symbol("deltap")
    # At a rest event h_x^mu d_mu P = ik w dp + v w dot(rho_p), with dot(rho_p)=-Q.
    dp=S.solve(S.I*k*w*dpvar-velocity*w*supply,dpvar)[0]
    out["live_radiation"]=S.simplify(S.diff(dp,t)+S.I*k*b*velocity-eta*dv)
    N,w=S.symbols("lapse w",positive=True)
    # In the static metric Gamma^0_(0r)=N'/N and a_r=-Gamma^0_(0r).
    out["hydro_log_slope"]=S.solve(w*S.Symbol("dlogrho")+(1+w)*S.diff(N**2,N)/(2*N),S.Symbol("dlogrho"))[0]
    a,la,e,H0,other,dr,dtr=S.symbols("a la e h0 other dr dtr")
    out["trace_ratio"]=S.solve(dr/4-dtr/(8*a),dr)[0]/dtr
    h2=la/3+(other+delta)/(6*a)
    out["unimod_fixed"]=S.diff(h2,delta)
    adjusted=S.solve(h2-H0**2,la)[0]
    out["unimod_initial"]=S.diff(h2.subs(la,adjusted),delta)
    ell,z=S.symbols("ell z"); L=S.Function("matter"); lm=ell**4*L(z/ell**2)
    trace=2*z*S.diff(lm,z)-4*lm
    out["scale_ward"]=S.simplify(ell*S.diff(lm,ell)+trace)
    # Change the inverse-metric scaling in a nonlinear matter Lagrangian.
    wrong=ell**4*(1+z/ell+(z/ell)**2)
    out["ablate_scale"]=S.expand(ell*S.diff(wrong,ell)+2*z*S.diff(wrong,z)-4*wrong)
    vol,avg,slope=S.symbols("vol avg slope")
    # An arbitrary differentiable global term enters only through its first jet.
    arg=la/ell**4;global_term=S.Symbol("sigma0")+slope*(arg-S.Symbol("arg0"))
    d_lambda=-vol+S.diff(global_term,la)
    d_scale=-vol*avg+ell*S.diff(global_term,ell)
    slope_value=S.solve(d_lambda,slope)[0]
    out["global_lambda"]=S.solve(d_scale.subs(slope,slope_value),la)[0]
    u=S.symbols("u",positive=True)
    exponent=S.symbols("exponent",positive=True)
    out["radiation_moment"]=S.integrate(S.exp(-u)*u**(exponent/2),(u,0,S.oo))
    rate,hub,ref,ampd=S.symbols("rate hub ref ampd",positive=True)
    out["fast_fraction"]=ampd*rate*S.integrate(S.exp(-rate*u)*(2*hub*u)**(exponent/2),(u,0,S.oo))/ref
    for n in (3,4):
        out["moment"+str(n)]=S.integrate(S.exp(-u)*u**S.Rational(n,2),(u,0,S.oo))
        out["ablate_power"+str(n)]=S.integrate(S.exp(-u)*u**(S.Rational(n,2)+1),(u,0,S.oo))-out["moment"+str(n)]
    for i,vec in enumerate(dimensions()):
        for j,vv in enumerate(vec):out[f"dim{i}{j}"]=vv
    out["ablate_dimension"]=dimensions(fault=(2,"length",-1))[2][1]
    # Limit Y''+(n²/4)|D|e^-eta*t Y=0 under z proportional to e^-eta*t/2.
    zz=S.symbols("zz",positive=True);F=S.Function("F")(zz)
    out["bessel_first"]=S.expand(zz*S.diff(zz*S.diff(F,zz),zz)).coeff(S.diff(F,zz))
    write(ROOT/"results/sympy.json",{k:str(S.factor(v)) for k,v in out.items()})
if __name__=="__main__":main()
