"""SymPy reduction of the BV polynomials and excess determinant; independent quadratures."""
import sympy as s
import mpmath as mp
from path_a_stage3_a3a_common import Ledger, beta_weights, SPECTRUM_SHA, cases

log=Ledger("sympy")
u,f,x=s.symbols("u f xi")
mom=[f]
for l in (1,2):
    mom.append(2*(1-(2*l-1)*mom[-1])/u)
def bv(poly):
    return s.factor(sum(p*i for p,i in zip(poly,mom)))
sr=[(x-s.Rational(1,4))**2/2,x/4-s.Rational(1,16),s.Rational(5,288)]
for spin in ("scalar","Dirac","Maxwell"):
    aa,w,r=beta_weights(spin,0)
    log.emit("BV",spin=spin,FW=bv(w),FR=bv(sr if spin=="scalar" else r),A1=s.Rational(1,6)-x if spin=="scalar" else aa)
a,j,t,k,p,y=s.symbols("a j t k p y",positive=True)
for nu in (1,2,3):
    total=nu-sum(s.integrate(2*j*k/(s.pi*(p*p+j*j*k*k)),(p,0,s.oo)).subs(j,i) for i in range(1,nu+1))
    kernel=sum(s.exp(-t*t*(nu*nu-i*i)*k*k)*s.erf(i*k*t) for i in range(1,nu+1))
    log.emit("reflectionless",nu=nu,bound=[nu*nu-i*i for i in range(nu,0,-1)],levinson=total,small_s=s.series(kernel,t,0,4),sqrt_s_coefficient=s.limit(kernel/t,t,0))
cont=s.integrate(s.exp(-a*p*p)/(p*p+j*j),(p,0,s.oo))
L=s.log((y-j)/(y+j))
log.emit("continuum",gaussian_integral=cont,trace_log_derivative=s.factor(s.diff(L,y)/(2*y)),einstein_primitive_derivative=s.simplify(s.diff((y*y-j*j)*L-2*j*y,y)/(2*y)-L),b2_linear_cutoff_integral=4*s.sqrt(s.pi)*(1-1/s.sqrt(2)),curvature_uv_integrand_power=s.Rational(-1,2),einstein_uv_integrand_power=s.Rational(-3,2))
log.emit("window",massless_pv_weights=[(-1)**i*s.binomial(3,i) for i in range(4)],pv_R2b3_twice_scale=s.expand((1-s.exp(-2*a))**3)-sum((-1)**i*s.binomial(3,i)*s.exp(-2*i*a) for i in range(4)))
h=s.Matrix([1,3,-2,0]); z=s.Matrix([0,-2,0,0]); A=h+z
log.emit("dimensions",order=["M","L","T","Q"],h=list(h),A=list(A),B_and_C=list(h),K2_K0s=list(h+2*z),G_times_K=list(h+2*z-(A+z)),s_z=list(-z+z),spectral_shift_dk=list(-z/2+z/2),heat_trace=[0]*4)
mp.mp.dps=60
for nu,Lam in ((1,1),(2,2),(3,5)):
    zc=mp.mpc(2,3)
    for excess in (False,True):
        def det(x):
            y=mp.sqrt(nu*nu+x)
            return sum(mp.log(x+nu**2-i*i)-(2*mp.log(y+i) if excess else 0) for i in range(1,nu+1))
        def jet(v):
            t=(1-v*v)/4
            return -sum((-1)**l*mp.binomial(2,l)*det(l*Lam**2-t*zc) for l in range(3))
        cols=[]
        for poly in (beta_weights("scalar",0)[1],beta_weights("scalar",0)[2]):
            cols.append(mp.quad(lambda v:sum(mp.mpf(c.numerator)/c.denominator*v**(2*i) for i,c in enumerate(poly))*jet(v),[0,1]))
        log.emit("complex_PT",nu=nu,L=Lam,excess=excess,z=["2","3"],C_B=[[mp.nstr(v.real,54),mp.nstr(v.imag,54)] for v in cols])
log.emit("inventory",cases=len(list(cases())),spectrumSHA256=SPECTRUM_SHA)
