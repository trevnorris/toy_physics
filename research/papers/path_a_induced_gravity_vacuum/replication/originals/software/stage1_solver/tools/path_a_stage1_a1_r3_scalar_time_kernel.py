"""Arbitrary-precision scalar FW reference with an infinite quadratic KK tail.

The saved refined eigenvalues remain estimates. This module provides a
reference for numerical time convergence, never an exact continuum spectrum.
"""
import bisect,math
import mpmath as mp
class ScalarTimeKernel:
    def __init__(self,positive_eigenvalues,epsilon,mass='0',order=128,tail_order=48):
        self.lam=list(map(mp.mpf,positive_eigenvalues));self.N=len(self.lam);self.r=mp.mpf(mass)**2;self.order=order;self.P=tail_order;eps=mp.mpf(epsilon);alpha=eps/(1+eps);self.L=2*mp.asinh(1/mp.sqrt(alpha));self.a=(mp.pi/self.L)**2;self.b=3*self.a+4*alpha;self.c=self.a*(mp.mpf(7)/2+mp.mpf(2)/(self.N+1)+mp.mpf(1)/(2*(self.N+1)**2))-1+4*alpha;self.J=self.N+1
        self.eta=(abs(self.b)/self.a+abs(self.c)/(self.a*self.J))/self.J
        self.ps={};self.ps_error={};K=48
        for p in range(1,tail_order+3):
            value=mp.mpf(0)
            for j in range(K):
                value+=(-1)**j*mp.binomial(p+j-1,j)*sum(mp.binomial(j,k)*(self.b/self.a)**(j-k)*(self.c/self.a)**k*mp.zeta(2*p+j+k,self.J) for k in range(j+1))
            self.ps[p]=value/self.a**p
            self.ps_error[p]=mp.binomial(p+K-1,K)*(abs(self.b)/self.a+abs(self.c)/(self.a*self.J))**K*mp.zeta(2*p+K,self.J)/(self.a**p*(1-self.eta)**(p+K))
        self.square=[sum(mp.binomial(j,k)*self.r**(j-k)*mp.mpf(2**(k+2)-2)/((k+1)*(k+2)) for k in range(j+1)) for j in range(tail_order+1)]
        self.mom=[mp.factorial(j)/(2**j*math.prod(5+2*k for k in range(j+1))) for j in range(order+1)]
        self.tail_I=sum((-1)**j*self.square[j]*self.ps[j+1] for j in range(tail_order+1))
        self.I=self.I1(self.r)+sum(self.I1(l+self.r) for l in self.lam)+self.tail_I;self.A=self.I/6;self.R0=2/self.A
        self.tail_coeff=[sum((-1)**(j+ell)*(j+1)*mp.binomial(j,ell)*self.square[j-ell]*self.mom[ell]*self.ps[j+2]/24 for j in range(ell,tail_order+1)) for ell in range(tail_order+1)]
        self.suffix=[[mp.mpf(0) for _ in range(self.N+1)] for n in range(order+1)]
        for j in reversed(range(self.N)):
            r=self.lam[j]+self.r
            self.suffix[0][j]=self.suffix[0][j+1]+mp.log1p(1/(r*(r+2)))/120
            for n in range(1,order+1):
                massdiff=r**(-n)*(1-2*mp.exp(-n*mp.log1p(1/r))+mp.exp(-n*mp.log1p(2/r)))
                self.suffix[n][j]=self.suffix[n][j+1]+self.mom[n]*massdiff/(24*n)
    @staticmethod
    def I1(x):
        if x==0:return 2*mp.log(2)
        return (x+2)*mp.log1p(1/(x+1))-x*mp.log1p(1/x)
    @staticmethod
    def logmoment(x,z):
        if x==0:return -mp.log(-z)/5+mp.mpf(46)/75
        beta=mp.sqrt(1-4*x/z);lr=mp.log(-z/x)+2*mp.log((1+beta)/2)
        return -(mp.log(x)+beta**5*lr-2*(mp.mpf(1)/5+beta**2/3+beta**4))/5
    def curvature(self,z):
        z=mp.mpc(z);active=bisect.bisect_right(self.lam,2*abs(z)-self.r)
        value=sum(w*self.logmoment(self.r+j,z) for j,w in [(0,1),(1,-2),(2,1)])/24
        for lam in self.lam[:active]:value+=sum(w*self.logmoment(lam+self.r+j,z) for j,w in [(0,1),(1,-2),(2,1)])/24
        value+=mp.polyval([self.suffix[n][active] for n in reversed(range(self.order+1))],z)
        value+=mp.polyval(list(reversed(self.tail_coeff)),z)
        return value
    def K(self,z):return z*(self.A/2+z*self.curvature(z))
    def regular_inverse(self,p,k):
        z=-p*p-k*k
        return 1/self.K(z)-self.R0/z
    def finite_series_envelope(self,z):
        radius=abs(z);active=bisect.bisect_right(self.lam,2*radius-self.r)
        if active==self.N:return {'active_modes':active,'finite_log_series_remainder':'0'}
        ratio=radius/(4*(self.lam[active]+self.r));N=self.order
        bound=mp.mpf(4)/120*(radius/4)**(N+1)*sum((x+self.r)**(-N-1) for x in self.lam[active:])/((N+1)*(1-ratio))
        return {'active_modes':active,'ratio':mp.nstr(ratio,70),'finite_log_series_remainder':mp.nstr(bound,70)}
    def tail_envelope(self,z):
        # Combined geometric expansion of (lambda+r+S-z*t)^-2.
        z=mp.mpc(z);bmin=self.a+min(self.c,0)/self.J**2;minimum=bmin*self.J**2
        ratio=(self.r+2+abs(z)/4)/minimum;P=self.P
        if ratio>=1:return {'series_domain':False,'ratio':mp.nstr(ratio,70)}
        ierror=(self.r+2)**(P+1)*mp.zeta(2*P+4,self.J)/bmin**(P+2)
        cerror=(P+2)*(self.r+2+abs(z)/4)**(P+1)*mp.zeta(2*P+6,self.J)/(120*bmin**(P+3)*(1-ratio)**2)
        power_error_I=sum(abs(self.square[j])*self.ps_error[j+1] for j in range(P+1))
        power_error_C=sum((j+1)*sum(mp.binomial(j,l)*abs(self.square[j-l])*self.mom[l]*abs(z)**l for l in range(j+1))*self.ps_error[j+2]/24 for j in range(P+1))
        return {'series_domain':True,'ratio':mp.nstr(ratio,70),'I_tail_expansion_error':mp.nstr(ierror+power_error_I,70),'curvature_tail_expansion_error':mp.nstr(cerror+power_error_C,70),'scope':'Infinite quadratic comparison-tail analytic error only. Finite eigenvalue mesh, finite-series rounding and continuum spectrum uncertainty are separate.'}
