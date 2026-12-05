"""Finite comparison function with a complete continuum KK uncertainty bound.

The comparison function is used only in Rouche's theorem. Its midpoint tail is
not substituted for the physical determinant. All omitted-mode uncertainty is
retained, as are the continuum eigenvalue brackets.
"""
import math
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r2_interval_census_bank import iq, lo, hi

iv=mp.iv
def midpoint(x): return (lo(x)+hi(x))/2
def rat(x):
    x=F(x);return mp.mpf(x.numerator)/x.denominator
def upper(x): return iv.mpf(hi(x))
def point(z): return iv.mpc(iq(F(str(mp.re(z)))),iq(F(str(mp.im(z)))))
def symmetric(radius): return iv.mpc(iv.mpf([-hi(radius),hi(radius)]),iv.mpf([-hi(radius),hi(radius)]))
def moment(l,n):
    return F(math.factorial(n),2**n*math.prod(2*l+1+2*j for j in range(n+1)))

class EnclosedTower:
    def __init__(self,brackets,mesh,species,ch,order=20):
        self.ch=ch;self.scale=1 if ch==0 else 6;self.order=order
        lower=brackets['lower_eigen_brackets_N'+str(mesh)]['brackets']
        upperrows=brackets['upper_eigen_brackets_N'+str(mesh)]['brackets']
        self.intervals=[iv.mpf([iq(F(a['lower'])).a,iq(F(b['upper'])).b]) for a,b in zip(lower[1:],upperrows[1:])]
        self.mid=[iq(F(str(midpoint(x)))) for x in self.intervals];self.count=len(self.mid)
        self.mass=F(species[0][2])**2;self.pzero=[F(0)]*3;self.pplus=[F(0)]*3;az=ap=F(0)
        for spin,xi,m,count in species:
            if F(m)**2!=self.mass:raise ValueError('Common physical mass required.')
            aa,w,r=beta_weights(spin,xi);poly=[w,r][ch];az+=count*aa
            self.pzero=[x+count*y for x,y in zip(self.pzero,poly)]
            mult=count*(2 if spin=='Dirac' else 1);ap+=mult*aa
            self.pplus=[x+mult*y for x,y in zip(self.pplus,poly)]
            if spin=='Maxwell':
                aa,w,r=beta_weights('scalar','0');ap+=count*aa
                self.pplus=[x+count*y for x,y in zip(self.pplus,[w,r][ch])]
        self.az,self.ap=az,ap
        self.logcoeff_iv={};self.logcoeff_mp={}
        for poly in [self.pzero,self.pplus]:
            exact=[sum(poly[l]*moment(l,n) for l in range(3))/n for n in range(1,65)]
            self.logcoeff_iv[tuple(poly)]=list(map(iq,exact));self.logcoeff_mp[tuple(poly)]=list(map(rat,exact))
        length=brackets['continuum_operands']['length_interval'];L=iv.mpf([iq(F(length[0])).a,iq(F(length[1])).b]);a=(iv.pi/L)**2
        eps=iq(F(brackets['continuum_operands']['epsilon']));aa=eps/(1+eps);start=self.count+2
        self.lower_quadratic=a-2/iv.mpf(start)**2
        # The independently verified Pruefer estimate narrows lambda_(N-1)
        # to a*N^2+O(log N). For N>=start, D(N)/N^2 decreases.
        C=4*aa*L
        kfactor2=a*iq(F(start,start-1))**2+8*aa/start+iq(F(2,start*start))
        beta=4*C/L
        Dstart=2+2*C/L+beta*iv.log(iv.sqrt(kfactor2)*L*start/2)
        self.phase_tail_operands={'D_at_start':Dstart,'beta':beta,'monotonicity_margin':2*Dstart-beta}
        self.upper_quadratic=a+Dstart/start**2
        self.minimum_tail_mass=self.lower_quadratic*start**2+iq(self.mass)
        def powersum(p):
            J=4*start;finite=sum(iq(F(1,j**p)) for j in range(start,J+1))
            return finite+iv.mpf([iq(F(1,(p-1)*(J+1)**(p-1))).a,iq(F(1,(p-1)*J**(p-1))).b])
        self.power_sums={p:powersum(p) for p in range(2,2*order+9,2)}
        # lambda_n >= b*(n+1)^2; lambda_n <= c*(n+1)^2 for n>N.
        # Convexity of 1/x^p gives the stronger +1 average shift in the lower
        # smooth-window moment bound.
        b=self.lower_quadratic
        c=self.upper_quadratic+(iq(self.mass)+1)/start**2
        self.tail_I1=iv.mpf([(self.power_sums[2]/c).a,(self.power_sums[2]/b).b])
        self.tail_coeff=[]
        for n in range(order+1):
            ps=self.power_sums[2*n+4]
            self.tail_coeff.append(iv.mpf([((n+1)*ps/c**(n+2)).a,((n+1)*ps/b**(n+2)).b]))
        self.tail_mid=[iq(F(str(midpoint(x)))) for x in self.tail_coeff]
        self.tail_I1mid=iq(F(str(midpoint(self.tail_I1))))
        self.weight_moments=[iq(sum(self.pplus[l]*moment(l,n) for l in range(3))) for n in range(order+1)]
        self.weight_norms=[iq(sum(abs(self.pplus[l])*moment(l,n) for l in range(3))) for n in range(order+1)]
        mass=iq(self.mass)
        central_sum=sum(self.I1(x+mass) for x in self.mid)+self.tail_I1mid
        lower_sum=sum(self.I1(iv.mpf(hi(x))+mass) for x in self.intervals)+iv.mpf(lo(self.tail_I1))
        upper_sum=sum(self.I1(iv.mpf(lo(x))+mass) for x in self.intervals)+iv.mpf(hi(self.tail_I1))
        actual_sum=iv.mpf([lower_sum.a,upper_sum.b])
        self.A=iq(az)*self.I1(mass)+iq(ap)*central_sum
        self.A_error=upper(abs(iq(ap)*(actual_sum-central_sum)))

    @staticmethod
    def I1(x):
        if lo(x)==hi(x)==0:return 2*iv.log(2)
        return (x+2)*iv.log(x+2)-2*(x+1)*iv.log(x+1)+x*iv.log(x)

    def logarithmic(self,m,z,poly,interval=True):
        lib=iv if interval else mp;cv=iq if interval else rat
        m=iv.mpf(m) if interval else midpoint(m)
        p=list(map(cv,poly));b=sum(p[l]/(2*l+1) for l in range(3))
        zero=lo(m)==hi(m)==0 if interval else m==0
        if zero:
            return -b*lib.log(-z)+sum(2*p[l]*sum(cv(F(1,2*j+1)) for j in range(l+1))/(2*l+1) for l in range(3))
        small=hi(abs(z))<lo(m)/2 if interval else abs(z)<m/2
        if small:
            coefficients=(self.logcoeff_iv if interval else self.logcoeff_mp)[tuple(poly)];y=z/m;value=coefficients[-1]
            for c in reversed(coefficients[:-1]):value=c+y*value
            value=-b*lib.log(m)+y*value
            if interval:
                ratio=abs(z)/(4*m);norm=cv(sum(abs(poly[l])/F(2*l+1) for l in range(3)))
                value+=symmetric(upper(norm*ratio**65/(65*(1-ratio))))
            return value
        beta=(1-4*m/z)**cv(F(1,2));lr=lib.log(-z/m)+2*lib.log((1+beta)/2)
        return -sum(p[l]*(lib.log(m)+beta**(2*l+1)*lr-2*sum(beta**(2*j)/(2*(l-j)+1) for j in range(l+1)))/(2*l+1) for l in range(3))

    def curvature(self,z,interval=True):
        mass=iq(self.mass);ans=iv.mpc(0) if interval else mp.mpc(0)
        for shift,weight in [(0,1),(1,-2),(2,1)]:
            ans+=weight*self.logarithmic(mass+shift,z,self.pzero,interval)
            for lam in self.mid:ans+=weight*self.logarithmic(lam+mass+shift,z,self.pplus,interval)
        coefficients=[a*b for a,b in zip(self.tail_mid,self.weight_moments)]
        if not interval:coefficients=list(map(midpoint,coefficients))
        ans+=sum(c*z**n for n,c in enumerate(coefficients))
        return ans

    def H(self,z,interval=True):
        A=self.A if interval else midpoint(self.A)
        return (A/2 if self.ch==0 else -A)+self.scale*z*self.curvature(z,interval)

    def integral_bounds(self,zbox,subdivisions=128):
        """Finite eigenvalue uncertainty and central curvature derivative bounds."""
        variation=iv.mpf(0);first=iv.mpf(0);second=iv.mpf(0)
        modes=[(iq(self.mass),iq(self.mass),self.pzero)]+[(lam+iq(self.mass),mid+iq(self.mass),self.pplus) for lam,mid in zip(self.intervals,self.mid)]
        for lam,mid,poly in modes:
            delta=upper(abs(lam-mid));iszero=lo(lam)==hi(lam)==0
            radial=upper(abs(zbox))
            if lo(lam)>hi(radial)/2:
                distances=[iv.mpf(lo(lam+j-radial/4)) for j in range(3)]
                norm=iq(sum(abs(poly[l])/F(2*l+1) for l in range(3)))
                base=2/(distances[0]*distances[1]*distances[2])
                variation+=norm*delta*base
                first+=norm*base/4
                second+=norm*base*sum(1/x for x in distances)/16
                continue
            stack=[(F(j,subdivisions),F(j+1,subdivisions),0) for j in range(subdivisions)]
            while stack:
                a,b,depth=stack.pop();beta=iv.mpf([iq(a).a,iq(b).b]);t=(1-beta*beta)/4
                x=lam-t*zbox;dist=[iv.mpf(lo(abs(x+j))) for j in range(3)]
                if (not iszero and lo(dist[0])<=0) or any(lo(v)<=0 for v in dist[1:]):
                    if depth>=60:raise ArithmeticError('A transverse parameter interval still includes a propagator singularity.')
                    center=(a+b)/2;stack.extend([(a,center,depth+1),(center,b,depth+1)]);continue
                beta2=beta*beta;pbound=upper(abs(iq(poly[0])+beta2*(iq(poly[1])+beta2*iq(poly[2]))));measure=iq(b-a)*pbound
                if iszero:
                    zz=iv.mpf(lo(abs(zbox)));g1=2/(zz*dist[1]*dist[2]);g2=2/(zz*zz*dist[1]*dist[2])+g1*upper(t)*(1/dist[1]+1/dist[2])
                else:
                    deriv=2/(dist[0]*dist[1]*dist[2]);variation+=measure*delta*deriv
                    g1=upper(t)*deriv;g2=upper(t*t)*deriv*sum(1/v for v in dist)
                first+=measure*g1;second+=measure*g2
        # Central comparison tail is a polynomial, whose derivatives are exact.
        radius=upper(abs(zbox))
        first+=sum(n*abs(c*w)*radius**(n-1) for n,(c,w) in enumerate(zip(self.tail_mid,self.weight_moments)) if n>=1)
        second+=sum(n*(n-1)*abs(c*w)*radius**(n-2) for n,(c,w) in enumerate(zip(self.tail_mid,self.weight_moments)) if n>=2)
        return upper(variation),upper(first),upper(second)

    def tail_uncertainty(self,zbox):
        radius=upper(abs(zbox));ratio=radius/(4*self.minimum_tail_mass)
        if hi(ratio)>=1:raise ArithmeticError('Tail power-series disk does not cover this point.')
        uncertainty=sum(abs(a-b)*w*radius**n for n,(a,b,w) in enumerate(zip(self.tail_coeff,self.tail_mid,self.weight_norms)))
        P=self.order;b=self.lower_quadratic;norm=iq(sum(abs(self.pplus[l])/F(2*l+1) for l in range(3)))
        remainder=norm*(radius/4)**(P+1)*self.power_sums[2*P+6]/b**(P+3)*(P+2-(P+1)*ratio)/(1-ratio)**2
        return upper(uncertainty+remainder)
