#!/usr/bin/env python3
"""Interval-homotopy evaluation of the argument-principle keyhole integral.

The logarithmic derivative has the exact primitive Log H on each certified
zero-free image rectangle. Integer winding is never inferred from a phase grid.
Scientific use requires the pooled guard. Results precede validity decisions.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import sympy as sy
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import BoundaryKernel


iv=mp.iv
def iq(x):
    x=F(x);return iv.mpf(x.numerator)/x.denominator
def lo(x):return mp.mpf(x._mpi_[0])
def hi(x):return mp.mpf(x._mpi_[1])
def point(x):return (lo(x)+hi(x))/2
def fpoint(x):return F(str(x))
def textnum(x):return mp.nstr(x,45)
def interval_text(x):return [textnum(lo(x)),textnum(hi(x))]
def eval_exact(expr):
    e=sy.sympify(expr)
    if e.is_Rational:return iq(F(int(e.p),int(e.q)))
    if e==sy.pi:return iv.pi
    if e==sy.I:return iv.j
    if e.func==sy.Add:return sum(eval_exact(x) for x in e.args)
    if e.func==sy.Mul:
        ans=iv.mpf(1)
        for x in e.args:ans*=eval_exact(x)
        return ans
    if e.func==sy.Pow:return eval_exact(e.args[0])**eval_exact(e.args[1])
    if e.func==sy.log:return iv.ln(eval_exact(e.args[0]))
    raise ValueError(str(e))
def arg(z):return iv.atan2(z.imag,z.real)
def zero_excluded(z):return lo(z.real)>0 or hi(z.real)<0 or lo(z.imag)>0 or hi(z.imag)<0
def maxabs(x):return max(abs(lo(x)),abs(hi(x)))
def beta_integral(l,n):
    return F(2**n*math.factorial(n),math.prod(2*l+1+2*j for j in range(n+1)))


class Enclosure:
    def __init__(self,boundary,ch,crossed,record):
        self.b=boundary;self.ch=ch;self.crossed=crossed;self.scale=1 if ch==0 else 6
        self.coeff=[(r['power']-1,eval_exact(r['constant']),eval_exact(r['log_minus_z'])) for r in record['series_coefficients']]
        self.order=len(self.coeff);self.maximum=max(boundary.thresholds);self.endpoints={}
        self.A=iv.mpf(0)
        # A was independently derived exactly in the saved exterior operands.
        self.A=eval_exact(record['A_over_hLambda2'])
        self.constant=self.A/2 if ch==0 else -self.A
        self.integrals={(m,n):sum(p[ch][l]*beta_integral(l,n) for l in range(3)) for m,p in boundary.channels.items() for n in range(65)}

    def physical_bound(self,radius):
        r=iq(radius);answer=abs(self.constant)
        for mass,ps in self.b.channels.items():
            p=ps[self.ch];norm=sum(abs(p[l])/F(2*l+1) for l in range(3))
            if mass==0:
                val=iq(norm)*(abs(iv.ln(r))+iv.pi)+sum(iq(2*abs(p[l])/F(2*l+1))*sum(iq(F(1,2*j+1)) for j in range(l+1)) for l in range(3))
            else:
                ratio=r/(4*iq(mass));val=iq(norm)*(abs(iv.ln(iq(mass)))+ratio/(1-ratio))
            answer+=self.scale*r*val
        return answer

    def full(self,a,b,bank):
        s=iv.mpf([iq(a).a,iq(b).b]);real=iv.mpf(0);imag=iv.mpf(0)
        for mass,ps in self.b.channels.items():
            poly=ps[self.ch];co=[iq(v) for v in poly]
            if not any(poly):continue
            if mass==0:
                re=-sum(co[l]*(iv.ln(s)-2*sum(iq(F(1,2*j+1)) for j in range(l+1)))/(2*l+1) for l in range(3))
                cut=iq(sum(poly[l]/F(2*l+1) for l in range(3)));im=bank*iv.pi*cut
                monore=iv.mpf(0);monoim=2*iv.pi*cut
            else:
                lam=iq(mass);norm=iq(sum(abs(poly[l])/F(2*l+1) for l in range(3)))
                if b<=mass:
                    r=s/(4*lam);re=-iq(self.integrals[mass,0])*iv.ln(lam)
                    re+=sum(iq(self.integrals[mass,n])*r**n/n for n in range(1,65))
                    error=norm*r**65/(65*(1-r));re+=iv.mpf([-hi(error),hi(error)])
                else:
                    if a>=4*mass:
                        beta=iv.sqrt(iv.mpf([iq(1-4*mass/a).a,iq(1-4*mass/b).b]))
                        lr=iv.ln(s/lam)+2*iv.ln((1+beta)/2)
                        js=[(iv.ln(lam)+beta**(2*l+1)*lr-2*sum(beta**(2*j)/(2*(l-j)+1) for j in range(l+1)))/(2*l+1) for l in range(3)]
                    elif b<=4*mass:
                        beta=iv.sqrt(iv.mpf([iq(4*mass/b-1).a,iq(4*mass/a-1).b]))
                        theta=iv.atan2(iv.mpf(1),beta)
                        js=[(iv.ln(lam)+2*(-1)**l*beta**(2*l+1)*theta-2*sum((-1)**j*beta**(2*j)/(2*(l-j)+1) for j in range(l+1)))/(2*l+1) for l in range(3)]
                    else:raise ValueError('An interval straddles an unsplit threshold')
                    re=-sum(c*j for c,j in zip(co,js))
                if a>=4*mass:
                    beta=iv.sqrt(iv.mpf([iq(1-4*mass/a).a,iq(1-4*mass/b).b]));cut=sum(co[l]*beta**(2*l+1)/(2*l+1) for l in range(3));im=bank*iv.pi*cut
                    monore=iv.mpf(0);monoim=2*iv.pi*cut
                elif b<=4*mass:
                    beta=iv.sqrt(iv.mpf([iq(4*mass/b-1).a,iq(4*mass/a-1).b]));im=iv.mpf(0);monoim=iv.mpf(0)
                    monore=-bank*2*iv.pi*sum(co[l]*(-1)**l*beta**(2*l+1)/(2*l+1) for l in range(3))
                else:raise ValueError('Unsplit threshold')
            real+=re;imag+=im
            if self.crossed is not None and mass<=self.crossed:real+=monore;imag+=monoim
        return self.constant+self.scale*s*iv.mpc(real,imag)

    def remainder(self,a,b):
        R=iq(a);total=iv.mpf(0);N=self.order
        for mass,ps in self.b.channels.items():
            if mass==0:continue
            lam=iq(mass);r=4*lam/R
            for l,w in enumerate(ps[self.ch]):
                if not w:continue
                bs_exact=[sy.binomial(sy.Rational(2*l+1,2),n) for n in range(N+1)]
                bc=[iq(abs(F(int(v.p),int(v.q)))) for v in bs_exact]
                lc=[iv.mpf(0)]+[iq(F(math.comb(2*n,n),2*n*4**n)) for n in range(1,N+1)]
                rb=bc[N]*r**N/(1-r);rl=lc[N]*r**N/(1-r)
                bs=sum(bc[n]*r**n for n in range(N));ls=sum(lc[n]*r**n for n in range(N))
                lost=sum(bc[i]*lc[j]*r**(i+j) for i in range(N) for j in range(N) if i+j>=N)
                product=lost+rb*(ls+rl)+bs*rl
                jr=((abs(iv.ln(lam))+iv.ln(R)+iv.pi)*rb+2*product)/(2*l+1)
                if self.crossed is not None and mass<=self.crossed:jr+=2*iv.pi*rb/(2*l+1)
                total+=self.scale*iq(abs(w))*jr
        return iq(b)*total

    def rectangle(self,a,b,bank):
        if a>8*self.maximum and a>4:
            s=iv.mpf([iq(a).a,iq(b).b]);value=sum(s**power*(ca+cb*(iv.ln(s)-bank*iv.j*iv.pi)) for power,ca,cb in self.coeff)
            error=hi(self.remainder(a,b));return value+iv.mpc(iv.mpf([-error,error]),iv.mpf([-error,error]))
        return self.full(a,b,bank)

    def endpoint(self,x,bank):
        key=(x,bank)
        if key not in self.endpoints:self.endpoints[key]=self.full(x,x,bank)
        return self.endpoints[key]

    def gap_derivative(self,a,b,bank):
        s=iv.mpf([iq(a).a,iq(b).b]);derivative=iv.mpf(0)
        for mass,ps in self.b.channels.items():
            poly=ps[self.ch];co=[iq(v) for v in poly]
            if not any(poly):continue
            if mass==0:
                derivative-=iq(sum(poly[l]/F(2*l+1) for l in range(3)))/s
                continue
            lam=iq(mass)
            if b<=mass:
                r=s/(4*lam)
                part=sum(iq(self.integrals[mass,n])*r**(n-1)/(4*lam) for n in range(1,65))
                norm=iq(sum(abs(poly[l])/F(2*l+1) for l in range(3)))
                error=hi(norm*r**64/(4*lam*(1-r)));part+=iv.mpf([-error,error])
            else:
                beta=iv.sqrt(iv.mpf([iq(4*mass/b-1).a,iq(4*mass/a-1).b]));theta=iv.atan2(iv.mpf(1),beta);db=-2*lam/(s*s*beta)
                jp=[(2*(-1)**l*((2*l+1)*beta**(2*l)*theta-beta**(2*l+1)/(1+beta*beta))-4*sum(j*(-1)**j*beta**(2*j-1)/(2*(l-j)+1) for j in range(1,l+1)))*db/(2*l+1) for l in range(3)]
                part=-sum(c*v for c,v in zip(co,jp))
            if self.crossed is not None and mass<=self.crossed:
                beta=iv.sqrt(iv.mpf([iq(4*mass/b-1).a,iq(4*mass/a-1).b]));db=-2*lam/(s*s*beta)
                part-=bank*2*iv.pi*sum(co[l]*(-1)**l*beta**(2*l)*db for l in range(3))
            derivative+=part
        curvature=(self.full(a,b,bank)-self.constant)/(self.scale*s)
        return self.scale*(curvature.real+s*derivative)

    def gap_second_bound(self,center,radius):
        x=iq(center);r=iq(radius);first=iv.mpf(0);second=iv.mpf(0)
        for mass,ps in self.b.channels.items():
            poly=ps[self.ch]
            if not any(poly):continue
            if mass==0:
                b=iq(abs(sum(poly[l]/F(2*l+1) for l in range(3))));first+=b/(x-r);second+=b/(x-r)**2;continue
            lam=iq(mass);norm=iq(sum(abs(poly[l])/F(2*l+1) for l in range(3)));den=lam-(x+r)/4
            first+=norm/(4*den);second+=norm/(16*den**2)
            if self.crossed is not None and mass<=self.crossed:
                ymin=(4*lam-x-r)/(x+r);ymax=(4*lam+x+r)/(x-r)
                for l,w in enumerate(poly):
                    power=F(2*l+1,2);v1=max(hi(ymin**iq(power-1)),hi(ymax**iq(power-1)));v2=max(hi(ymin**iq(power-2)),hi(ymax**iq(power-2)))
                    pref=2*iv.pi*iq(abs(w))/iq(2*l+1)
                    first+=pref*iq(power)*4*lam/(x-r)**2*v1
                    second+=pref*(iq(abs(power*(power-1)))*16*lam**2/(x-r)**4*v2+iq(power)*8*lam/(x-r)**3*v1)
        return self.scale*(2*first+(x+r)*second)

    def bank_pole(self,a,b,bank):
        gap=self.b.first_cut(self.ch,None)
        if gap is None or gap<=0 or a<=0 or b>=F(str(gap)):return None
        va=self.endpoint(a,bank).real;vb=self.endpoint(b,bank).real
        opposite=(hi(va)<0 and lo(vb)>0) or (lo(va)>0 and hi(vb)<0)
        if not opposite:return None
        derivative=self.gap_derivative(a,b,bank)
        if lo(derivative)<=0<=hi(derivative):return None
        left,right=a,b;left_positive=lo(va)>0
        while right-left>F(1,10**40)*(1+left):
            mid=(left+right)/2;vm=self.endpoint(mid,bank).real
            if lo(vm)<=0<=hi(vm):return None
            if (lo(vm)>0)==left_positive:left=mid
            else:right=mid
        center=(left+right)/2;distance=min(center,F(str(gap))-center);radius=min(F(1,10**20)*(1+center),distance/100)
        if radius<=right-left:return None
        hv=self.endpoint(center,bank).real;hp=self.gap_derivative(center,center,bank);bound=self.gap_second_bound(center,radius)
        margin=iq(radius)*lo(abs(hp))-hi(abs(hv))-bound*iq(radius)**2/2
        raw={'real_z_bracket':[str(left),str(right)],'z_over_Lambda2':textnum(point(iq(center))),'bank':bank,'analytic_gap_endpoint':textnum(gap),'detour_radius':str(radius),'H_at_center':interval_text(hv),'H_prime_at_center':interval_text(hp),'H_second_modulus_upper':textnum(hi(bound)),'Rouche_margin':interval_text(margin),'interval_derivative_on_original_segment':interval_text(derivative),'interpretation':'Real pole on the selected bank. Continue that bank analytically through a small disk in the threshold-free gap; use an outward semicircle. This is not a Yukawa prescription.'}
        return raw,margin

    def bank_integral(self,start,end,bank,emit,label):
        nodes={start,end,*[4*m for m in self.b.thresholds if start<4*m<end]}
        if start>0:
            x=start
            while x<end:x*=16;nodes.add(min(x,end))
        nodes=sorted(nodes);total=iv.mpf(0);pieces=0;depthmax=0;lowest_clearance=mp.inf
        for index,(left,right) in enumerate(zip(nodes[:-1],nodes[1:])):
            subtotal=iv.mpf(0);stack=[(left,right,0)];accepted=[]
            while stack:
                a,b,depth=stack.pop();box=self.rectangle(a,b,bank)
                if zero_excluded(box):
                    za=self.endpoint(a,bank);zb=self.endpoint(b,bank);change=arg(zb*iv.mpc(za.real, -za.imag))
                    if hi(change)-lo(change)<mp.mpf('1e-18'):
                        subtotal+=change;accepted.append([str(a),str(b),interval_text(change)]);depthmax=max(depthmax,depth);pieces+=1;continue
                else:
                    pole=self.bank_pole(a,b,bank)
                    if pole is not None:
                        emit(label+'_bank'+str(bank)+'_pole_candidate_'+str(pieces)+'_depth'+str(depth),pole[0])
                        # Forward upper-bank detour is counterclockwise; forward
                        # lower-bank detour is clockwise and is reversed in the
                        # full keyhole. The analytic disk contains exactly one zero.
                        if lo(pole[1])>0:
                            emit(label+'_bank'+str(bank)+'_pole_'+str(pieces),{'isolated':True,'candidate':pole[0]})
                            subtotal+=bank*iv.pi;depthmax=max(depthmax,depth);pieces+=1;continue
                if depth>300:raise ArithmeticError('Interval refinement exceeded available precision; no count is asserted.')
                middle=(a+b)/2;stack.append((middle,b,depth+1));stack.append((a,middle,depth+1))
            total+=subtotal
            emit(label+'_bank'+str(bank)+'_segment'+str(index),{'s_interval':[str(left),str(right)],'zero_free_subintervals':accepted,'phase_integral_enclosure':interval_text(subtotal)})
        return total,pieces,depthmax

    def small_circle(self,eps):
        r=iq(eps);up=self.endpoint(eps,1);down=self.endpoint(eps,-1)
        if self.crossed is not None and self.crossed>0:
            c=2*iv.j*iv.pi*self.scale*sum(iq(p[self.ch][2])*(4*iq(m))**iq(F(5,2))/5 for m,p in self.b.channels.items() if 0<m<=self.crossed)
            dominant=abs(c)*r**iq(F(-3,2));remainder=self.physical_bound(eps)
            for m,p in self.b.channels.items():
                if not (0<m<=self.crossed):continue
                ratio=r/(4*iq(m))
                for l,w in enumerate(p[self.ch]):
                    pref=2*iv.pi*self.scale*iq(abs(w))/(2*l+1)*(4*iq(m))**iq(F(2*l+1,2))*r**iq(F(1-2*l,2))
                    remainder+=pref*(iq(F(5,2))*ratio*(1+ratio)**iq(F(3,2)) if l==2 else (1+ratio)**iq(F(2*l+1,2)))
            leadup=iv.j*c*r**iq(F(-3,2));leaddown=-leadup;phase=-3*iv.pi
            spec={'type':'positive-threshold adjacent sheet','exponent':'-3/2'}
        else:
            azero=lo(abs(self.constant))==0 and hi(abs(self.constant))==0
            if not azero:
                leadup=leaddown=self.constant;dominant=abs(self.constant);remainder=self.physical_bound(eps)-abs(self.constant);phase=iv.mpf(0)
                spec={'type':'nonzero Einstein coefficient','exponent':'0'}
            else:
                a=iv.mpc(0);b=iv.mpc(0)
                for m,p in self.b.channels.items():
                    poly=p[self.ch];total=sum(poly[l]/F(2*l+1) for l in range(3))
                    if m==0:
                        b-=self.scale*iq(total)
                        a+=self.scale*sum(iq(2*poly[l]/F(2*l+1))*sum(iq(F(1,2*j+1)) for j in range(l+1)) for l in range(3))
                        if self.crossed is not None:a+=2*iv.j*iv.pi*self.scale*iq(total)
                    else:a-=self.scale*iq(total)*iv.ln(iq(m))
                d=1
                if maxabs(a.real)+maxabs(a.imag)+maxabs(b.real)+maxabs(b.imag)==0:
                    d=2;a=self.scale*sum(iq(self.integrals[m,1])/(4*iq(m)) for m in self.b.thresholds if m>0)
                Lup=a+b*(iv.ln(r)-iv.j*iv.pi);Ldown=a+b*(iv.ln(r)+iv.j*iv.pi)
                leadup=r**d*Lup;leaddown=r**d*Ldown
                dominant=r**d*(abs(a+b*iv.ln(r))-iv.pi*abs(b));remainder=iv.mpf(0)
                for m,p in self.b.channels.items():
                    if m==0:continue
                    norm=iq(sum(abs(p[self.ch][l])/F(2*l+1) for l in range(3)));ratio=r/(4*iq(m))
                    remainder+=self.scale*r*norm*ratio**d/(d*(1-ratio))
                phase=2*iv.pi*d+arg(Ldown/Lup);spec={'type':'vanishing Einstein coefficient','exponent':str(d)}
        ratio=hi(remainder)/lo(dominant) if lo(dominant)>0 else mp.inf
        spec.update({'radius':str(eps),'dominant_modulus_lower':textnum(lo(dominant)),'remainder_upper':textnum(hi(remainder)),'relative_upper':textnum(ratio)})
        if ratio>=1:return None,spec
        return phase+arg(down/leaddown)-arg(up/leadup),spec

    def outer_circle(self,R):
        d,ca,cb=next(row for row in self.coeff if maxabs(row[1].real)+maxabs(row[1].imag)+maxabs(row[2].real)+maxabs(row[2].imag)>0)
        r=iq(R);up=self.endpoint(R,1);down=self.endpoint(R,-1)
        Lup=ca+cb*(iv.ln(r)-iv.j*iv.pi);Ldown=ca+cb*(iv.ln(r)+iv.j*iv.pi)
        return 2*iv.pi*d+arg(Ldown/Lup)+arg(down/(r**d*Ldown))-arg(up/(r**d*Lup))


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--outer',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--regulator',required=True);ap.add_argument('--population',required=True);ap.add_argument('--sheets',choices=['physical','adjacent'],required=True);a=ap.parse_args()
    mp.mp.dps=110;iv.dps=95;out={};outer=json.loads(a.outer.read_text());species=dict(populations())[a.population];boundary=BoundaryKernel(a.regulator,species)
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('method',{'integral':'(1/(2 pi i)) integral H-prime/H dz, H=K/z','bank_evaluation':'Exact logarithmic primitive on certified zero-free rectangles; real bank poles are isolated by monotonic interval derivatives and a complex-disk Rouche bound, then included by an outward analytic continuation detour.','interval_dps':95,'outer':'Saved uniform analytic no-zero bound plus endpoint ratios.','raw_before_checks':True})
    for channel,ch in [('FW',0),('FR',1)]:
        sheets=[None] if a.sheets=='physical' else boundary.thresholds
        for crossed in sheets:
            sheet='physical' if crossed is None else 'across_through_m2_'+str(crossed);key=a.regulator+'_'+a.population+'_'+channel+'_'+sheet;record=outer[key]
            if 'identical_to' in record:emit(key,record);continue
            cert=record['exterior_certificate']
            if cert is None:emit(key,{'exterior_certificate':None,'census':'not established'});continue
            e=Enclosure(boundary,ch,crossed,record);R=F(cert['R']);first=boundary.first_cut(ch,crossed);start=F(str(first)) if first is not None and first>0 else F(1,10**20)
            if first is None:emit(key,{'census':'no branch cut; requires entire-kernel treatment'});continue
            if first==0:
                inner,irspec=e.small_circle(start);emit(key+'_IR',irspec)
                if inner is None:emit(key,{'census':'small circle not certified'});continue
            else:inner=iv.mpf(0)
            outerphase=e.outer_circle(R);emit(key+'_outer',{'phase_enclosure':interval_text(outerphase),'R':str(R)})
            up,nu,du=e.bank_integral(start,R,1,emit,key);down,nd,dd=e.bank_integral(start,R,-1,emit,key)
            winding=(outerphase+up-down-inner)/(2*iv.pi)
            emit(key+'_raw_winding',{'winding_interval':interval_text(winding),'certified_bank_subintervals':nu+nd,'max_bisection_depth':max(du,dd),'excluded_small_disk':first==0})
            lower=mp.ceil(lo(winding));upper=mp.floor(hi(winding));integer=int(lower) if lower==upper else None
            emit(key+'_assessment',{'unique_integer_enclosed':integer,'H_zero_count_in_keyhole':integer,'massless_K_factor_included':bool(first>0),'K_zero_count_in_keyhole':None if integer is None else integer+int(first>0),'coordinate_isolation':'separate computation','exterior_source':key,'global_scope':'All finite nonzero zeros on this sheet only if the IR dominance proof applies, or if the physical cut starts above zero. The universal/degenerate zero at z=0 is reported separately.'})


if __name__=='__main__':main()
