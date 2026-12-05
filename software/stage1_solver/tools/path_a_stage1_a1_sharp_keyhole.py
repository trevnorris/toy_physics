"""Finite sharp-cutoff keyholes including the previously excluded axis strip.

The outer circular integral is evaluated directly by interval homotopy. This
does not assert that the unbounded exterior contains only the known family.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_sharp_series_jet import SharpSeries
from path_a_stage1_a1_r2_interval_census_bank import Enclosure,iq,lo,hi,beta_integral,arg,zero_excluded,interval_text

iv=mp.iv

class SharpBoundary:
    def __init__(self,model):self.channels={model.mass:model.poly};self.thresholds=[model.mass]
    def first_cut(self,ch,crossed=None):
        if crossed is not None:return mp.mpf(0)
        mass,poly=next(iter(self.channels.items()));p=poly[ch]
        if mass:return 4*mp.mpf(mass.numerator)/mass.denominator
        return mp.mpf(0) if sum(p[l]/F(2*l+1) for l in range(3)) else None

class SharpBank(Enclosure):
    def __init__(self,model,ch,adjacent):
        self.model=model;self.b=SharpBoundary(model);self.ch=ch;self.scale=1 if ch==0 else 6
        self.crossed=model.mass if adjacent else None;self.order=model.order;self.endpoints={};self.A=model.A;self.constant=self.A/2 if ch==0 else -self.A
        self.integrals={(model.mass,n):sum(model.poly[ch][l]*beta_integral(l,n) for l in range(3)) for n in range(65)}
    def entire(self,z,derivative=False):
        coefficients=self.model.coeff[self.ch]
        if derivative:
            value=self.order*coefficients[-1]
            for n in range(self.order-1,0,-1):value=n*coefficients[n-1]+z*value
        else:
            value=coefficients[-1]
            for c in reversed(coefficients[:-1]):value=c+z*value
            value=self.model.constants[self.ch]+z*value
        radius=abs(z)/4;norm=iq(sum(abs(self.model.poly[self.ch][l])/F(2*l+1) for l in range(3)))
        if derivative:error=norm*radius**self.order/(4*(self.order+1)*math.factorial(self.order)*(1-radius/(self.order+2)))
        else:error=norm*radius**(self.order+1)/((self.order+1)*math.factorial(self.order+1)*(1-radius/(self.order+2)))
        e=hi(error);return value+iv.mpf([-e,e])
    def full(self,a,b,bank):
        value=super().full(a,b,bank);x=iv.mpf([iq(a).a,iq(b).b])
        return value+self.scale*x*self.entire(x)
    def rectangle(self,a,b,bank):return self.full(a,b,bank)
    def physical_bound(self,radius):
        r=iq(radius);norm=iq(sum(abs(self.model.poly[self.ch][l])/F(2*l+1) for l in range(3)))
        value=super().physical_bound(radius)+self.scale*r*(abs(self.model.constants[self.ch])+norm*(iv.exp(r/4)-1))
        if self.crossed is not None and self.model.mass==0:
            value+=2*iv.pi*self.scale*r*abs(iq(sum(self.model.poly[self.ch][l]/F(2*l+1) for l in range(3))))
        return value
    def gap_derivative(self,a,b,bank):
        x=iv.mpf([iq(a).a,iq(b).b]);return super().gap_derivative(a,b,bank)+self.scale*x*self.entire(x,True)
    def gap_second_bound(self,center,radius):
        z=iq(center+radius);norm=iq(sum(abs(self.model.poly[self.ch][l])/F(2*l+1) for l in range(3)))
        return super().gap_second_bound(center,radius)+self.scale*norm*iv.exp(z/4)*(iv.mpf(1)/2+z/32)
    def small_circle(self,epsilon):
        if not (lo(abs(self.constant))==hi(abs(self.constant))==0 and self.model.mass==0):return super().small_circle(epsilon)
        r=iq(epsilon);poly=self.model.poly[self.ch];b=-self.scale*iq(sum(poly[l]/F(2*l+1) for l in range(3)))
        a=self.scale*(self.model.constants[self.ch]+sum(iq(2*poly[l]/F(2*l+1))*sum(iq(F(1,2*j+1)) for j in range(l+1)) for l in range(3)))
        if self.crossed is not None:a-=2*iv.j*iv.pi*b
        Lup=a+b*(iv.log(r)-iv.j*iv.pi);Ldown=a+b*(iv.log(r)+iv.j*iv.pi)
        dominant=r*(abs(a+b*iv.log(r))-iv.pi*abs(b));norm=iq(sum(abs(poly[l])/F(2*l+1) for l in range(3)))
        remainder=self.scale*r*norm*(iv.exp(r/4)-1)
        spec={'radius':str(epsilon),'type':'zero Einstein coefficient, massless sharp curvature','leading_constant':str(a),'leading_logarithm':str(b),'dominant_modulus_lower':mp.nstr(lo(dominant),85),'remainder_upper':mp.nstr(hi(remainder),85)}
        if lo(dominant)<=hi(remainder):return None,spec
        phase=2*iv.pi+arg(Ldown/Lup)+arg(self.endpoint(epsilon,-1)/(r*Ldown))-arg(self.endpoint(epsilon,1)/(r*Lup))
        return phase,spec

def main():
    p=argparse.ArgumentParser();p.add_argument('--population',required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    mp.mp.dps=110;iv.dps=100;model=SharpSeries(dict(populations())[a.population]);out={}
    def text(x):return mp.nstr(x,85)
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    emit('scope',{'regulator':'R1','population':a.population,'radii':[40,80,160],'domain':'Physical and +1 adjacent keyholes inside each circle, including the earlier excluded axis strip. Exact bank continuations and real-bank pole detours are used; no finite i-epsilon replaces a bank.',
                  'integral':'Exact local Log H primitives on interval zero-excluding images; H=K/z. Entire channels use a full circle. Origin multiplicities are recorded separately.',
                  'exterior':'Unbounded exterior is not covered by these finite contours.'})
    results=[]
    for ch,channel in enumerate(['FW','FR']):
        total=sum(model.poly[ch][l]/F(2*l+1) for l in range(3))
        for adjacent in [0,1]:
            sheet='physical' if adjacent==0 else 'adjacent_plus1';key=channel+'_'+sheet
            if adjacent and model.mass==0 and total==0:
                emit(key+'_alias',{'identical_to':channel+'_physical','exact_zero_monodromy':True});continue
            bank=SharpBank(model,ch,adjacent);first=bank.b.first_cut(ch,bank.crossed)
            zeroA=lo(abs(model.A))==hi(abs(model.A))==0
            originH=0 if not zeroA else (2 if model.mass and total==0 else 1)
            for R in [40,80,160]:
                name=key+'_R'+str(R);cache={};phase=iv.mpf(0);pieces=[]
                def endpoint(frac):
                    if frac not in cache:
                        if frac==0:cache[frac]=bank.endpoint(F(R),1)
                        elif frac==1:cache[frac]=bank.endpoint(F(R),-1)
                        else:
                            angle=2*iv.pi*iq(frac);z=R*iv.mpc(iv.cos(angle),iv.sin(angle));cache[frac]=model.H(z,ch,adjacent,True)
                    return cache[frac]
                stack=[(F(j,16),F(j+1,16),0) for j in reversed(range(16))]
                while stack:
                    left,right,depth=stack.pop();angles=iv.mpf([(2*iv.pi*iq(left)).a,(2*iv.pi*iq(right)).b]);z=R*iv.mpc(iv.cos(angles),iv.sin(angles));image=model.H(z,ch,adjacent,True)
                    if zero_excluded(image):
                        l,r=endpoint(left),endpoint(right);change=arg(r*iv.mpc(l.real,-l.imag))
                        if hi(change)-lo(change)<mp.mpf('1e-30'):
                            phase+=change;pieces.append({'left_turns':str(left),'right_turns':str(right),'phase_interval':[text(lo(change)),text(hi(change))]});continue
                    if depth>300:raise ArithmeticError('Outer contour precision exhausted; no zero count asserted.')
                    mid=(left+right)/2;stack.extend([(mid,right,depth+1),(left,mid,depth+1)])
                emit(name+'_outer_raw',{'phase_enclosure':[text(lo(phase)),text(hi(phase))],'zero_excluding_segments':pieces})
                if first is None:
                    winding=phase/(2*iv.pi);excluded_origin=originH;ir=None
                else:
                    start=F(str(first)) if first>0 else F(1,10**20)
                    if first==0:
                        inner,ir=bank.small_circle(start);emit(name+'_IR',ir)
                        if inner is None:emit(name+'_unresolved',{'reason':'Inner-circle comparison inconclusive.'});results.append(False);continue
                    else:inner=iv.mpf(0);ir=None
                    up,nu,du=bank.bank_integral(start,F(R),1,emit,name);down,nd,dd=bank.bank_integral(start,F(R),-1,emit,name)
                    winding=(phase+up-down-inner)/(2*iv.pi);excluded_origin=originH if first>0 else 0
                emit(name+'_raw_winding',{'interval':[text(lo(winding)),text(hi(winding))],'analytic_origin_H_order_subtracted':excluded_origin})
                low=mp.ceil(lo(winding));high=mp.floor(hi(winding));count=int(low)-excluded_origin if low==high else None
                emit(name+'_assessment',{'finite_nonzero_H_zero_count':count,'unique_integer':int(low) if low==high else None,'origin_K_order_when_analytic':originH+1 if first is None or first>0 else None,'domain':'Inside this radius on the specified bank atlas, with any explicitly recorded bank detours. The tiny excluded disk has the separately recorded dominance proof.'})
                results.append(count is not None)
    emit('coverage',{'all_requested_finite_counts_enclosed':all(results),'nonaliased_contours':len(results),'global_exterior_complete':False})

if __name__=='__main__':main()
