"""Complete finite Euclidean intervals for the supplied smooth Dirac tower.

The reference tail is an infinite free-spectrum sum. Actual continuum mass
uncertainty, its entire logarithmic tail and analytic expansion errors are
retained separately. No outcome is required by the adaptive sign census.
"""
import argparse,json,math
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
import sympy as sy
from path_a_stage1_a1_r3_smooth_enclosed_logtail import EnclosedTower,moment
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi

mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
def txt(x):return mp.nstr(x,90)
def enc(x):
    if lo(x)==hi(x)==0:return ['0','0']
    pad=mp.mpf('1e-84')*(1+max(abs(lo(x)),abs(hi(x))))
    return [txt(lo(x)-pad),txt(hi(x)+pad)]
def rational(x):return F(int(sy.numer(x)),int(sy.denom(x)))

def power_sum(J,p,K=16):
    """Euler--Maclaurin enclosure of sum n^-p, n>=J."""
    value=F(1,(p-1)*J**(p-1))+F(1,2*J**p)
    for k in range(1,K):
        value+=rational(sy.bernoulli(2*k))*F(math.prod(range(p,p+2*k-1)),math.factorial(2*k)*J**(p+2*k-1))
    error=abs(rational(sy.bernoulli(2*K)))*F(math.prod(range(p,p+2*K-1)),math.factorial(2*K)*J**(p+2*K-1))
    return iv.mpf([iq(value-error).a,iq(value+error).b])

class Axis:
    def __init__(self,source,mass,qmax,order=24):
        self.r=F(mass)**2;self.order=order
        self.model=EnclosedTower(source,8192,dict(populations())['Pop-D_m'+mass],0)
        eps=iq(F(source['continuum_operands']['epsilon']))
        self.L=2*iv.ln(iv.sqrt((1+eps)/eps)+iv.sqrt((1+eps)/eps+1))
        self.a=(iv.pi/self.L)**2
        alpha=eps/(1+eps);self.C=4*alpha*self.L;self.beta=4*self.C/self.L
        self.N=max(80,int(mp.ceil(mp.sqrt(8*(mp.mpf(qmax)/4+2+mp.mpf(self.r.numerator)/self.r.denominator)/lo(self.a)))))
        self.J=self.N+2
        def delta(n):
            k2=self.a*iq(F(n,n-1))**2+8*alpha/n+iq(F(2,n*n))
            return 2+2*self.C/self.L+self.beta*iv.ln(iv.sqrt(k2)*self.L*n/2)
        self.Dstart=delta(self.J);self.b=self.a-2/iq(self.J)**2
        self.ps={p:power_sum(self.J,p) for p in range(2,2*order+9,2)}
        self.reference=[];self.actual=[]
        for j,lam in enumerate(self.model.intervals,1):
            self.actual.append(lam)
            self.reference.append(iq(F(txt((lo(lam)+hi(lam))/2))))
        for j in range(81,self.N+1):
            n=j+1;free=self.a*n*n
            self.reference.append(free)
            self.actual.append(iv.mpf([(free-2).a,(free+delta(n)).b]))
        self.log_errors=[];self.reciprocal_errors=[]
        for lam,ref in zip(self.actual,self.reference):
            self.log_errors.append(iv.mpf(hi(abs(iv.ln((lam+iq(self.r))/(ref+iq(self.r)))))))
            self.reciprocal_errors.append(iv.mpf(hi(abs(1/(lam+iq(self.r))-1/(ref+iq(self.r))))))
        def log_sum_upper(p):
            M=4*self.J
            finite=sum(iv.ln(iq(F(n,self.J)))/n**p for n in range(self.J,M+1))
            return finite+iq(F(1,M**(p-1)))*(iv.ln(iq(F(M,self.J)))/(p-1)+iq(F(1,(p-1)**2)))
        self.tail_log=(self.Dstart*self.ps[2]+self.beta*log_sum_upper(2))/self.b
        self.tail_reciprocal=(self.Dstart*self.ps[4]+self.beta*log_sum_upper(4))/(self.a*self.b)
        self.poly=self.model.pzero
        self.norm=sum(self.poly[l]/F(2*l+1) for l in range(3))
        self.moments=[sum(self.poly[l]*moment(l,j) for l in range(3)) for j in range(order+1)]
        self.square=[sum(F(math.comb(j,k))*self.r**(j-k)*F(2**(k+2)-2,(k+1)*(k+2)) for k in range(j+1)) for j in range(order+1)]
        self.tail_I1=sum((-1)**j*iq(self.square[j])*self.ps[2*j+2]/self.a**(j+1) for j in range(order+1))
        self.tail_I1_error=iq(self.r+2)**(order+1)*self.ps[2*order+4]/self.a**(order+2)
        self.tail_Ccoeff=[]
        for ell in range(order+1):
            self.tail_Ccoeff.append(sum((-1)**j*(j+1)*math.comb(j,ell)*iq(self.square[j-ell]*self.moments[ell])*self.ps[2*j+4]/self.a**(j+2) for j in range(ell,order+1)))
        self.total_reference_I1=self.model.I1(iq(self.r))+2*(sum(self.model.I1(x+iq(self.r)) for x in self.reference)+self.tail_I1)
        self.actual_I1_upper=[iv.mpf(hi(self.model.I1(iv.mpf(lo(x))+iq(self.r)))) for x in self.actual]
        self.zero_I1=self.model.I1(iq(self.r))

    def value(self,q):
        qq=iq(q);z=-iv.mpc(qq)
        curvature=sum(w*self.model.logarithmic(iq(self.r)+shift,z,self.poly,True) for shift,w in [(0,1),(1,-2),(2,1)])
        for ref in self.reference:
            curvature+=2*sum(w*self.model.logarithmic(ref+iq(self.r)+shift,z,self.poly,True) for shift,w in [(0,1),(1,-2),(2,1)])
        curvature+=2*sum(c*qq**ell for ell,c in enumerate(self.tail_Ccoeff))
        reference=qq*self.total_reference_I1/6-qq*qq*curvature
        P=self.order
        Cerror=iq(self.norm)*(P+2)*(iq(self.r+2)+qq/4)**(P+1)*self.ps[2*P+6]/self.a**(P+3)
        expansion=qq*self.tail_I1_error/3+2*qq*qq*Cerror
        mass=2*sum(iv.mpf(min(hi(lg),hi(qq*rc/6))) for lg,rc in zip(self.log_errors,self.reciprocal_errors))
        mass+=2*iv.mpf(min(hi(self.tail_log),hi(qq*self.tail_reciprocal/6)))
        err=iv.mpf(hi(expansion+mass))
        result=reference.real+iv.mpf([-hi(err),hi(err)])
        return result,{'reference_real':enc(reference.real),'reference_imaginary':enc(reference.imag),'expansion_error_upper':txt(hi(expansion)),'continuum_mass_error_upper':txt(hi(mass)),'enclosure':enc(result)}

    def derivative_bound(self,q):
        qq=iq(q)
        result=iv.mpf(min(mp.mpf(1),hi(qq*self.zero_I1/6)))
        result+=2*sum(iv.mpf(min(mp.mpf(1),hi(qq*x/6))) for x in self.actual_I1_upper)
        result+=qq*self.ps[2]/(3*self.b)
        return iv.mpf(hi(result))

    def origin(self,q0):
        q=iq(q0)
        lowerAhalf=(self.zero_I1+2*sum(self.model.I1(iv.mpf(hi(x))+iq(self.r)) for x in self.actual))/6
        inverse2=sum(1/(iv.mpf(lo(x))+iq(self.r))**2 for x in self.actual)+self.ps[4]/self.b**2
        logt=sum(2*self.poly[l]*sum(F(1,2*j+1) for j in range(l+1))/F(2*l+1) for l in range(3))
        loss=q*(iq(self.norm)*(-iv.ln(q)+2*iv.ln(1+q/4))+iq(logt)+2*iq(self.norm)*inverse2)
        return lowerAhalf-loss,{'q_upper':str(q0),'A_half_lower_comparison':enc(lowerAhalf),'upper_q_curvature_loss':enc(loss),'H_positive_margin':enc(lowerAhalf-loss),
            'reason':'For q<=q0<exp(-1), q*(-log(q)) increases. The massless zero-mode I0(x)<=-log(x)+2log(1+x) bounds both masses; positive modes use I0(lambda+x)<=1/lambda^2. The positive omitted Einstein tail is dropped only in this explicit lower bound, never in a kernel value.'}

def main():
    p=argparse.ArgumentParser();p.add_argument('--epsilon',required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    source=json.loads((D/('r3_interval_serialized8192_eps'+args.epsilon+'.json')).read_text())
    exterior=json.loads((D/'r3_dirac_mass_derivative.json').read_text());out={}
    journal=args.output.with_suffix('.raw.jsonl').open('x')
    def emit(k,v):
        out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
    def checkpoint():args.output.write_text(json.dumps(out,indent=2)+'\n')
    verification=json.loads((D/'r3_dirac_mass_derivative_precision_wolfram.json').read_text())
    literal=[]
    for stream in ['stdout','stderr']:
        literal.extend(line for line in (Path('_scratch/s11c/path_a_stage1_a1_r3_dirac_mass_derivative_precision_wolfram')/stream).read_text().splitlines() if '::' in line)
    emit('independent_derivative_raw',{'identity':verification['identity'],'kernel_messages':verification['kernel_messages'],'literal_messages':literal})
    identity=verification['identity']
    valid=not literal and str(verification['kernel_messages']['count'])=='0' and all(identity[k]=='0' for k in ['stable_Dirac_reduction_residual','derivative_residual','upper_residual','lower_residual']) and all(identity[k]=='False' for k in ['forbidden_mass_derivative_domain','forbidden_small_q_domain'])
    emit('independent_derivative_assessment',{'exact_derivative_bounds_verified':valid});checkpoint()
    if not valid:raise ArithmeticError('Derivative verification needs attention before finite-axis work.')
    emit('scope',{'epsilon':source['continuum_operands']['epsilon'],'channel':'R3-smooth Dirac spin 2','parameter':'q=Q^2/kappa^2','raw_stream':str(args.output.with_suffix('.raw.jsonl')),
        'reference':'Original 80 continuum midpoint modes, additional exact free-spectrum modes, and the complete free quadratic tail. The full actual tower is enclosed by the sharp mass-derivative inequality; no omitted KK contribution is assigned zero.',
        'power_sums':'Euler-Maclaurin through B30, with the integral remainder bounded by the B32 term using the uniform periodic-Bernoulli bound.',
        'tail_expansion':'Finite geometric expansions of 1/(lambda+r+s) and 1/(lambda+r+s+qt)^2, averaged over the exact square and beta moments. Positive-argument remainders are retained.',
        'interval_logic':'Each center value has complete mass/tail uncertainty. The bound on |dK_E/dlog(q)| encloses the entire adjacent log interval. Signs are measured; unresolved intervals remain explicit.'})
    for mass in ['0','0.1']:
        name='eps'+args.epsilon+'_m'+mass.replace('.','p');ext=exterior[name+'_raw'];qmax=ext['Q2_threshold'];model=Axis(source,mass,qmax);q0=F(1,10**6)
        emit(name+'_operands',{'base_mass_squared':str(model.r),'N_positive_reference_modes':model.N,'tail_start':model.J,'order':model.order,'length':enc(model.L),'a':enc(model.a),'tail_lower_quadratic':enc(model.b),'D_at_start':enc(model.Dstart),'beta':enc(model.beta),
            'reference_positive_lambda':list(map(enc,model.reference)),'actual_positive_lambda':list(map(enc,model.actual)),
            'finite_log_errors':list(map(enc,model.log_errors)),'finite_reciprocal_errors':list(map(enc,model.reciprocal_errors)),
            'complete_tail_log_bound':enc(model.tail_log),'complete_tail_reciprocal_bound':enc(model.tail_reciprocal),'free_tail_I1':enc(model.tail_I1),'free_tail_C_coefficients':list(map(enc,model.tail_Ccoeff)),'free_tail_power_sums':{str(k):enc(v) for k,v in model.ps.items()},'q_exterior':qmax})
        omargin,oraw=model.origin(q0);emit(name+'_origin_raw',oraw);origin_ok=lo(omargin)>0;emit(name+'_origin_assessment',{'positive_on_entire_origin_interval':origin_ok})
        left=q0;stack=[]
        while left<qmax:
            right=min(2*left,F(qmax));stack.append((left,right,0));left=right
        stack.reverse();segments=[];unresolved=[];index=0
        while stack:
            left,right,depth=stack.pop();center=F(txt(mp.sqrt(mp.mpf(left.numerator)/left.denominator*mp.mpf(right.numerator)/right.denominator)))
            value,raw=model.value(center);L=model.derivative_bound(right);distance=max(hi(iv.ln(iq(center)/iq(left))),hi(iv.ln(iq(right)/iq(center))));change=iv.mpf(hi(L*distance));enclosure=value+iv.mpf([-hi(change),hi(change)])
            key=name+'_interval'+str(index);emit(key+'_raw',{'q_interval':[str(left),str(right)],'center_q':str(center),'center':raw,'log_derivative_upper':txt(hi(L)),'log_distance_upper':txt(distance),'full_interval_enclosure':enc(enclosure),'depth':depth})
            sign=1 if lo(enclosure)>0 else -1 if hi(enclosure)<0 else 0
            emit(key+'_assessment',{'kernel_sign':sign,'entire_interval_resolved':bool(sign)})
            if sign:segments.append({'interval':[str(left),str(right)],'sign':sign,'raw_key':key+'_raw'})
            elif depth>=20 or (right-left)/left<F(1,10000):unresolved.append({'interval':[str(left),str(right)],'raw_key':key+'_raw'})
            else:stack.extend([(center,right,depth+1),(left,center,depth+1)])
            index+=1
            if index%100==0:checkpoint()
        emit(name+'_segments',segments);emit(name+'_unresolved',unresolved)
        emit(name+'_coverage',{'origin_positive':origin_ok,'positive_segments':sum(r['sign']==1 for r in segments),'negative_segments':sum(r['sign']==-1 for r in segments),'unresolved_intervals':len(unresolved),
            'full_axis_positive':origin_ok and not unresolved and all(r['sign']==1 for r in segments) and bool(exterior[name+'_assessment']['full_continuum_K2_E_positive_above_threshold']),
            'complex_census_complete':False})
        checkpoint()
    emit('coverage',{'mass_preparations':2,'complex_census_complete':False});checkpoint();journal.close()

if __name__=='__main__':main()
