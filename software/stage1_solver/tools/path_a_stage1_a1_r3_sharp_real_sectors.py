"""Physical R3-sharp real-sector bounds with a complete high-mass KK split.

The positive tower is never truncated. Low-mass endpoint remainders use saved
complete heat moments; the remaining tower has explicit Gaussian/count bounds.
This adds exterior exclusions, not a finite census or adjacent-sheet atlas.
"""
import json,math
from pathlib import Path
from fractions import Fraction as F
import sympy as sy
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};journal=(D/'r3_sharp_real_sectors.raw.jsonl').open('x');old=json.loads((D/'sharp_all_domains.json').read_text());vertical=json.loads((D/'sharp_vertical_exhaustion.json').read_text())
def txt(x):return mp.nstr(x,90)
def enc(x):return [txt(lo(x)),txt(hi(x))]
def emit(k,v):
 out[k]=v;journal.write(json.dumps({'key':k,'value':v})+'\n');journal.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def checkpoint():(D/'r3_sharp_real_sectors.json').write_text(json.dumps(out,indent=2)+'\n')
def interval(p):
 a,b=map(F,p)
 if a==b==0:return iv.mpf(0)
 pad=F(1,10**83)*(1+max(abs(a),abs(b)));return iv.mpf([iq(a-pad).a,iq(b+pad).b])
def rat(x):return F(int(sy.numer(x)),int(sy.denom(x)))
v=sy.symbols('v');aa=sy.Integer(1);bb=sy.Integer(0);der=[]
for n in range(1,4):
 aa=sy.expand(v*aa/sy.Rational(2*n-1,2));bb=sy.expand((1+v*bb)/sy.Rational(2*n-1,2));series=sum(sy.rf(sy.Rational(1,2),j)/v**(j+1) for j in range(n+1));der.append({'n':n,'half_integer_recurrence_A':str(aa),'half_integer_recurrence_B':str(bb),'leading_residual':str(sy.simplify(bb-aa*series+1/v))})
emit('endpoint_algebra',der)
emit('proof',{'domain':'Physical upper/lower banks, |Re z|>=|Im z|/10. R=|z|, c=1/sqrt101, |Re z|>=c R. The complementary vertical sector is handled by the saved exhaustive family proof.',
 'low_high_split':'In the right sector split positive KK masses r=lambda_n+m0^2 at M=c R/8. The zero mode belongs to the low set for R>=512. For r<=M, v=z/4-r has |v|>=R/4-M and Re v>=c R/4-M=M. The finite E_half endpoint expansion therefore has a uniform remainder. Its mass-shift error is summed with the full saved r*exp(-r) heat moment, not a bound on a largest KK mass.',
 'Gaussian_majorant':'lambda_n >= a(n+1)^2-2, a=(pi/L)^2. Hhalf=sum_(n>=1)exp(-(lambda_n+m0^2)/2) <= exp(1-m0^2/2)*sqrt(pi/(2a)). Hence sum_(r>M)exp(-r)<=Hhalf*exp(-M/2), and the number with r<=Re(z)/4+1 is <=sqrt((R/4+3)/a).',
 'high_near_threshold':'E1(x)=-EulerGamma-Log(x)+int_0^1 (1-exp(-t*x))/t dt. Thus |E1(x)|<=EulerGamma+|Log(x)|+|x| exp(max(0,-Re x)). For x=r-z(1-beta^2)/4 and M<r<=Re(z)/4+1, |x|<=R/2+1 and |sqrt(1-4r/z)|<2. Factor x=(z/4)(beta-b)(beta+b). Each of the two beta integrals of |log|beta+-b|| is <=2+log3; its negative part is maximized at a real b in[0,1], and its positive part is bounded bylog3. The argument contribution is <=pi. All threshold logarithms are integrated, never bounded pointwise at their singularities.',
 'high_far_threshold':'For r>Re(z)/4+1, Re x>=1, so |E1(x)|<=exp(Re(z)/4-r). The sum is <=exp(Re(z)/4)*Hhalf*exp(-(cR/4+1)/2).',
 'physical_kernel':'Use K=z*EH*I1 + z^2 int_0^1 P(beta) E1(r-z(1-beta^2)/4) dbeta, with EH=A1/2 for FW, -A1 for FR and P scaled by1 or6. On the high set |P|<=sum|Pcoeff|. The low set is the exact J3,zJ2,z^2J1 representation with the previously derived b coefficients. No term is discarded.',
 'left_sector':'The same deformed endpoint remainder as R1 applies uniformly for every r>=0, and is summed using complete heat moments. No maximum tower mass is assumed.',
 'uniformity':'Beyond the tested radius all algebraic relative powers decrease. Exponential factors have M=cR/8 and are bounded only after M>16; the largest polynomial growth power is6, so their displayed envelopes decrease. The lower-degree D terms also decrease. The fixed ratio R/(R-4M) is constant.',
 'limits':'These are physical-sheet real-sector exclusions only. No adjacent-sheet continuation, finite R3 pole count, or complete Stage A1 seal is supplied.'})
c=1/iv.sqrt(101);leftC=32*iq(F(3,8))*2**iq(F(5,2))*2;results=[]
for eps in ['0p1','0p01','0p001']:
 brackets=json.loads((D/('r3_brackets_interval_eps'+eps+'.json')).read_text());L=interval(brackets['continuum_operands']['length_interval']);spectral_a=(iv.pi/L)**2
 for name,species in populations():
  ap=F(0);ww=[F(0)]*3;rr=[F(0)]*3;mass=F(species[0][2])**2
  for spin,xi,m,n in species:
   am,w,r=beta_weights(spin,xi);mult=n*(2 if spin=='Dirac' else 1);ap+=mult*am;ww=[x+mult*y for x,y in zip(ww,w)];rr=[x+mult*y for x,y in zip(rr,r)]
   if spin=='Maxwell':
    am,w,r=beta_weights('scalar','0');ap+=n*am;ww=[x+n*y for x,y in zip(ww,w)];rr=[x+n*y for x,y in zip(rr,r)]
  Hhalf=iv.exp(1-iq(mass)/2)*iv.sqrt(iv.pi/(2*spectral_a))
  for ch in ['FW','FR']:
   base='R3sharp_eps'+eps+'_'+name+'_'+ch;op=old[base+'_operands'];degree=op['d'];exponent=F(op['e']);P=int(exponent+F(3,2));levels=[]
   for lev in op['levels']:levels.append((list(map(F,lev['b'])),F(lev['D1_coefficient']),{k:interval(v) for k,v in lev['moments'].items()}))
   Sa=[sum(iq(abs(b[p]))*mo['heat'] for b,dc,mo in levels) for p in range(3)];Sr=[sum(iq(abs(b[p]))*mo['rheat'] for b,dc,mo in levels) for p in range(3)];E=interval(op['E']);El=iv.mpf(lo(abs(E)));Sl=El/(4*iv.sqrt(iv.pi));coeff=[interval(op['D0']),interval(op['D1'])];Dl=iv.mpf(lo(abs(coeff[degree])));pp=ww if ch=='FW' else [6*x for x in rr];pa=iq(sum(map(abs,pp)));eh=abs(ap/2 if ch=='FW' else ap);bpositive=levels[1][0]
   emit(base+'_operands',{'levels':[{'b':list(map(str,b)),'D1_coefficient':str(dc),'moments':{k:enc(v) for k,v in mo.items()}} for b,dc,mo in levels],'d':degree,'e':str(exponent),'D0':enc(coeff[0]),'D1':enc(coeff[1]),'E':enc(E),'S_absolute':list(map(enc,Sa)),'rheat_absolute':list(map(enc,Sr)),'spectral_a':enc(spectral_a),'Hhalf':enc(Hhalf),'mass_squared':str(mass),'positive_beta_polynomial':list(map(str,pp)),'positive_EH_absolute':str(eh),'c':enc(c)})
   accepted=None
   for power in range(11,55):
    R=2**power;x=iq(R);M=c*x/8;t=c*x/4;t2=x/8;vmin=x/4-M;vmax=x/4+M;half={}
    for n in [1,2,3]:
     factor=iq(1/rat(sy.rf(sy.Rational(1,2),n)));CN=iq(rat(sy.rf(sy.Rational(1,2),n+1)))*2**iq(F(2*n+3,2));tail=iv.mpf(0)
     for j in range(n+1):
      aj=F(math.comb(2*j,j),4**j)
      for k in range(j+1):tail+=iq(aj*F(math.factorial(j),math.factorial(k)*2**k))*vmax**(n-j+k)
     half[n]=factor*(CN/vmin+(2*iv.sqrt(iq(F(3,2)))*vmax**(n+1)+iv.sqrt(iv.pi)*vmax**iq(F(2*n+1,2)))*iv.exp(-M)+iv.exp(-vmin/2)*tail)
    lowerr=sum((4*Sr[p]/(x-4*M)+x/(x-4*M)*Sa[p]*half[3-p])*x**(p-P) for p in range(P+1))/Sl
    lowlower=sum(Sa[p]*x**(p-P) for p in range(P))/Sl;missing=iq(abs(bpositive[P]))*Hhalf*iv.exp(-M/2)/Sl
    nonexp=sum(mo['heat']*sum(2*iq(abs(bp))*x**(p-1)/(3-p) for p,bp in enumerate(b))+iq(abs(dc+2*b[2]))*mo['I1']*x+iq(abs(b[0]))*mo['I2'] for b,dc,mo in levels)
    count=iv.sqrt((x/4+3)/spectral_a);logbound=iv.euler+iv.log(x/4)+4+2*iv.log(3)+iv.pi
    highcurv=x**(2-iq(exponent))*pa*(count*logbound*iv.exp(-t)+count*(x/2+1)*iv.exp(-M)+Hhalf*iv.exp(-M-iq(F(1,2))))/El
    higheh=x**(1-iq(exponent))*iq(eh)*Hhalf*iv.exp(-M/2-t)/El
    right=lowerr+lowlower+missing+nonexp*iv.exp(-t)/(El*x**iq(exponent))+highcurv+higheh
    exprem=iv.sqrt(iq(F(3,2)))*iv.exp(-t)/t+iv.exp(-t2)*(iq(F(5,2))/x+4/x**2)/t2
    leftalg=sum(mo['heat']*((iq(abs(4*b[1]-2*b[0]))/3+leftC*iq(abs(b[2]))/3)/x+(iq(abs(b[0]))+leftC*iq(abs(b[1]))/4)/x**2+leftC*iq(abs(b[0]))/(5*x**3)) for b,dc,mo in levels)
    leftexp=exprem*sum(Sa[p]*x**p for p in range(3));left=(sum(abs(coeff[j])*x**j for j in range(degree))+leftalg+leftexp)/(Dl*x**degree)
    row={'radius':R,'mass_split':enc(M),'right_low_endpoint_error':enc(lowerr),'right_lower_exponential_powers':enc(lowlower),'right_missing_high_leading_term':enc(missing),'right_low_nonexponential_bound':enc(nonexp),'right_high_curvature_relative':enc(highcurv),'right_high_EH_relative':enc(higheh),'right_relative_remainder':enc(right),'left_relative_remainder':enc(left),'left_algebraic_remainder':enc(leftalg),'left_exponential_remainder':enc(leftexp),'half_integer_relative_bounds':{str(n):enc(v) for n,v in half.items()},'monotonicity_margin':enc(M-16)}
    emit(base+'_R'+str(R)+'_raw',row);good=lo(M-16)>0 and hi(left)<1 and hi(right)<1;emit(base+'_R'+str(R)+'_assessment',{'both_physical_real_sectors_zero_free':good})
    if good:accepted=row;break
   if accepted:
    Y=vertical[base+'_physical_sector_coverage']['Y_min'];outside=max(R,int(mp.ceil(hi(iq(Y)*iv.sqrt(iq(F(101,100)))))));emit(base+'_physical_exterior',{'radius':outside,'vertical_Y':Y,'real_sector_radius':R,'statement':'Outside this radius every physical-sheet root belongs to the already enclosed high-index family. A finite disk count and catalog remain necessary.','finite_disk_complete':False});results.append(base)
   else:emit(base+'_unresolved',{'reason':'Displayed strict bound not obtained.'})
   checkpoint()
emit('coverage',{'physical_channel_preparations':96,'real_sector_exclusions':len(results),'adjacent_sheet_atlas_complete':False,'finite_R3_catalog_complete':False,'Stage_A1_complete':False});checkpoint();journal.close()
