"""Uniform R1 zero exclusions in the two sectors nearest the real axis.

The endpoint expansion is obtained by a finite contour deformation, with an
explicit remainder. No large-momentum truncation is substituted for a kernel.
Completed physical and monodromy operands are reused without root replay.
"""
import json,math
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
import sympy as sy
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
physical=json.loads((D/'sharp_all_domains.json').read_text());adjacent=json.loads((D/'sharp_adjacent_families.json').read_text());vertical=json.loads((D/'sharp_vertical_exhaustion.json').read_text());out={}
def txt(x):return mp.nstr(x,90)
def enc(x):return [txt(lo(x)),txt(hi(x))]
def emit(k,v):out[k]=v;(D/'sharp_real_sector_bounds.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def interval(pair):
 a,b=map(F,pair)
 if a==b==0:return iv.mpf(0)
 pad=F(1,10**86)*(1+max(abs(a),abs(b)));return iv.mpf([iq(a-pad).a,iq(b+pad).b])
def rational(value):return F(int(sy.numer(value)),int(sy.denom(value)))

v=sy.symbols('v');aa=sy.Integer(1);bb=sy.Integer(0);symbolic=[]
for n in range(1,4):
 aa=sy.expand(v*aa/sy.Rational(2*n-1,2));bb=sy.expand((1+v*bb)/sy.Rational(2*n-1,2))
 poly=sum(sy.rf(sy.Rational(1,2),j)/v**(j+1) for j in range(n+1))
 symbolic.append({'n':n,'E_half_coefficient':str(aa),'exponential_coefficient':str(bb),'leading_cancellation_residual':str(sy.simplify(bb-aa*poly+1/v)),'remainder_factor':str(sy.simplify(sy.rf(sy.Rational(1,2),n+1)/sy.rf(sy.Rational(1,2),n)))})
emit('endpoint_algebra_sympy',symbolic)
emit('lemma',{
 'Laplace_integral':'J(v)=int_0^1 exp(-v u)(1-u)^(-1/2) du, Re(v)>0; a_j=binomial(2j,j)/4^j.',
 'deformation':'Deform the u path to 0 -> exp(-i arg v)/2 -> 1. The integrand is analytic off [1,infinity), and the integrable endpoint contributes no closing arc. On the first segment v*u is positive real; on the second its real part is at least min(|v|/2,Re v).',
 'remainder':'After N terms, |J(v)-sum_(j=0..N-1) a_j*j!/v^(j+1)| <= C_N/|v|^(N+1) + 2*sqrt(3/2)*exp(-min(|v|/2,Re v)) + exp(-|v|/2)*sum_(j=0..N-1) a_j*sum_(k=0..j) j!/k!*(1/2)^k/|v|^(j-k+1), C_N=a_N*2^(N+1/2)*N!.',
 'remainder_reason':'On the radial half-segment the Taylor integral remainder is bounded by a_N*|u|^N*(1-|u|)^(-N-1/2). The final segment has integral of |1-u|^(-1/2) equal to 2*sqrt(|1-exp(-i arg v)/2|)<=2*sqrt(3/2). The removed polynomial tail is integrated exactly.',
 'left_sector':'c=1/sqrt(101), Re(-z)>=c|z|. f(-s*z)=J(-s*z/4)/2. The N=2 remainder gives explicit J_n integral bounds after the s integral. The algebraic leading polynomial is exactly the saved D1*z+D0, plus the saved adjacent monodromy polynomial when applicable.',
 'right_sector':'Re(z)>=c|z|. With v=z/4-r, J_n(r,z)=sqrt(pi)*z^(-1/2)*E_(n+1/2)(-v) + J_n,alg. The identity follows initially where the Schwinger integral converges and extends on each lateral physical bank. |J_n,alg|<=2*exp(-r)/(n*|z|), since Re(sz)>0 in its positive-resolvent representation.',
 'right_half_integer_identity':'E_(1/2)(-v)=sqrt(pi)/sqrt(-v)-exp(v)*J(v); E_(nu+1)(-v)=(exp(v)+v*E_nu(-v))/nu. The displayed symbolic cancellations produce -exp(v)/v plus the bounded remainder for n=1,2,3.',
 'right_remainder_domain':'The numerical bound requires |z|>=512 and r<=1/4. Then Re(v)>=c|z|/4-r>0, min(|v|/2,Re(v))>=c|z|/4-r. All displayed polynomial-times-exponential majorants decrease beyond the recorded radius.',
 'sheets':'Physical upper/lower lateral banks; R1 +1 and -1 adjacent orientations have identical absolute bounds. A massless zero-monodromy channel aliases the physical function.',
 'limitations':'R1 only. Neither a finite pole count up to the resulting radius nor a global R3 census is supplied here.'})

c=1/iv.sqrt(101);C2=iq(F(3,8))*2**iq(F(5,2))*2;leftC=32*C2
prepared=[]
for key,op in physical.items():
 if not key.startswith('R1_') or not key.endswith('_operands'):continue
 base=key[:-len('_operands')];level=op['levels'][0]
 # The exact base mass is supplied by the independently expanded monodromy.
 mass=F(adjacent[base+'_monodromy']['mass_squared']);b=list(map(F,level['b']));mom={k:interval(pair) for k,pair in level['moments'].items()};co=[iv.mpc(interval(op['D0'])),iv.mpc(interval(op['D1']))]
 prepared.append((base+'_physical',base,op,b,mom,mass,co,op['d'],None))
 if base+'_alias' in adjacent:continue
 ao=adjacent[base+'_operands'];co=[iv.mpc(interval(z['real']),interval(z['imag'])) for z in ao['D_coefficients']]
 prepared.append((base+'_adjacent_plus1',base,op,b,mom,mass,co,ao['d'],adjacent[base+'_monodromy']))

done=[]
for name,base,op,b,mom,mass,coeff,degree,mon in prepared:
 exponent=F(op['e']);P=int(exponent+F(3,2));r=iq(mass);heat=mom['heat'];Dl=iv.mpf(lo(abs(coeff[degree])));El=iv.mpf(lo(abs(interval(op['E']))));dlin=F(op['levels'][0]['D1_coefficient'])+2*b[2]
 data={'b':list(map(str,b)),'mass_squared':str(mass),'moments':{k:enc(x) for k,x in mom.items()},'D_moduli':list(map(lambda x:enc(abs(x)),coeff)),'d':degree,'e':str(exponent),'E_modulus':enc(abs(interval(op['E']))),'dlin':str(dlin),'monodromy':mon,'c':enc(c),'left_remainder_constant':enc(leftC)};emit(name+'_operands',data)
 accepted=None
 for power in range(9,45):
  R=2**power;x=iq(R);t=c*x/4;t2=x/8
  if mass>F(1,4) or lo(t-r)<=0:emit(name+'_domain_unresolved',{'R':R,'mass_squared':str(mass)});break
  # Left cone. Integrate the complete N=2 endpoint remainder with s>=1.
  exprem=iv.sqrt(iq(F(3,2)))*iv.exp(-t)/t+iv.exp(-t2)*(iq(F(5,2))/x+4/x**2)/t2
  leftalg=heat*((iq(abs(4*b[1]-2*b[0]))/3+leftC*iq(abs(b[2]))/3)/x+(iq(abs(b[0]))+leftC*iq(abs(b[1]))/4)/x**2+leftC*iq(abs(b[0]))/(5*x**3))
  leftexp=heat*exprem*sum(iq(abs(bp))*x**p for p,bp in enumerate(b))
  jumprem=iv.mpf(0)
  if mon:
   cs=list(map(F,mon['inverse_z_coefficients']));scale=1 if base.endswith('_FW') else 6
   jumprem=2*iv.pi*scale*(iq(abs(cs[3]))/x+iq(abs(cs[4]))/x**2+iq(F(mon['degree5_absolute_sum']))/(x**3*(1-4*r/x)))
  left=(sum(abs(coeff[j])*x**j for j in range(degree))+leftalg+leftexp+jumprem)/(Dl*x**degree)
  # Right cone: all E_(n+1/2) remainders, then lower exponential powers.
  vmin=x/4-r;vmax=x/4+r;amin=t-r;halferrors={}
  for n in [1,2,3]:
   factor=iq(F(1)/rational(sy.rf(sy.Rational(1,2),n)));CN=iq(rational(sy.rf(sy.Rational(1,2),n+1)))*2**iq(F(2*n+3,2))
   tail=iv.mpf(0)
   for j in range(n+1):
    aj=F(math.comb(2*j,j),4**j)
    for k in range(j+1):tail+=iq(aj*F(math.factorial(j),math.factorial(k)*2**k))*vmax**(n-j+k)
   halferrors[n]=factor*(CN/vmin+(2*iv.sqrt(iq(F(3,2)))*vmax**(n+1)+iv.sqrt(iv.pi)*vmax**iq(F(2*n+1,2)))*iv.exp(-amin)+iv.exp(-vmin/2)*tail)
  shift=4*r/(x-4*r);ratio=x/(x-4*r)
  expr=shift+ratio*(halferrors[3-P]+sum(iq(abs(F(b[p],b[P])))*x**(p-P)*(1+halferrors[3-p]) for p in range(P)))
  nonexp=heat*sum(2*iq(abs(bp))*x**(p-1)/(3-p) for p,bp in enumerate(b))+iq(abs(dlin))*mom['I1']*x+iq(abs(b[0]))*mom['I2']
  if mon:
   poly=list(map(F,mon['beta_polynomial']));scale=1 if base.endswith('_FW') else 6
   nonexp+=2*iv.pi*scale*x**2*sum(iq(abs(p))*(1+4*r/x)**iq(F(2*l+1,2))/(2*l+1) for l,p in enumerate(poly))
  right=expr+nonexp*iv.exp(-t)/(El*x**iq(exponent))
  raw={'radius':R,'left_relative_remainder':enc(left),'left_algebraic_remainder':enc(leftalg),'left_exponential_remainder':enc(leftexp),'left_monodromy_remainder':enc(jumprem),'right_relative_remainder':enc(right),'right_half_integer_relative_errors':{str(n):enc(v) for n,v in halferrors.items()},'right_exponential_relative_error':enc(expr),'right_nonexponential_bound':enc(nonexp),'uniformity_margin':enc(t-r-8),'mass_shift_denominator':enc(x-4*r)}
  emit(name+'_R'+str(R)+'_raw',raw);ok=hi(left)<1 and hi(right)<1 and lo(t-r-8)>0;emit(name+'_R'+str(R)+'_assessment',{'both_real_axis_sectors_zero_free':bool(ok)})
  if ok:accepted=raw;break
 if accepted:
  emit(name+'_sector_exclusions',accepted);vkey=name+'_sector_coverage'
  if vkey in vertical:
   Y=vertical[vkey]['Y_min'];outside=max(R,int(mp.ceil(hi(iq(Y)*iv.sqrt(iq(F(101,100)))))))
   emit(name+'_exterior_partition',{'radius':outside,'vertical_Y':Y,'real_sector_radius':R,'statement':'Every nonzero root with |z| above this radius lies in the already certified high-index family disks. The finite disk still requires a complete count and catalog.','finite_disk_complete':False})
  done.append(name)
 else:emit(name+'_unresolved',{'reason':'No strict two-sector exclusion established by the displayed bounds.'})
emit('coverage',{'R1_distinct_channel_sheets':len(prepared),'real_sector_exclusions':len(done),'global_R1_finite_disk_complete':False,'R3_exterior_complete':False})
