"""Uniform large-index Rouche families for every required sharp-window preparation."""
import json,math
from pathlib import Path
from fractions import Fraction as F
import sympy as s
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):out[k]=v;(d/'sharp_all_domains.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def inter(x):return [mp.nstr(lo(x),95),mp.nstr(hi(x),95)]
def upperabs(x):return max(abs(lo(x)),abs(hi(x)))
def lowerabs(x):return max(mp.mpf(0),lo(x),-hi(x))
def rat(x):x=s.Rational(x);return F(int(x.p),int(x.q))
u,f,xi=s.symbols('u f xi');FW={'scalar':(6*f+u-6)/(12*u*u),'Dirac':-(3*f*u+12*f-u-12)/(6*u*u),'Maxwell':(3*f*u*u+12*f*u+12*f-10*u-12)/(12*u*u)};FR={'scalar':(144*f*u*u*xi*xi-72*f*u*u*xi+9*f*u*u-144*f*u*xi+36*f*u+60*f+144*u*xi-26*u-60)/(288*u*u),'Dirac':-(3*f*u+30*f+2*u-30)/(36*u*u),'Maxwell':-(3*f*u*u+12*f*u-60*f-22*u+60)/(144*u*u)};A1={'scalar':s.Rational(1,6)-xi,'Dirac':s.Rational(1,3),'Maxwell':-s.Rational(2,3)};unknown=s.symbols('a0:4');coeff={}
for spin in FW:
 for channel,form in [('FW',FW[spin]),('FR',FR[spin])]:
  basis=unknown[0]*f+unknown[1]*f/u+unknown[2]*(f-1)/u**2+unknown[3]/u;solution=s.solve(s.Poly(s.expand(u*u*(form-basis)),f,u).coeffs(),unknown);a=[solution[v] for v in unknown];scale=1 if channel=='FW' else 6;eh=A1[spin]/2 if channel=='FW' else -A1[spin];b=[scale*a[2],-scale*a[1],scale*a[0]];d1=s.factor(eh-scale*a[3]-2*b[2]);d0=s.factor(4*b[2]-2*b[1]-b[0]);coeff[spin,channel]=(b,d1,d0);emit('coefficient_'+spin+'_'+channel,{'F':str(form),'basis_coefficients':[str(x) for x in a],'J3_zJ2_z2J1_coefficients':[str(x) for x in b],'D1_I1_coefficient':str(d1),'D0_I2_coefficient':str(d0),'reconstruction_difference':str(s.factor(form-basis.subs(solution)))})
eta=iq(F(1,10));theta=iv.pi/6;cs=iv.cos(theta);decay=iv.sin(theta)-eta*cs;B=iv.sqrt(1+eta*eta)/decay
emit('uniform_derivation',{'Jn':'J_n(r,z)=integral_(s=1 to 1+exp(i*pi/6)*infinity) s^-n exp(-r*s) f(-s*z) ds.','domain':'Im z=y>0, |Re z|<=y/10. The rotated s-contour has |arg(sz)|<3*pi/4.','f_split':'f(-Z)=sqrt(pi) exp(Z/4) Z^-1/2 -(2/Z) integral_0^infinity exp(-t)(1+4t/Z)^-1/2 dt.','J_exponential_leading':'-4 sqrt(pi) exp(-r) exp(z/4) z^-3/2','J_exponential_relative_error':'[4*r+4*(n+1/2)*sqrt(1+eta^2)/(sin(theta)-eta*cos(theta))]/y','J_algebraic':'-2 I_n(r)/z+4 I_(n+1)(r)/z^2 + remainder; I_j=integral_1^infinity s^(-j-1) exp(-r*s) ds.','J_algebraic_remainder':'24*2^(5/4)*exp(-r)/[cos(theta)*(n+2)*|z|^3]. Taylor remainder uses |1+4*t/Z|>=1/sqrt(2).','kernel_leading':'L(z)=D*z^d + E*exp(z/4)*z^e; e=P-3/2 and E=-4 sqrt(pi) sum b_P exp(-r).','leading_root_equation':'z=4(d-e) Log(z)+4 Log(-D/E)+8*pi*i*n.','Rouche_bound':'On |z-z0|=Rscaled/Im(z0), normalize by |D z0^d|. Both the lower leading modulus and upper remainder below are multiplied by Im(z0). All reported arithmetic bounds use outward intervals.','consequence_scope':'A proved family has one physical-sheet zero per disk for every sufficiently large integer n; Im sqrt(z_n+k^2) is unbounded for every fixed real k. This obstructs an ordinary retarded inverse of finite exponential order. It is not a catalog of the other finite zeros.'})
cache={}
def moments(mass,slug):
 key=(mass,slug)
 if key in cache:return cache[key]
 r=iq(F(mass)**2)
 if F(mass)==0:I1=iv.mpf(1);I2=iq(F(1,2))
 else:
  e1=-iv.euler-iv.ln(r)-sum((-r)**j/(j*math.factorial(j)) for j in range(1,81));error=hi(r**81/(81*math.factorial(81)));e1+=iv.mpf([-error,error]);I1=iv.exp(-r)-r*e1;I2=(iv.exp(-r)-r*I1)/2
 zero={'heat':iv.exp(-r),'rheat':r*iv.exp(-r),'I1':I1,'I2':I2};positive=None
 if slug:
  source=json.loads((d/('r3_brackets_eps'+slug+'.json')).read_text());lower=source['lower_eigen_brackets_N1024']['brackets'][1:81];upper=source['upper_eigen_brackets_N1024']['brackets'][1:81];heatlo=heathi=rheathi=i1lo=i1hi=i2lo=i2hi=iv.mpf(0)
  for low,up in zip(lower,upper):
   l=iq(F(low['lower']))+r;h=iq(F(up['upper']))+r;heatlo+=iv.exp(-h);heathi+=iv.exp(-l);rheathi+=h*iv.exp(-l);i1lo+=iv.exp(-h)/(h+2);i1hi+=iv.exp(-l)/l;i2lo+=iv.exp(-h)/(h+3);i2hi+=iv.exp(-l)/l
  length=iv.mpf(source['continuum_operands']['length_interval']);a=(iv.pi/length)**2;first=a*82**2-2+r;ratio=iv.exp(-a*165);heathi+=iv.exp(-first)/(1-ratio);rheathi+=first*iv.exp(-first)/(1-2*ratio);tail=iv.exp(-first)/(first*(1-ratio));i1hi+=tail;i2hi+=tail;positive={'heat':iv.mpf([heatlo.a,heathi.b]),'rheat':iv.mpf([0,rheathi.b]),'I1':iv.mpf([i1lo.a,i1hi.b]),'I2':iv.mpf([i2lo.a,i2hi.b])}
 cache[key]=(zero,positive);return zero,positive
cases=[]
for slug in [None,'0p1','0p01','0p001']:
 for name,species in populations():
  for channel in ['FW','FR']:
   level=[]
   for positive in ([False] if slug is None else [False,True]):
    b=[F(0)]*3;dc1=dc0=F(0)
    for spin,xitext,mass,n in species:
     vals,d1,d0=coeff[spin,channel];multi=n*(2 if positive and spin=='Dirac' else 1);b=[v+multi*rat(x.subs(xi,s.Rational(xitext))) for v,x in zip(b,vals)];dc1+=multi*rat(d1.subs(xi,s.Rational(xitext)));dc0+=multi*rat(d0.subs(xi,s.Rational(xitext)))
     if positive and spin=='Maxwell':
      vals,d1,d0=coeff['scalar',channel];b=[v+n*rat(x.subs(xi,0)) for v,x in zip(b,vals)];dc1+=n*rat(d1.subs(xi,0));dc0+=n*rat(d0.subs(xi,0))
    mass=species[0][2];mom=moments(mass,slug)[int(positive)];level.append((b,dc1,dc0,mom))
   key=('R1' if slug is None else 'R3sharp_eps'+slug)+'_'+name+'_'+channel;P=max(p for p in range(3) if any(b[p] for b,_,_,_ in level));S=[sum(iq(b[p])*m['heat'] for b,_,_,m in level) for p in range(3)];Sa=[sum(iq(abs(b[p]))*m['heat'] for b,_,_,m in level) for p in range(3)];Se=[sum(iq(abs(b[p]))*(4*m['rheat']+4*(iq(F(7,2))-p)*B*m['heat']) for b,_,_,m in level) for p in range(3)];D1=sum(iq(c1)*m['I1'] for _,c1,_,m in level);D0=sum(iq(c0)*m['I2'] for _,_,c0,m in level);degree=1 if any(c1 for _,c1,_,_ in level) else 0;D=D1 if degree else D0;exponent=F(2*P-3,2);E=-4*iv.sqrt(iv.pi)*S[P];alg1=sum(iq(abs(4*b[1]-2*b[0]))*m['heat']/3 for b,_,_,m in level)+24*2**iq(F(5,4))*Sa[2]/(3*cs);alg2=Sa[0]+24*2**iq(F(5,4))*Sa[1]/(4*cs);alg3=24*2**iq(F(5,4))*Sa[0]/(5*cs)
   emit(key+'_operands',{'levels':[{'b':list(map(str,b)),'D1_coefficient':str(c1),'D0_coefficient':str(c0),'moments':{k:inter(v) for k,v in m.items()}} for b,c1,c0,m in level],'D1':inter(D1),'D0':inter(D0),'d':degree,'e':str(exponent),'E':inter(E),'S_signed':list(map(inter,S)),'S_absolute':list(map(inter,Sa)),'S_exp_remainder':list(map(inter,Se)),'algebraic_remainder_coefficients':list(map(inter,[alg1,alg2,alg3]))})
   Dl=lowerabs(D);Sl=lowerabs(S[P])
   if not Dl or not Sl:emit(key+'_assessment',{'unresolved':'Leading coefficient enclosure contains zero.'});continue
   dl=iq(F(str(Dl)));sl=iq(F(str(Sl)));rough=hi(sum(Se)/sl+sum(Sa)/sl+(abs(D0) if degree else 0)/dl+(alg1+alg2+alg3)/dl);Rscaled=int(mp.ceil(16*(1+rough)));Y=max(10**8,100*Rscaled);rr=iq(F(Rscaled,Y));yy=iq(Y);zmin=yy-rr;power=iq(exponent);q=iq(F(degree)-exponent);ql=abs(q);dlo=iq(F(1,4))-ql/zmin;dhi=iq(F(1,4))+ql/zmin;leading=(1-rr/yy)**degree*(Rscaled*dlo-Rscaled**2*dhi*dhi*iv.exp(rr*dhi)/(2*yy));expupper=iv.exp(rr/4)*(1-rr/yy)**(-abs(power))*(Se[P]*yy/zmin+sum(Sa[p]*yy/zmin**(P-p)+Se[p]*yy/zmin**(P-p+1) for p in range(P)))/sl
   algupper=((abs(D0)+(alg1/zmin+alg2/zmin**2+alg3/zmin**3)) if degree else yy*(alg1/zmin+alg2/zmin**2+alg3/zmin**3))/dl;margin=leading-expupper-algupper
   ratio=abs(D/E);constant=4*upperabs(iv.ln(ratio))+4*hi(iv.pi);ell=4*float(abs(F(degree)-exponent))*iv.ln(yy)+iq(F(str(constant)))+2*iv.pi*ql;displacement=4*ql*ell/(yy-ell);lipschitz=4*ql/(yy-ell-1);sector=eta*(yy-ell-1)-(4*ql*iv.ln(yy)+iq(F(str(constant)))+1);nmin=int(mp.ceil(mp.mpf(Y)/(8*mp.pi)))+2
   emit(key+'_uniform_bounds',{'R_scaled':Rscaled,'Y_min':Y,'n_min_sufficient':nmin,'scaled_leading_lower':inter(leading),'scaled_exponential_remainder_upper':inter(expupper),'scaled_algebraic_remainder_upper':inter(algupper),'margin':inter(margin),'leading_fixed_point_displacement_upper':inter(displacement),'leading_fixed_point_Lipschitz_upper':inter(lipschitz),'sector_margin':inter(sector),'leading_family':'z_n solves z=4(d-e)Log(z)+4Log(-D/E)+8 pi i n; the full kernel has one zero within R_scaled/Im(z_n).','omega_consequence':'For every fixed real k, one sign of sqrt(k^2+z_n) has unbounded positive imaginary part.'});valid=lo(margin)>0 and hi(displacement)+hi(lipschitz)<1 and lo(sector)>0;emit(key+'_assessment',{'uniform_family_established':bool(valid),'ordinary_Bromwich_domain':'Absent for a response of finite exponential order if the displayed family bounds hold.','finite_pole_catalog':'Separate; this family does not claim to exhaust every finite zero.'});cases.append(valid)
emit('coverage',{'preparations_times_channels':len(cases),'uniform_families_established':sum(cases),'failed_uniform_bounds':len(cases)-sum(cases),'scope':'Both metric channels, all required R1 and R3-sharp populations. R3 statements use the recorded continuum spectral comparison enclosures; no finite KK truncation was set equal to the full tower.'})
