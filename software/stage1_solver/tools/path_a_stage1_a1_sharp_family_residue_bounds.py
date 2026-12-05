"""Uniform simple-pole residues and frequency boxes for proved sharp families.

An infinite catalog is parameterized by integer n and the unique leading
fixed point. No numerical zero search is repeated. Continuum R3 coefficients
retain their saved intervals instead of being replaced by midpoint spectra.
"""
import json
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
import sympy as sy
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
mp.mp.dps=110;mp.iv.dps=100;iv=mp.iv;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');vertical=json.loads((D/'sharp_vertical_exhaustion.json').read_text());physical=json.loads((D/'sharp_family_threshold_refinement.json').read_text());adjacent=json.loads((D/'sharp_adjacent_families.json').read_text());out={}
def txt(x):return mp.nstr(x,90)
def enc(x):return [txt(lo(x)),txt(hi(x))]
def cbox(z):return {'real':enc(z.real),'imag':enc(z.imag)}
def emit(k,v):out[k]=v;(D/'sharp_family_residue_bounds.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def interval(p):
 a,b=map(F,p)
 if a==b==0:return iv.mpf(0)
 pad=F(1,10**84)*(1+max(abs(a),abs(b)));return iv.mpf([iq(a-pad).a,iq(b+pad).b])
z,d,e,dd,ee=sy.symbols('z d e D E');L=dd*z**d+ee*sy.exp(z/4)*z**e
prime=sy.diff(L,z);second=sy.diff(L,z,2)
emit('symbolic_derivatives',{'leading_prime':str(prime),'leading_second':str(second),'prime_at_leading_zero_residual':str(sy.simplify(prime.subs(ee,-dd*z**(d-e)*sy.exp(-z/4))/(dd*z**d)-((d-e)/z-sy.Rational(1,4))))})
emit('proof',{'root_catalog':'For every listed n>=n_min, z0(n) is the unique high-imaginary fixed point z0=4(d-e)Log z0+4Log(-D/E)+8*pi*i*n, with physical coefficients D,E inside their supplied enclosures. The actual pole zeta is the unique zero in |zeta-z0|<=R_scaled/Im z0.',
 'analytic_disk':'Use the radius-one disk about z0; it lies in the proved vertical sector for sufficiently large n by the additional sector margin below. All earlier bounds apply at y>=Y_min-1.',
 'derivative_error':'Let r=R_scaled/Y. On the unit disk, |R|/|D z0^d| <= Abar*(1+1/Y)^d/(Y-1)+Bbar*exp(1/4)*(1-1/Y)^(-|e|)/(Y-1). Cauchy bounds Rprime at |zeta-z0|<=r by this quantity/(1-r)^2. Add r times the displayed bound for Lsecond/|D z0^d|.',
 'residue':'Kprime(zeta)/(D z0^d) lies in the disk centered at q/z0-1/4 with recorded radius epsilon, q=d-e. Therefore Res[1/K;zeta] lies in the image of this disk under v -> 1/(D z0^d*v). It is finite and nonzero when epsilon < 1/4-|q|/Y.',
 'omega':'For any of the six requested real k, omega_plus=sqrt(k²+zeta) on the principal root and omega_minus=-omega_plus. The root disk is entirely in Im z>0, so Im omega_plus>0 and Im omega_minus<0. In particular Im omega_plus >= sqrt(max(0,(y_min-|x+k²|_max)/2)). The n-dependent boxes below make this lower bound unbounded.',
 'frequency_box':'Let y_n=8*pi*n, qabs=|d-e|, Clog>=|log|D/E||. Then |Re zeta|<=4*qabs*log(y_n)+4*Clog+1+r and |Im zeta-y_n|<=2*pi*qabs+4*pi+1+r, from the already certified leading fixed-point radius-one construction. Insert these in the omega bound for k in {.01,.1,.5,1,2,5}.',
 'units':'zeta/Lambda² and residue*h*Lambda², omega/(c Lambda), h=hbar*c/(32*pi²); Lambda=kappa for R3-sharp. Formulae use the dimensionless kernel K/h.',
 'scope':'Existing high-index families only; finite missing coordinates and other sheet families remain separate.'})
results=[]
for key,row in vertical.items():
 if not key.endswith('_sector_coverage'):continue
 name=key[:-len('_sector_coverage')];vo=vertical[name+'_operands'];degree=vo['d'];exponent=F(vo['e']);q=abs(iq(F(degree)-exponent));R=vo['R_scaled'];vy=row['Y_min'];major=vertical[name+'_Y'+str(vy)+'_majorant_raw'];A=iv.mpf(hi(interval(major['Abar'])));B=iv.mpf(hi(interval(major['Bbar'])));base=name.rsplit('_physical',1)[0] if name.endswith('_physical') else name.rsplit('_adjacent_plus1',1)[0]
 if name.endswith('_physical'):
  op=physical[base+'_operands'];DD=iv.mpc(interval(op['D1'] if degree else op['D0']));E=interval(op['E'])
 else:
  op=adjacent[base+'_operands'];c=op['D_coefficients'][degree];DD=iv.mpc(interval(c['real']),interval(c['imag']));E=interval(op['physical_operands']['E'])
 logDE=iv.mpc(iv.log(abs(DD/E)),iv.pi if hi(-DD.real/E)<0 else 0) if name.endswith('_physical') else iv.log(-DD/E)
 Clog=iv.mpf(hi(abs(iv.log(abs(DD/E)))));emit(name+'_operands',{'d':degree,'e':str(exponent),'R_scaled':R,'vertical_start_Y':vy,'Abar':enc(A),'Bbar':enc(B),'Clog':enc(Clog),'D_real':enc(DD.real),'D_imag':enc(DD.imag),'E':enc(E)})
 accepted=None
 for power in range(8,60):
  Y=2**power
  if Y<=vy+2 or Y<=4*R or Y<=40*hi(q)+2:continue
  y=iq(Y);r=iq(R)/y;expfac=iv.exp(iq(F(1,4)))*(1-1/y)**(-abs(iq(exponent)))
  L2=iq(degree*(degree-1))/y**2*(1-1/y)**(-abs(degree-2))+expfac*((iq(F(1,4))+abs(iq(exponent))/(y-1))**2+abs(iq(exponent))/(y-1)**2)
  rem=(A*(1+1/y)**degree+B*expfac)/(y-1);error=L2*r+rem/(1-r)**2;center_lower=iq(F(1,4))-q/y
  # Leading-root Re bound at a given y follows directly from its fixed-point
  # equation and |Re z0|<=y/10; it keeps the complete unit disk in the sector.
  sector=iq(F(1,10))*(y-1)-(4*q*iv.log(iv.sqrt(iq(F(101,100)))*y)+4*Clog+1)
  raw={'Y_min':Y,'root_radius_upper':enc(r),'leading_second_normalized_upper':enc(L2),'analytic_remainder_normalized_upper':enc(rem),'derivative_disk_radius':enc(error),'derivative_center_modulus_lower':enc(center_lower),'simple_pole_margin':enc(center_lower-error),'unit_disk_sector_margin':enc(sector)};emit(name+'_Y'+str(Y)+'_raw',raw)
  good=lo(center_lower-error)>0 and lo(sector)>0;emit(name+'_Y'+str(Y)+'_assessment',{'uniform_nonzero_simple_pole_residue':bool(good)})
  if good:accepted=raw;break
 if accepted:
  imagconst=2*iv.pi*q+4*iv.pi+1;nmin=max(vo['family_n_min'],int(mp.ceil(hi((iq(Y)+imagconst)/(8*iv.pi))))+1);accepted['n_min']=nmin;accepted['q_signed']=str(F(degree)-exponent);accepted['imaginary_offset_constant_upper']=enc(imagconst);accepted['Clog']=enc(Clog);emit(name+'_residue_family',accepted);examples=[]
  for n in [nmin,2*nmin,4*nmin]:
   yn=8*iv.pi*n;xmax=4*q*iv.log(yn)+4*Clog+1+iq(R)/iq(Y);ymin=yn-imagconst-iq(R)/iq(Y);omegas=[];signedq=iq(F(degree)-exponent);zapprox=iv.j*yn+4*signedq*iv.log(iv.j*yn)+4*logDE;unit=iv.mpc(iv.mpf([-1,1]),iv.mpf([-1,1]));zbox=zapprox+unit
   emit(name+'_n'+str(n)+'_initial_fixed_point_box',{'z0':cbox(zbox),'source':'Previously proved radius-one contraction about i*y_n+4*q*Log(i*y_n)+4*Log(-D/E); input coefficient intervals retained.'})
   for iteration in range(12):
    mapped=iv.j*yn+4*signedq*iv.log(zbox)+4*logDE;emit(name+'_n'+str(n)+'_iteration'+str(iteration)+'_raw',{'old':cbox(zbox),'image':cbox(mapped)});rl=max(lo(zbox.real),lo(mapped.real));rh=min(hi(zbox.real),hi(mapped.real));il=max(lo(zbox.imag),lo(mapped.imag));ih=min(hi(zbox.imag),hi(mapped.imag))
    if rl>rh or il>ih:raise ArithmeticError('Empty fixed-point enclosure intersection; raw maps retained.')
    zbox=iv.mpc(iv.mpf([rl,rh]),iv.mpf([il,ih]))
   rootpad=iq(R)/iv.mpf(lo(zbox.imag));rr=hi(rootpad);rootbox=zbox+iv.mpc(iv.mpf([-rr,rr]),iv.mpf([-rr,rr]));er=hi(interval(accepted['derivative_disk_radius']));primebox=DD*zbox**degree*(signedq/zbox-iq(F(1,4))+iv.mpc(iv.mpf([-er,er]),iv.mpf([-er,er])));residue=1/primebox
   for k in ['.01','.1','.5','1','2','5']:
    inner=(ymin-xmax-iq(F(k)**2))/2;lower=iv.sqrt(iv.mpf(max(mp.mpf(0),lo(inner))));w=(rootbox+iq(F(k)**2))**iq(F(1,2));omegas.append({'k_over_Lambda':k,'positive_Im_omega_lower':txt(lo(lower)),'plus':cbox(w),'minus':cbox(-w),'plus_Im_sign':1,'negative_branch_Im_sign':-1})
   example={'n':n,'leading_root_rectangle':cbox(zbox),'actual_pole_rectangle':cbox(rootbox),'kernel_derivative_rectangle':cbox(primebox),'residue_rectangle':cbox(residue),'Re_z_absolute_upper':txt(hi(xmax)),'Im_z_lower':txt(lo(ymin)),'omega':omegas};emit(name+'_n'+str(n)+'_pole_raw',example);examples.append(example)
  emit(name+'_frequency_examples',examples);results.append(name)
 else:emit(name+'_unresolved',{'no_residue_bound_promoted':True})
emit('coverage',{'families_with_residue_bounds':len(results),'source_sector_families':sum(k.endswith('_sector_coverage') for k in vertical),'finite_root_searches_replayed':0,'global_catalog_complete':False})
