"""Independent special-function checks of the proposed endpoint majorants.

These are new off-axis diagnostic points, not a pole or spectrum replay.
Every actual remainder and its majorant is emitted before its comparison.
"""
import json,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=110;D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={};checks=[]
def txt(x):return mp.nstr(x,90)
def enc(z):return {'real':txt(mp.re(z)),'imag':txt(mp.im(z))}
def emit(k,v):out[k]=v;(D/'sharp_endpoint_pilot.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
emit('scope',{'comparison':'Direct high-precision ExpIntegralE and erfi values versus the finite-contour endpoint remainder. Only numerical cross-checks of the analytic majorants; no contour or global census claim.','precision':110,'radii':[512,1024,2048],'mass_squared':['0','0.01','0.25']})
c=1/mp.sqrt(101)
for R in [512,1024,2048]:
 for angle in [mp.acos(c),mp.pi/6]:
  z=R*mp.exp(1j*angle)
  for mass in [mp.mpf(0),mp.mpf('.01'),mp.mpf('.25')]:
   v=z/4-mass;V=abs(v);a=mp.re(v);J=mp.sqrt(mp.pi)*mp.exp(-v)*mp.erfi(mp.sqrt(v))/mp.sqrt(v)
   for n in [1,2,3]:
    N=n+1;poly=sum(mp.rf(mp.mpf('.5'),j)/v**(j+1) for j in range(N));CN=mp.rf(mp.mpf('.5'),N)*2**(N+mp.mpf('.5'))
    tail=sum(mp.mpf(math.comb(2*j,j))/4**j*sum(mp.mpf(math.factorial(j))/(math.factorial(k)*2**k*V**(j-k+1)) for k in range(j+1)) for j in range(N))
    bound=CN/V**(N+1)+2*mp.sqrt(mp.mpf('1.5'))*mp.exp(-min(V/2,a))+mp.exp(-V/2)*tail;actual=abs(J-poly)
    halfactual=abs(mp.expint(n+mp.mpf('.5'),-v)+mp.exp(v)/v)/abs(mp.exp(v)/v)
    halfbound=V**(n+1)/mp.rf(mp.mpf('.5'),n)*(bound+mp.sqrt(mp.pi)*mp.exp(-a)/mp.sqrt(V))
    key='case'+str(len(checks));emit(key+'_raw',{'z':enc(z),'mass_squared':txt(mass),'n':n,'J':enc(J),'J_remainder_actual':txt(actual),'J_remainder_bound':txt(bound),'E_half_integer_actual_relative_remainder':txt(halfactual),'E_half_integer_relative_bound':txt(halfbound)})
    valid=actual<=bound and halfactual<=halfbound;emit(key+'_assessment',{'displayed_majorants_enclose_direct_values':bool(valid)});checks.append(valid)
emit('coverage',{'new_points':len(checks),'majorant_violations':sum(not v for v in checks),'finite_or_global_pole_census':False})
if not all(checks):raise ArithmeticError('A proposed endpoint majorant failed a direct special-function check; raw operands retained.')
