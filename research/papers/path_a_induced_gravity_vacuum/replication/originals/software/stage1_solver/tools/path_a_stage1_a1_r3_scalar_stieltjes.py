"""Physical-sheet scalar spin-2 census from the exact smooth resolvent."""
import json
from fractions import Fraction as F
from pathlib import Path
import sympy as s
from path_a_stage1_a1_metric_kernel import populations

D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def emit(k,v):
    out[k]=v;(D/'r3_scalar_stieltjes.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
q,xi,e1,J2=s.symbols('q xi e1 J2',real=True)
stable=q*((s.Rational(1,6)-xi)/2-2*s.Rational(1,24))*e1+q*6*s.Rational(1,24)*J2
beta,R,x,y=s.symbols('beta R x y',real=True);t=(1-beta**2)/4
micro=beta**2/(4*(R+t*(x+s.I*y)))
imag=-y*beta**2*t/(4*((R+t*x)**2+(t*y)**2))
emit('identity_raw',{'scalar_stable_kernel':str(stable),'Stieltjes_reduction_residual':str(s.simplify(stable-q*(-xi*e1/2+J2/4))),
    'micro_imaginary_residual':str(s.simplify(s.im(micro)-imag)),
    'micro_derivative_residual':str(s.simplify(s.diff(beta**2/(4*(R+t*q)),q)+beta**2*t/(4*(R+t*q)**2))),
    'H_origin':str(s.simplify(-xi*e1/2+e1/12)),
    'imaginary_integrand':str(imag),'H_derivative_integrand':str(-beta**2*t/(4*(R+t*q)**2))})
emit('proof',{'regulator':'R3-smooth only, w(s*kappa^2)=(1-exp(-s*kappa^2))^2. This argument does not apply to the sharp window or automatically to the n=3 window.',
    'resolvent':'I1(x)=integral_[0,1]^2 du dv /(x+u+v). Let E(beta;q)=sum_n I1(lambda_n+m^2+q(1-beta^2)/4), with the prescribed scalar tower multiplicity one. The complete sum converges by lambda_n~n^2.',
    'reduced_kernel':'K2_E(q)/h=q H(q), H(q)=-xi I1_total/2+(1/4)integral_0^1 beta^2 E(beta;q) dbeta.',
    'analytic_domain':'The physical q sheet is C minus (-infinity,-4m^2]. Uniform convergence of the full tower on compact subsets follows from the n^-2 resolvent bound; differentiated sums have n^-4 bounds. All spectral masses, including the zero mode, are retained.',
    'nonreal_exclusion':'For Im q=y!=0, the displayed exact imaginary integrand has strict sign -sign(y) after the positive beta,u,v integrations and sum. The local xi term is real. H(q) therefore has no nonreal physical-sheet zero.',
    'real_gap':'For -4m^2<q<0, every resolvent is positive and greater than its value at q=0. H(q)>H(0) for q<0. At the nonzero threshold the limiting integral remains finite and has the same strict inequality. For all fixed xi<=1/6, H(0)>=0, excluding any gap or nonzero threshold pole.',
    'cut_banks':'For each timelike s>4m^2, the zero-mode u+v continuum and beta in (0,1) supply strictly nonzero Stieltjes density. The boundary value of Im H has strict lateral sign. Positive KK contributions cannot cancel it. There are no physical-bank zeros away from threshold and origin.',
    'positive_axis':'Hprime(q)<0 for q>0, H(0)=(1/12-xi/2)I1_total, and H(infinity)=-xi I1_total/2. Dominated convergence uses E(beta;q)<=I1_total. Thus xi<=0 has no positive-axis zero; 0<xi<1/6 has exactly one simple positive-axis zero; xi=1/6 has only the origin zero of H.',
    'residue':'At the unique positive q zero, dK2_E/dq=q Hprime<0. Since K2(z)=-K2_E(-z), K2prime at z=-q has the same negative sign. Its nonzero physical spin-2 pole is tachyonic and has negative residue in the supplied E2 normalization, h>0.',
    'origin':'A nonzero Einstein coefficient gives the separately recorded origin pole. For xi=1/6 the origin is degenerate (massive q^2 or massless q^2 log q behavior); it is not counted as a nonzero pole.',
    'scope':'Only the physical sheet of scalar spin 2 for the specified n=2 smooth window. Adjacent sheets, spin zero, other matter combinations and real-time existence still require their own analysis.'})
rows=[]
for eps in ['0p1','0p01','0p001']:
    local=json.loads((D/('r3_real_circles8192_eps'+eps+'.json')).read_text())
    for name,species in populations():
        if len(species)!=1 or species[0][0]!='scalar':continue
        spin,xx,mass,count=species[0];xx=F(xx)
        raw={'epsilon':eps,'population':name,'xi':str(xx),'mass_over_kappa':mass,'H_origin_coefficient':str(F(1,12)-xx/2),'H_infinity_coefficient':str(-xx/2)}
        emit('eps'+eps+'_'+name+'_raw',raw)
        if xx<=0:record={**raw,'nonzero_physical_poles':0,'nonreal_physical_poles':0,'reason':'Positive Stieltjes function plus nonnegative constant.'}
        elif xx<F(1,6):
            key=name+'_FW_root0_certified'
            certificate=local.get(key)
            record={**raw,'nonzero_physical_poles':1,'nonreal_physical_poles':0,'pole_location':'Euclidean q>0, Lorentzian z=-q<0','simple':True,'residue_sign':-1,'local_coordinate_source':'r3_real_circles8192_eps'+eps+'.json','local_coordinate_key':key,'preserved_local_certificate':certificate}
        elif xx==F(1,6):record={**raw,'nonzero_physical_poles':0,'nonreal_physical_poles':0,'origin':'Degenerate; excluded from the nonzero census.'}
        else:record={**raw,'classification':'Outside this fixed-population classification.'}
        emit('eps'+eps+'_'+name+'_census',record);rows.append(record)
emit('catalog',rows)
emit('coverage',{'scalar_preparations':len(rows),'nonzero_physical_poles':sum(r.get('nonzero_physical_poles',0) for r in rows),'nonreal_physical_poles':sum(r.get('nonreal_physical_poles',0) for r in rows),
    'missing_local_coordinate_records':[r['population'] for r in rows if r.get('nonzero_physical_poles')==1 and r.get('preserved_local_certificate') is None],
    'all_R3_channels_complete':False,'adjacent_census_complete':False,'independent_verification_complete':False})
