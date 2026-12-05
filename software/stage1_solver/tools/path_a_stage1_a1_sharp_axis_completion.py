"""Global positive-Euclidean-axis counts for the four-dimensional sharp window."""
import json
from fractions import Fraction as F
from pathlib import Path
import sympy as s
from path_a_stage1_a1_metric_kernel import populations

d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');old=json.loads((d/'euclidean_barriers_sympy_corrected.json').read_text());rolle=json.loads((d/'euclidean_rolle_sympy.json').read_text());cross=json.loads((d/'euclidean_uv_assessment.json').read_text());out={}
def emit(k,v):out[k]=v;(d/'sharp_axis_completion.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
q,q1,q2,u,m=s.symbols('q q1 q2 u m',positive=True);g=s.Function('g');tail=s.Integral(g(u)/u**3,(u,q,s.oo));ratio=s.exp(m*m*u*(1/q1-1/q2));derivative=s.factor(s.diff(s.log(ratio),u))
emit('exact_identities',{'sharp_kernel':'K_E(q)=q^2 integral_q^infinity exp(-m^2*u/q) g(u)/u^3 du','massless_tail_derivative':str(s.diff(tail,q)),'massless_derivative_residual':str(s.simplify(s.diff(tail,q)+g(q)/q**3)),'massive_log_weight_ratio_derivative':str(derivative),'ratio_derivative_residual':str(s.factor(derivative-m*m*(q2-q1)/(q1*q2)))})
emit('global_count_argument',{'massless':'F(q)=K_E(q)/q^2 has derivative -g(q)/q^3 and tends to zero as q tends to infinity. Between consecutive zeros of F there is a zero of g; after the final finite zero of F there is another extremum unless F is identically zero. Therefore the number of positive zeros of F cannot exceed the number of positive zeros of g. The supplied nonzero endpoint/asymptotic coefficients exclude an identically zero tail.','massive_one_crossing':'For q2>q1 the ratio of weights W(q2,u)/W(q1,u) is zero on [q1,q2) and exp(m^2*u*(1/q1-1/q2)) above q2, hence nondecreasing. If g has one sign change at u0, subtract the constant ratio at u0 from the weighted integral at any zero. Both sign regions then give the same strict crossing direction. Thus at most one zero exists. The removed positive-length interval makes the result strict also at m=0.','uniform_sign':'A nonzero uniform sign of g is preserved by the positive sharp Schwinger weight.','local_count_role':'Only separately isolated real zeros are counted below. Equality between their number and the global upper bound establishes exhaustion. No complex-plane exterior conclusion follows.','independent_ODE_comparison':cross['ODE_comparison']})
def integrand_record(key):
    prior=old[key+'_sign']
    if prior.get('uniform_sign_certificate'):return {'count':0,'uniform_sign':int(prior['candidate_sign']),'source':'euclidean_barriers_sympy_corrected'}
    while key+'_alias' in rolle:key=rolle[key+'_alias']['identical_to']
    row=rolle[key+'_assessment'];return {'count':row['global_integrand_zero_count'],'uniform_sign':row['uniform_integrand_sign'],'source':'euclidean_rolle_sympy','source_key':key}
records=[]
for index,(name,species) in enumerate(populations()):
    mass=F(species[0][2]);path=d/f'sharp_circle_catalog_pop{index:02d}.json';catalog=json.loads(path.read_text())['catalog'] if path.exists() else []
    for channel in ['FW','FR']:
        key=name+'_zero_mode_'+channel;sign=integrand_record(key);bound=sign['count'] if mass==0 or sign['count'] in [0,1] else None
        roots=[row for row in catalog if row['channel']==channel and row['sheet']=='physical' and row['location']=='negative_real_Euclidean'];raw={'population':name,'channel':channel,'mass_over_Lambda':str(mass),'integrand_evidence':sign,'global_positive_axis_zero_upper_bound':bound,'isolated_real_zero_count':len(roots),'roots':roots,'local_certificate_source':str(path) if roots else None};emit(name+'_'+channel+'_operands',raw)
        complete=bound is not None and bound==len(roots);record={'global_Euclidean_count_complete':complete,'exact_nonzero_positive_Q2_zero_count':len(roots) if complete else None,'static_domain':'Fourier-axis poles: oscillatory / boundary-prescription-dependent; no decaying Yukawa assignment.' if roots else 'No nonzero Euclidean-axis pole.' if complete else 'Unresolved.','origin':'Origin degeneracies and infrared convergence are separate; no-zero away from the origin does not assert a finite static integral.'};emit(name+'_'+channel+'_assessment',record);records.append(record)
emit('coverage',{'population_channels':len(records),'all_global_positive_axis_counts_complete':all(r['global_Euclidean_count_complete'] for r in records),'global_nonzero_Euclidean_poles':sum(r['exact_nonzero_positive_Q2_zero_count'] or 0 for r in records),'complex_exterior_complete':False})
