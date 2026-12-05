"""Transfer independently checked integrand signs to complete Euclidean axes."""
import json,re
from pathlib import Path
import sympy as s
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations

mp.mp.dps=110;d=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');out={}
def load(n):return json.loads((d/(n+'.json')).read_text())
def emit(k,v):out[k]=v;(d/'euclidean_monotonicity.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
def num(x):return mp.mpf(re.sub(r'`+[0-9.]*','',x).replace('*^','e'))
old=load('euclidean_barriers_sympy_corrected');values=load('euclidean_rolle_sympy');der=load('euclidean_derivative_rolle');wl=load('euclidean_derivative_wolfram');comparison=[];critical=[]
for key,row in der.items():
    if key.endswith('_assessment'):
        other=wl[key];count=int(other['global_integrand_zero_count']);sign=None if other['uniform_integrand_sign']=='Null' else int(other['uniform_integrand_sign']);emit(key+'_comparison',{'Python':row,'Wolfram':other,'count_difference':row['global_integrand_zero_count']-count,'uniform_signs_agree':row['uniform_integrand_sign']==sign});comparison.append(row['global_integrand_zero_count']==count and row['uniform_integrand_sign']==sign)
    if '_event_' in key and row['kind']=='critical':
        low,high=map(mp.mpf,row['delta_interval']);value=num(wl[key]['delta']);pad=mp.mpf('1e-80')*(1+max(abs(low),abs(high)));inside=low-pad<=value<=high+pad;critical.append(inside);emit(key+'_independent_value',{'Wolfram':wl[key]['delta'],'Python_interval':row['delta_interval'],'serialization_allowance':mp.nstr(pad,90),'contained':inside})
emit('derivative_engine_comparison',{'distinct_integrands':len(comparison),'all_counts_and_signs_agree':all(comparison),'critical_values':len(critical),'all_independent_values_enclosed':all(critical),'kernel_messages':wl['kernel_messages']})
if not all(comparison+critical):raise ArithmeticError('Derivative sign cross-verification is unresolved.')
pv=load('pv_positive_window_sympy');pvwl=load('pv_positive_window_wolfram');emit('PV_window_identity',{'Python_difference':pv['raw']['difference'],'Wolfram_difference':pvwl['raw']['difference'],'Wolfram_messages':pvwl['kernel_messages']})
u,f,xi,t,a,b=s.symbols('u f xi t a b',positive=True);FW=(6*f+u-6)/(12*u*u);g=s.factor(u*(s.Rational(1,6)-xi)/2-u*u*FW);smooth=s.integrate(s.exp(-t*a),(a,0,1))**2;h=(1-s.exp(-t))**2/t**2;first=s.integrate((1-b*b)/4,(b,0,1));second=s.integrate(((1-b*b)/4)**2,(b,0,1))
emit('new_symbolic_operands',{'scalar_spin2_g':str(g),'scalar_reconstruction_difference':str(s.factor(g-((1-f)/2-xi*u/2))),'scalar_fprime_at_zero':str(-first),'scalar_fsecond_at_zero':str(second),'smooth_Laplace_mixture':str(smooth),'smooth_weight_difference':str(s.simplify(smooth-h)),'smooth_weight_derivative':str(s.factor(s.diff(h,t)))})
emit('analytical_transfer',{'all_windows':'K_E(q)=integral ds w(s)T(s)g(sq)/s^3, with positive T and the fixed positive gravitational windows (PV positivity independently proved). Uniform gprime sign transfers directly to Kprime.','smooth_n2':'h(s)=exp(-m^2*s)T(s)*[(1-exp(-s))/s]^2 is a positive Laplace mixture, so hprime<0. Integration by parts gives Kprime(q)=-(1/q)*integral hprime(s)g(sq) ds. Uniform g sign therefore transfers to Kprime even when gprime changes sign. The boundary term vanishes: at s=0, the worst 5D heat trace makes h*g=O(s^(1/2)); at infinity h*g=O(1/s).','scalar_spin2':'For every fixed positive window and positive scalar tower, Ksecond(q)=-(1/2)*integral ds w(s)T(s) fsecond(sq)/s<0 for q>0. With I1=integral ds w(s)T(s)/s^2>0, Kprime(0+)=(1/12-xi/2)*I1 and Kprime(infinity)=-xi*I1/2, by dominated convergence. Thus xi=1/12 has exactly one maximum and one nonzero Euclidean zero; xi<=0 is strictly increasing; xi=1/6 is strictly decreasing for q>0. No complex-sheet conclusion is inferred from concavity.'})
def resolve(source,key):
    while key+'_alias' in source:key=source[key+'_alias']['identical_to']
    return source.get(key+'_assessment',{}).get('uniform_integrand_sign')
def sign(base,derivative=False):
    row=old[base+('_derivative_sign' if derivative else '_sign')]
    if row['uniform_sign_certificate']:return int(row['candidate_sign'])
    return resolve(der,base+'_derivative') if derivative else resolve(values,base)
rows=[]
for pop,sp in populations():
    for ch in ['FW','FR']:
        gs=[sign(pop+'_'+lev+'_'+ch) for lev in ['zero_mode','positive_KK']];ds=[sign(pop+'_'+lev+'_'+ch,True) for lev in ['zero_mode','positive_KK']];row={'population':pop,'channel':ch,'g_signs_zero_positive':gs,'gprime_signs_zero_positive':ds,'four_dimensional_all_windows_derivative_sign':ds[0],'bilayer_sharp_derivative_sign':ds[0] if ds[0] in [-1,1] and ds[0]==ds[1] else None,'four_dimensional_smooth_n2_derivative_sign':gs[0] if gs[0] in [-1,1] else ds[0],'bilayer_smooth_n2_derivative_sign':gs[0] if gs[0] in [-1,1] and gs[0]==gs[1] else ds[0] if ds[0] in [-1,1] and ds[0]==ds[1] else None}
        if ch=='FW' and len(sp)==1 and sp[0][0]=='scalar':
            xx=s.Rational(sp[0][1]);row['all_windows_scalar_concavity']={'second_derivative_sign':-1,'initial_slope_over_I1':str(s.Rational(1,12)-xx/2),'final_slope_over_I1':str(-xx/2),'axis_shape':'strictly increasing' if xx<=0 else 'exactly one maximum and one nonzero Euclidean zero' if xx<s.Rational(1,6) else 'strictly decreasing for q>0'}
        emit(pop+'_'+ch+'_monotonicity',row);rows.append(row)
emit('coverage',{'population_channels':len(rows),'bilayer_smooth_channels_with_global_monotonicity':sum(r['bilayer_smooth_n2_derivative_sign'] is not None for r in rows),'all_window_scalar_concavity_channels':sum('all_windows_scalar_concavity' in r for r in rows),'limitations':'A null sign is unresolved by these transfer tests, not a claim of nonmonotonicity. Scalar maxima have exact counts; their coordinates and other stationary points remain separate calculations.'})
logs={}
for name in ['euclidean_derivative_wolfram','pv_positive_window_wolfram']:
    folder=Path('_scratch/s11c/path_a_stage1_a1_'+name);logs[name]=[{'stream':stream,'line':i,'text':line} for stream in ['stdout','stderr'] for i,line in enumerate((folder/stream).read_text().splitlines(),1) if '::' in line]
emit('literal_Wolfram_messages',logs)
