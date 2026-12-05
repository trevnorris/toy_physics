"""Exact simplex representation of the fixed gravitational PV window."""
import json
from pathlib import Path
import sympy as s
a,t,x,y,z=s.symbols('a t x y z',positive=True);r=2-a
obj={};path=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/pv_positive_window_sympy.json')
def emit(k,v):obj[k]=v;path.write_text(json.dumps(obj,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
integrand=s.exp(-t*(r+a*x+(a+2)*y+(a+4)*z));integral=s.integrate(integrand,(z,0,1-x-y),(y,0,1-x),(x,0,1),conds='none');weight=s.exp(-r*t)-(r-4)*(r-6)*s.exp(-2*t)/8+(r-2)*(r-6)*s.exp(-4*t)/4-(r-2)*(r-4)*s.exp(-6*t)/8;reconstruction=a*(a+2)*(a+4)*t**3*integral
emit('raw',{'domain':'t>0, 0<=r<=1/4, a=2-r>0; the simplex has x,y,z>=0 and x+y+z<=1.','integrand':str(integrand),'integral':str(integral),'window':str(weight),'prefactor':str(a*(a+2)*(a+4)*t**3),'reconstructed_window':str(reconstruction),'difference':str(s.simplify(weight-reconstruction))})
emit('consequence',{'positive_window':'The integrand and prefactor are strictly positive on a simplex of nonzero volume. Thus the original fixed R2a window is strictly positive for t>0 for every physical mass in this stage.','use':'Uniform signs of g(u), or gprime(u), transfer to its regulated integral without changing any PV coefficient or threshold.','scope':'Gravitational three-regulator R2a only; this is not the two-regulator portal prescription.'})
