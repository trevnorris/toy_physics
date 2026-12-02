#!/usr/bin/env python3
"""Independent finite-difference check of the interval/cover distinction; no completion adopted."""
import argparse,json
from pathlib import Path
import numpy as np
import sympy as s
from scipy.integrate import quad

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text())
    data=json.loads(Path(cfg['foundations']).read_text());y,H,eps,A=s.symbols('y H epsilon A5',real=True,positive=True)
    ay=1+eps*s.sin(s.pi*y/H)
    # The curvature expression is read from the parent-curvature computation.
    a=s.Function('a')(y);R=s.sympify(data['E1_geometry']['R5'],locals={'y':y,'a':s.Function('a'),'H':s.S.Zero})
    # Avoid assumptions mismatches by replacing serialized symbolic names explicitly.
    R=R.subs({z:0 for z in R.free_symbols if str(z)=='H'})
    rr=R.subs({s.diff(a,y,2):s.diff(ay,y,2),s.diff(a,y):s.diff(ay,y),a:ay},simultaneous=True)
    density=s.simplify(A*ay**4*rr)
    first=s.integrate(s.diff(density,eps).subs(eps,0),(y,0,H))
    jump0=2*s.diff(ay,y).subs(y,0);jumpH=-2*s.diff(ay,y).subs(y,H)
    # Distribution derivative is a''_smooth + jump(a') delta: use coefficient from the saved R.
    coeff=s.diff(R,s.diff(a,y,2))
    delta_action=s.simplify(A*(ay.subs(y,0)**4*coeff.subs(a,ay.subs(y,0))*jump0+ay.subs(y,H)**4*coeff.subs(a,ay.subs(y,H))*jumpH))
    cover_first=s.simplify(2*first+s.diff(delta_action,eps).subs(eps,0))
    fn=s.lambdify((y,eps),density.subs({A:1,H:1}),'numpy');rows=[]
    for e in cfg['epsilons']:
        plus,ep=quad(lambda z:float(fn(z,e)),0,1,epsabs=1e-12,epsrel=1e-12)
        minus,em=quad(lambda z:float(fn(z,-e)),0,1,epsabs=1e-12,epsrel=1e-12)
        delta=s.lambdify(eps,delta_action.subs({A:1,H:1}),'numpy')
        rows.append({'epsilon':e,'S_plus':plus,'S_minus':minus,'central_difference_interval':(plus-minus)/(2*e),'central_difference_cover':(2*plus+float(delta(e))-2*minus-float(delta(-e)))/(2*e),'quad_error_plus':ep,'quad_error_minus':em})
    out={'base_commit':cfg['base_commit'],'preparation':'Flat slices, Lambda5=0, zero face tension, endpoint-preserving warp variation; not a new physical sector.',
        'variation':str(ay),'endpoint_delta_a':[str(s.diff(ay,eps).subs(y,z)) for z in (0,H)],
        'curvature_from_saved_parent':str(R),'interval_integrand':str(density),'interval_first_variation':str(first),
        'cover_jump0':str(jump0),'cover_jumpH':str(jumpH),'cover_distribution_action':str(delta_action),'cover_first_variation':str(cover_first),
        'numeric_rows':rows,'interpretation_scope':'Compare the two boundary definitions only. Neither definition is selected as the governing E1c action.'}
    ar.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    if not all(np.isfinite(r[k]) for r in rows for k in r):raise RuntimeError('Nonfinite numerical data; raw output preserved.')
if __name__=='__main__':main()
