#!/usr/bin/env python3
"""Moving point-source shift with finite curvature coefficients retained."""
import argparse,json
from pathlib import Path
import sympy as s
from paper4_stage1c_parent import c2_matrix,parameters
from paper4_stage1c_tensor import encode

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());p=parameters()[1]
    k,r=s.symbols('k r',positive=True);w,ep,wx,wz=s.symbols('omega v_order wx wz',real=True);cm=s.symbols('c_m',positive=True)
    H,_,_=c2_matrix(s.Matrix([0,0,k]),w,p);basis=s.Matrix([[1,0,0,0,1,0],[-1,0,0,0,1,0],[0,0,0,0,0,1],[0,1,0,0,0,0],[0,0,1,0,0,0],[0,0,0,1,0,0]])
    change=s.diag(basis,s.eye(4));H=(change.T*H*change).applyfunc(s.factor)
    prior=json.loads(Path(cfg['static_input']).read_text());mapping={'c_m':cm,'velocity_order':ep,'wx':wx,'wz':wz}
    source=s.Matrix([s.sympify(row[0],locals=mapping) for row in prior['boosted_pair']['source_per_mass_from_parent']]);j=change.T*source
    ix=[4,8,9];block=H.extract(ix,ix).subs(w,ep*k*wz);jj=j.extract(ix,[0]);sol=-block.inv()*jj
    low=s.Matrix([s.factor(s.series(v,ep,0,2).removeO()) for v in sol]);CL=s.factor(low[1]/(ep*wz)*k*k)
    b=s.symbols('b_curv',positive=True);cl=s.factor(CL.subs(p['b1'],(b*p['UV']**2-3*p['b2'])/8))
    z=s.symbols('k2');den=s.denom(cl);mass2=-next(v for v in s.solve(den.subs(k*k,z),z) if v!=0)
    C0=s.limit(cl,k,0);Cinf=s.limit(cl,k,s.oo)
    residual=s.factor(cl-Cinf-(C0-Cinf)*mass2/(k*k+mass2))
    # Fourier scalar generator for k_i k_j CL(k)/k^4. The IR constant is killed
    # by the two spatial derivatives, not silently discarded in a monopole field.
    G4=s.sympify(prior['C1_static']['finite_separation_dependent_part_only'],locals={'r':r})
    Srad=s.factor(C0*G4+(C0-Cinf)*(s.exp(-s.sqrt(mass2)*r)-1)/(4*s.pi*mass2*r))
    ntrans_delta=-1/(8*s.pi*p['M2']*r)
    coef_v=s.factor(ntrans_delta-s.diff(Srad,r)/r)
    coef_rad=s.factor(ntrans_delta-s.diff(Srad,r,2)+s.diff(Srad,r)/r)
    eqres=(block*low+jj).applyfunc(lambda v:s.factor(s.series(v,ep,0,2).removeO()))
    out={'base_commit':cfg['base_commit'],'scalar_shift_block':block,'source_per_mass':jj,'solution_first_order':low,
      'C_L_k':CL,'C_L_curvature_notation':cl,'C_L_0':C0,'C_L_infinite_k':Cinf,'partial_fraction_residual':residual,
      'radial_generator':Srad,'position_shift_per_mass_coefficient_v':coef_v,'position_shift_per_mass_coefficient_vradial_rhat':coef_rad,
      'first_order_equation_residual':eqres,'scope':'Generic lambda!=1, 0<alpha<2, positive b for decaying Yukawa form. N_i(k)=m[-P_T/M_eff2+C_L(k)P_L]w/k^2. Static spin is transverse and unchanged. The separate time-gauge-locus solution is in special_probes.'}
    args.output.write_text(json.dumps(encode(out),indent=2)+'\n');print(json.dumps(encode(out)),flush=True)

if __name__=='__main__':main()
