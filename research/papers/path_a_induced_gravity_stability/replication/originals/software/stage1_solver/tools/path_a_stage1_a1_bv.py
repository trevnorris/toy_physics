#!/usr/bin/env python3
"""Covariant quadratic heat trace from Gaussian Duhamel insertions.

Construct the five invariant coefficients from TT, conformal, endomorphism
and transverse-connection probes. This is Route A; it is not the separate
flat-space stress-tensor calculation requested as Route B.
"""
import argparse
import json
from pathlib import Path
import sympy as s


def enc(x):
    if isinstance(x,s.MatrixBase):return enc(x.tolist())
    if isinstance(x,s.Basic):return str(x)
    if isinstance(x,dict):return {str(k):enc(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [enc(v) for v in x]
    return x


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--local-reference',type=Path,required=True)
    a=p.parse_args();a.output.parent.mkdir(parents=True,exist_ok=True);out={}
    def emit(k,v):
        out[k]=enc(v);a.output.write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps({'key':k,'value':out[k]},sort_keys=True),flush=True)
    u=s.symbols('u',positive=True);xi=s.symbols('xi',real=True)
    F=s.symbols('f');alpha=s.symbols('alpha',real=True)
    fclosed=s.exp(-u/4)*s.sqrt(s.pi/u)*s.erfi(s.sqrt(u)/2)
    fp=(1-(1+u/2)*F)/(2*u)
    fpp=s.diff(fp,u)+s.diff(fp,F)*fp
    emit('master_function',{'integral':s.Integral(s.exp(-alpha*(1-alpha)*u),(alpha,0,1)),
         'closed':fclosed,'ODE_operand':2*u*s.diff(fclosed,u)+(1+u/2)*fclosed,
         'ODE_residual':s.simplify(2*u*s.diff(fclosed,u)+(1+u/2)*fclosed-1),
         'derivative_in_f_basis':fp,'second_derivative_in_f_basis':s.factor(fpp)})
    # Four-dimensional Gaussian averages: <l^2>=2/s, <(l^2)^2>=6/s^2,
    # <l_mu^2>=1/(2s), <l_i^2 l_j^2>=1/(4s^2) for i != j.
    # TT densitized Laplacian: V1=-2 k1 k2 h; pair contact=2(k1^2+k2^2).
    # At O(h_+ h_-), sqrt(g)=-1 and integral R=-Q^2.
    ric=(F-1+u/6)/u**2
    scalarW=s.factor(ric/2)
    # g_mu_nu=exp(2 sigma) delta_mu_nu, Q along one axis.
    # Shift l=k+alpha Q; V_sigma=-(2l^2+2(1-2alpha)l.Q+d Q^2).
    t=alpha*(1-alpha);d=2*(1-t-3*xi)
    integrand=s.expand(24+(2*(1-2*alpha)**2+8*d)*u+d**2*u**2)
    bubble=24*F+(18-48*xi)*u*F+24*u*fp+4*u**2*((1-3*xi)**2*F+2*(1-3*xi)*fp+fpp)
    contact=-8-(8-36*xi)*u
    volume=16
    localR=(2-12*xi)*u
    scalarR=s.factor((bubble+contact-volume-localR)/(72*u**2))
    emit('metric_Duhamel_probes',{'TT_heat_pair_after_a0':F-1+xi*u,
         'TT_local_R_pair':-(s.Rational(1,6)-xi)*u,'TT_C2_pair_over_Q4':2,
         'conformal_vertex_d':d,'conformal_Gaussian_bubble_integrand':integrand,
         'conformal_bubble_in_f_basis':s.factor(bubble),'conformal_contact':contact,
         'conformal_a0_pair':volume,'conformal_a1_pair':localR,
         'conformal_R2_pair_over_Q4':72,'scalar_F_W':scalarW,'scalar_F_R':scalarR})
    e2=F/2
    re=s.factor((-4*(F-1)-2*u*(F+fp))/(6*u))
    omega=s.factor((1-F)/(2*u))
    rbase=s.factor(scalarR.subs(xi,0)-ric/3)
    emit('universal_BV_coefficients',{'Ricci2':s.factor(ric),'R2':rbase,'R_E':re,'E2':e2,'Omega2':omega,
         'RE_probe_heat_remainder_over_s':-4*(F-1)-2*u*(F+fp),
         'connection_probe_heat_remainder_over_s':2*(1-F),
         'scalar_reconstruction_difference':s.factor(scalarR-(rbase+xi*re+xi**2*e2+ric/3))})
    # Signed bundle traces are supplied premises. At quadratic curvature order,
    # integral Riem F Riem = integral (4 Ric F Ric - R F R), modulo O(R^3).
    forms={
      'scalar':{'A1':s.Rational(1,6)-xi,'FW':scalarW,'FR':scalarR},
      'Dirac':{'A1':-(s.Rational(4,6)-1),'FW':s.factor(-2*ric+omega),
               'FR':s.factor(-4*ric/3-4*rbase-re-e2/4+omega/6)},
      'Maxwell':{'A1':s.Rational(4,6)-1-s.Rational(2,6),
                 'FW':s.factor(ric+e2/2-2*omega),
                 'FR':s.factor(2*ric/3+2*rbase+re+e2/3-omega/3)}
    }
    emit('signed_spin_form_factors',forms)
    small=sum((-u)**j*s.factorial(j)/s.factorial(2*j+1) for j in range(12))
    # Large positive real u recurrence from 2u f'+(1+u/2)f=1.
    coeff=s.symbols('a1:10');ansatz=sum(v/u**(j+1) for j,v in enumerate(coeff))
    polynomial=s.expand(2*u*s.diff(ansatz,u)+(1+u/2)*ansatz-1)
    solution=s.solve([polynomial.coeff(u,-j) for j in range(9)],coeff,dict=True)[0]
    large=ansatz.subs(solution)
    local={};asym={}
    for spin,values in forms.items():
        local[spin]={'A1':values['A1']}
        asym[spin]={}
        for channel in ('FW','FR'):
            low=s.series(values[channel].subs(F,small),u,0,5)
            high=s.series(values[channel].subs(F,large),u,s.oo,6)
            local[spin][channel]=s.expand(low.removeO()).coeff(u,0)
            emit(spin+'_'+channel+'_expansions',{'small_u':low,'large_positive_u':high,
                 'large_u_scope':'Positive real u; not a uniform complex-plane/Stokes-sector assertion'})
            asym[spin][channel]=high
    emit('local_limits',local)
    emit('master_large_u',{'ansatz':ansatz,'solved_coefficients':solution,'expansion':large,
         'ODE_remainder':s.factor(polynomial.subs(solution))})
    reference=json.loads(a.local_reference.read_text())['multiplet']
    N0,Nf,N1=s.symbols('N0 Nhalf N1')
    operands={
        'a1_R_coefficient':N0*local['scalar']['A1']+Nf*local['Dirac']['A1']+N1*local['Maxwell']['A1'],
        'a2_C2_coefficient':N0*local['scalar']['FW']+Nf*local['Dirac']['FW']+N1*local['Maxwell']['FW'],
        'a2_R2_coefficient':N0*local['scalar']['FR']+Nf*local['Dirac']['FR']+N1*local['Maxwell']['FR']}
    comparison=[]
    for key,left in operands.items():
        right=s.sympify(reference[key],locals={'N0':N0,'Nhalf':Nf,'N1':N1,'xi':xi})
        comparison.append({'key':key,'new_operand':left,'saved_E2_operand':right,'difference':s.simplify(left-right)})
    emit('saved_E2_local_comparison',comparison)
    emit('coverage',{'route':'A, covariant quadratic-curvature heat trace',
        'flat_space_full_momentum_Hessian':'Curvature expansion to quadratic order is exact for the flat-space metric two-point function',
        'Route_B':'not computed by this script','Wolfram_crosscheck':'separate serial job required',
        'regulated_s_integrals':'not evaluated here','pole_census':'not computed here'})


if __name__=='__main__':main()
