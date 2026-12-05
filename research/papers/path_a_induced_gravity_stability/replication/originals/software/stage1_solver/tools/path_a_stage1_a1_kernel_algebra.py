#!/usr/bin/env python3
"""Reduce the saved exact heat form factors to polynomial alpha weights.

The reduction removes removable u=0 singularities before regulator integration.
It also computes individual threshold monodromies, preserving sheet labels.
"""
import argparse,json
from pathlib import Path
import sympy as s


def main():
    p=argparse.ArgumentParser();p.add_argument('--bv',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();out={}
    def enc(x):
        if isinstance(x,s.Basic):return str(x)
        if isinstance(x,dict):return {str(k):enc(v) for k,v in x.items()}
        if isinstance(x,(list,tuple)):return [enc(v) for v in x]
        return x
    def emit(k,v):
        out[k]=enc(v);a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':out[k]}),flush=True)
    u,f,xi,t,beta,x=s.symbols('u f xi t beta x');c=s.symbols('c0:3')
    fp=(1-(1+u/2)*f)/(2*u);fpp=s.diff(fp,u)+s.diff(fp,f)*fp
    forms=json.loads(a.bv.read_text())['signed_spin_form_factors'];weights={}
    for spin,row in forms.items():
        weights[spin]={'A1':row['A1']}
        for channel in ['FW','FR']:
            form=s.sympify(row[channel]);ansatz=c[0]*f+c[1]*fp+c[2]*fpp
            eqs=s.Poly(s.together(ansatz-form).as_numer_denom()[0],u,f).coeffs()
            sol=s.solve(eqs,c,dict=True)[0];poly=s.expand(c[0]-c[1]*t+c[2]*t*t).subs(sol)
            disc=s.factor(2*s.integrate(poly.subs(t,(1-x*x)/4),(x,0,beta))/2)
            result={'alpha_weight':s.factor(poly),'alpha_weight_coefficients':[s.expand(poly).coeff(t,j) for j in range(3)],
                'master_derivative_coefficients':sol,'reconstruction_residual':s.factor((ansatz-form).subs(sol)),
                'threshold_polynomial':disc,'local_integral':s.factor(disc.subs(beta,1))}
            weights[spin][channel]=result;emit(spin+'_'+channel,result)
    emit('weights',weights)
    r=s.symbols('r');matrix=s.Matrix([[j**k for j in [2,4,6]] for k in range(3)])
    pv=matrix.inv()*s.Matrix([-1,-r,-r*r])
    emit('regulator_moments',{'gravity_PV_weights':[1,*[s.factor(v) for v in pv]],'r':'physical m^2/Lambda^2; absolute regulator masses squared 2,4,6',
        'sharp_I0':'E1(x)','sharp_I1':'exp(-x)-x*E1(x)',
        'smooth_n_I0':'-sum_(j=0)^n (-1)^j binomial(n,j) log(x+j)',
        'smooth_n_I1':'sum_(j=0)^n (-1)^j binomial(n,j) (x+j)log(x+j)',
        'PV_I0':'-sum_a C_a log(M_a^2+alpha(1-alpha)Q^2)',
        'PV_I1':'sum_a C_a M_a^2 log(M_a^2)',
        'IR_endpoint':'x log x is continued by its limit 0 at x=0; curvature kernels use Q^2>0, not the divergent massless local I0(0).',
        'monodromy':'At channel threshold z=4*M_a^2, the upper-edge discontinuity of C_nl is 2*pi*i*h*C_a*threshold_polynomial(sqrt(1-4*M_a^2/z)). Each threshold has its own sheet integer.'})
    emit('kernel_definitions',{'prefactor':'h=hbar*c/(32*pi^2)','A':'h sum_species A1*I1(m^2)',
        'C_nl':'h sum_species integral_0^1 dalpha W(alpha*(1-alpha))*I0(m^2+alpha*(1-alpha)*Q^2)',
        'B_nl':'same expression with R weight','K2_E':'Q^2*(A/2-Q^2*C_nl)','K0s_E':'Q^2*(A+6*Q^2*B_nl)',
        'K2_z':'z*(A/2+z*C_nl(-z))','K0s_z':'z*(-A+6*z*B_nl(-z))',
        'rho':'Im(K(s+i0))/(pi*abs(K(s+i0))^2), including separate distributions for real simple poles',
        'sheet_scope':'With multiple PV/window/KK thresholds there is more than one adjacent nonphysical sheet. A sheet record must specify threshold windings; one undifferentiated second-sheet tag is insufficient.'})


if __name__=='__main__':main()
