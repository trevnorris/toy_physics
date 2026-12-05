#!/usr/bin/env python3
"""Sharp scalar asymptotic roots and a Bromwich-domain obstruction.

An analytic contour bound accompanies the numerical high-index roots. The
script never substitutes a pole deletion or a new retarded prescription.
"""
import argparse,json
from pathlib import Path
import sympy as s
import mpmath as mp


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();out={}
    def emit(k,v):
        out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    z,e=s.symbols('z exponential_saddle');coeff=[s.Integer(1)]
    for j in range(1,10):coeff.append(coeff[-1]*(4*j+2))
    fexp=e;falg=-2*sum((-1)**j*s.factorial(2*j)/(s.factorial(j)*z**(j+1)) for j in range(10))
    j1exp=-4*e/z*sum(coeff[j]/z**j for j in range(10))
    j1alg=-2*sum((-1)**j*s.factorial(2*j)/(s.factorial(j)*(j+1)*z**(j+1)) for j in range(10))
    j2=s.expand(s.Rational(2,3)*(fexp+falg+s.Rational(1,2)+z*(j1exp+j1alg)/4))
    j3=s.expand(s.Rational(2,5)*(fexp+falg+s.Rational(1,4)+z*j2/4))
    kernel=s.expand(j3/2-s.Rational(1,4))
    emit('asymptotic_operands',{'e_definition':'sqrt(pi)*exp(z/4)/sqrt(z)',
        'J1_exponential_coefficients':[str(x) for x in coeff],
        'K_over_h_exponential_multiplier':str(s.series(kernel.coeff(e),z,s.oo,6)),
        'K_over_h_algebraic':str(s.series(kernel.subs(e,0),z,s.oo,6)),
        'derivation':'Differentiate J1(-z)=-integral f(-z)/z dz, then use the exact J2/J3 recurrence. The algebraic expansion follows the complementary-error-function integral.'})
    mp.mp.dps=70
    def fmt(x):return mp.nstr(x,60)
    def enc(x):return {'real':fmt(mp.re(x)),'imag':fmt(mp.im(x))}
    # Explicit inequalities valid for leading roots with y>=500 and 0<x<y/10.
    radius_scaled=mp.mpf(200);ymin=mp.mpf(500);rmax=radius_scaled/ymin
    dlow=mp.mpf(1)/4-mp.mpf('1.5')/(ymin-rmax)
    dhigh=mp.mpf(1)/4+mp.mpf('1.5')/(ymin-rmax)
    lower_scaled=radius_scaled*(dlow-dhigh**2*rmax*mp.exp(dhigh*rmax)/2)/4
    exp_bound_scaled=mp.exp(dhigh*rmax)*14*mp.sqrt(2)/(4*(mp.mpf('.9')-2*rmax/ymin))
    alg_bound_scaled=2**(mp.mpf(7)/4)/(6*(1-rmax/ymin))
    emit('Rouche_uniform_bounds',{'region':'leading zero z0=x+i*y with y>=500, 0<x<y/10; disk |z-z0|=200/y',
        'leading_function':'L(z)=-1/4-2*sqrt(pi)*exp(z/4)*z^(-3/2)',
        'contour_representation':'Jn(-z)=integral_(s=1 to 1+exp(i*pi/4)*infinity) ds s^(-n) f(-s*z), by analytic continuation from Re(z)<0, Im(z)>0',
        'f_exact_split':'f(-Z)=sqrt(pi)*exp(Z/4)/sqrt(Z) - (2/Z)*integral_0^infinity exp(-t)*(1+4*t/Z)^(-1/2) dt',
        'bound_domain':'For |arg(Z)|<=3*pi/4, |1+4*t/Z|>=1/sqrt(2); on s=1+exp(i*pi/4)*t, |s|>=1+t/sqrt(2).',
        'J3_exponential_remainder_bound':'abs(leading exponential J3)*14*sqrt(2)/(Im(z)-Re(z))',
        'J3_algebraic_bound':'2^(7/4)/(3*abs(z))',
        'y_times_lower_abs_L':fmt(lower_scaled),
        'y_times_upper_exponential_remainder_of_K':fmt(exp_bound_scaled),
        'y_times_upper_algebraic_remainder_of_K':fmt(alg_bound_scaled),
        'y_times_upper_total_remainder':fmt(exp_bound_scaled+alg_bound_scaled),
        'lower_minus_upper':fmt(lower_scaled-exp_bound_scaled-alg_bound_scaled),
        'zero_count_statement':'If the displayed lower-minus-upper is positive, Rouche gives the same zero count as L on every stated disk. L has one simple zero there, from its fixed-point equation and |Delta H|<0.102.'})
    emit('leading_zero_construction',{'index':'integer n>=20','Y_n':'8*pi*n+7*pi','seed':'6*log(Y_n)-4*log(8*sqrt(pi))+i*Y_n',
        'fixed_point':'z=6*Log(z)-4*log(8*sqrt(pi))+i*(8*pi*n+4*pi)',
        'map_domain':'unit disk around seed; for Y_n>=8*pi*20+7*pi>500, the seed displacement is <0.601 and the Lipschitz bound is <6/(Y_n-1)<0.013. Hence the unit disk maps strictly into itself.',
        'root_location':'The leading zero lies at 0<Re(z)<Im(z)/10 with Im(z)>500; consecutive disks of radius 200/Im(z) are disjoint.',
        'frequency_consequence':'Im(sqrt(z_n+k^2)) grows as sqrt(4*pi*n) for every fixed real k. Thus no finite horizontal omega contour lies above all physical-sheet poles.'})
    def master(z):
        q=-z;f=mp.hyp1f1(1,mp.mpf('1.5'),-q/4)
        one=-mp.euler-mp.log(q)+2+q*mp.hyper([1,1],[2,mp.mpf('2.5')],-q/4,maxterms=1000000)/6
        two=mp.mpf(2)/3*(f+mp.mpf('.5')-q*one/4)
        three=mp.mpf(2)/5*(f+mp.mpf('.25')-q*two/4)
        return (three-mp.mpf('.5'))/2
    for n in [100,200,400]:
        yy=8*mp.pi*n+7*mp.pi;seed=6*mp.log(yy)-4*mp.log(8*mp.sqrt(mp.pi))+1j*yy
        lead=mp.findroot(lambda z:z-6*mp.log(z)+4*mp.log(8*mp.sqrt(mp.pi))-1j*(8*mp.pi*n+4*mp.pi),seed,tol=mp.mpf('1e-60'))
        root=mp.findroot(master,(lead,lead+mp.mpf('.01')),tol=mp.mpf('1e-55'),maxsteps=100)
        residue=1/mp.diff(master,root);omega=mp.sqrt(root)
        emit('high_index_'+str(n),{'leading_root':enc(lead),'full_kernel_root':enc(root),'kernel_value':enc(master(root)),
            'distance_to_leading':fmt(abs(root-lead)),'Rouche_disk_radius':fmt(200/mp.im(lead)),
            'residue_times_h':enc(residue),'omega_over_cLambda':enc(omega),
            'individual_retarded_pole_term_magnitude_at_t1':fmt(abs(residue/(2*omega))*mp.exp(mp.im(omega)))})
    emit('retarded_domain',{'preparation':'R1 Pop-S0 m=0 xi=0 spin 2',
        'ordinary_Bromwich_inverse':'No half-plane of analyticity exists for 1/K(omega^2-k^2), because of the proved sequence of upper-half-plane poles.',
        'scope':'This obstructs a causal inverse of finite exponential order, the class required by an ordinary Bromwich/Laplace inversion. It does not claim that every broader generalized-function prescription is impossible.',
        'no_new_prescription':'No poles are deleted, displaced, or assigned an ad-hoc causal contour. A direct classical response satisfying the requested ordinary Laplace prescription cannot be reported for this preparation.'})


if __name__=='__main__':main()
