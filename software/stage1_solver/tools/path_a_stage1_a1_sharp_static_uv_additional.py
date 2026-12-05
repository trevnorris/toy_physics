"""Uniform, outward bounds on the sharp static Fourier ultraviolet remainder.

Split the exact E1 moment at x=q/8. Taylor's theorem applies below the split;
the remaining exact moment and integrated polynomial have exponential bounds.
No static Fourier integral or previously completed loop is replayed.
"""
import json
import math
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r2_interval_census_bank import iq, lo, hi

mp.mp.dps = 120
mp.iv.dps = 100
iv = mp.iv
out = {}
d = Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
def text(x): return mp.nstr(x, 90)
def enc(x): return [text(lo(x)), text(hi(x))]
def upper(x): return iv.mpf(hi(x))
def emit(k,v):
    out[k]=v
    (d/'sharp_static_uv_additional.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'key':k,'value':v}),flush=True)
def binomial(x,n): return F(math.prod(x-j for j in range(n)), math.factorial(n))

N = 28
q0 = iv.mpf(1024)
emit('derivation', {'J_l': '2/q integral_0^(q/4) (1-4x/q)^(l-1/2) E1(r+x) dx',
                   'polynomial_remainder': 'Below x=q/8, |remainder_N| <= |binomial(l-1/2,N+1)| 2^(N+1-(l-1/2)) (4x/q)^(N+1). Integral x^(N+1)E1(r+x) <= (N+1)!/(N+2).',
                   'exponential_tail': 'Above q/8, E1(r+x)<=exp(-x)/x. The exact-weight integral and every polynomial term are bounded explicitly by elementary incomplete-gamma sums.',
                   'inverse_identity': '1/K-Gs=(Ks-K)/(K Ks)+(1-Ks Gs)/Ks. The first M+1 product coefficients vanish algebraically by the formal inverse recurrence; only the remaining product terms enter the bound.',
                   'Fourier_bound': '|delta P_j(r)|<=1/pi integral_1024^infinity |delta G_j(-q)| dq for every r>0.',
                   'accuracy_scope': 'Rigorous analytic UV truncation enclosure, excluding finite-interval Fourier quadrature and floating evaluation roundoff. Contact distributions are supported only at r=0.',
                   'order': N, 'q_lower': '1024'})
for population, species in [row for row in populations() if row[0] in ['Pop-M','Pop-Mix2']]:
    mass = F(species[0][2])**2
    r = iq(mass)
    a1 = F(0)
    polynomials = [[F(0)]*3 for _ in range(2)]
    for spin, xi, m, count in species:
        aa,w,b = beta_weights(spin,xi)
        a1 += count*aa
        for ch,p in enumerate([w,b]): polynomials[ch] = [x+count*y for x,y in zip(polynomials[ch],p)]
    if mass:
        c0 = -iv.euler-sum((-r)**j/(j*math.factorial(j)) for j in range(1,81))
        er = hi(r**81/(81*math.factorial(81)))
        c0 += iv.mpf([-er,er])
        I = [c0-iv.log(r)]
        for j in range(1,N+3): I.append((iv.exp(-r)-r*I[-1])/j)
    else: I = [None]+[iq(F(1,j)) for j in range(1,N+3)]
    A = iq(a1)*I[1]
    bounds = []
    for ch,poly in enumerate(polynomials):
        scale = 1 if ch==0 else 6
        leading = (-a1/2 if ch==0 else a1)+2*scale*sum(poly)
        coeff = [iq(leading)*I[1]]
        for n in range(1,N+1):
            exact = sum(poly[l]*(-4)**n*binomial(F(2*l-1,2),n) for l in range(3))
            coeff.append(2*scale*iq(exact)*math.factorial(n)*I[n+1])
        first = 0 if leading else next(j for j in range(1,len(coeff)) if lo(abs(coeff[j]))>0)
        power = 1-first
        if power not in [0,1]: raise ArithmeticError('This bound needs the emitted leading power handled explicitly.')
        den = coeff[first:]
        M = len(den)-1
        inverse = [1/den[0]]
        for n in range(1,M+1): inverse.append(-sum(den[j]*inverse[n-j] for j in range(1,n+1))/den[0])
        polyerror = iv.mpf(0)
        experror = iv.mpf(0)
        for l,weight in enumerate(poly):
            exponent = F(2*l-1,2)
            remainder = 2/q0*abs(iq(binomial(exponent,N+1)))*iv.power(2,iq(F(N+1)-exponent))*(4/q0)**(N+1)*math.factorial(N+1)/(N+2)
            b = q0/8
            exact_tail = 4/q0*iv.power(2,-iq(exponent+1))/(iq(exponent+1))*iv.exp(-b)
            polynomial_tail = iv.exp(-b)/b
            for n in range(1,N+1):
                gamma = math.factorial(n-1)*iv.exp(-b)*sum(b**k/math.factorial(k) for k in range(n))
                polynomial_tail += abs(iq(binomial(exponent,n)))*(4/q0)**n*gamma
            polynomial_tail *= 2/q0
            polyerror += scale*q0*q0*abs(iq(weight))*remainder
            experror += scale*q0*q0*abs(iq(weight))*(exact_tail+polynomial_tail)
        lower_series = abs(den[0])-sum(abs(v)/q0**j for j,v in enumerate(den[1:],1))
        lower_physical = lower_series-(polyerror+experror)/q0**power
        products = []
        for n in range(M+1,2*M+1):
            products.append((n,sum(den[j]*inverse[n-j] for j in range(max(0,n-M),min(M,n)+1))))
        emit(population+'_ch'+str(ch)+'_operands', {'leading_q_power':power, 'K_series_lower_coefficient':enc(lower_series),
             'physical_K_lower_coefficient':enc(lower_physical), 'K_polynomial_error_at_q0':enc(polyerror),
             'K_exponential_error_at_q0':enc(experror), 'nonvanishing_inverse_product_coefficients':[[n,enc(v)] for n,v in products],
             'q_dependence': 'K error <= Epoly*(1024/q)^28 + Eexp*(q/1024)*exp(-(q-1024)/8); |Ks|>=Ls*q^p and |K|>=L*q^p.'})
        positive = lo(lower_physical)>0 and lo(lower_series)>0
        emit(population+'_ch'+str(ch)+'_lower_bound_assessment', {'strict_positive_lower_bounds':positive})
        if not positive: raise ArithmeticError('UV inverse denominator is not enclosed away from zero.')
        integral_poly = polyerror*q0**(1-2*power)/(N+2*power-1)/(lower_physical*lower_series)
        integral_exp = experror*8*q0**(-2*power)*(1+8/q0)/(lower_physical*lower_series)
        integral_inverse = sum(abs(v)*q0**(1-n-power)/(n+power-1) for n,v in products)/lower_series
        error = (integral_poly+integral_exp+integral_inverse)/iv.pi
        bounds.append(upper(error))
        emit(population+'_ch'+str(ch)+'_Fourier_UV_error', {'P_absolute_error_upper':text(hi(error)),
             'integral_kernel_remainder':enc(integral_poly+integral_exp), 'integral_inverse_polynomial_residual':enc(integral_inverse)})
    emit(population+'_normalized_potential_UV_bounds', {'Phi_over_minus_GM_by_r_absolute_error_upper':text(hi(abs(A)*(2*bounds[0]+bounds[1])/3)),
         'Psi_over_minus_GM_by_r_absolute_error_upper':text(hi(abs(A)*(bounds[0]+bounds[1])/3)), 'all_positive_r':True})
emit('coverage', {'preparations':2,'channels_per_preparation':2,'finite_interval_integrals_replayed':0})
