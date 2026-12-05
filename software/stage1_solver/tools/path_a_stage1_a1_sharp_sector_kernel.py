"""Full sharp-kernel enclosures from two finite expansions with remainders.

This module is imported only by guarded jobs. The expansions are comparison
functions, never substituted for the full kernel without their error disks.
"""
import json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_r2_interval_census_bank import iq, lo, hi

iv = mp.iv
D = Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')

def padded(pair):
    a, b = map(F, pair)
    if a == b == 0:
        return iv.mpf(0)
    pad = F(1, 10**85) * (1 + max(abs(a), abs(b)))
    return iv.mpf([iq(a-pad).a, iq(b+pad).b])

def midpoint(z):
    return mp.mpc((lo(z.real)+hi(z.real))/2, (lo(z.imag)+hi(z.imag))/2)

class SharpSector:
    def __init__(self, population, channel, order=32):
        self.order = order
        self.base = 'R1_' + population + '_' + channel
        physical = json.loads((D / 'sharp_all_domains.json').read_text())
        adjacent = json.loads((D / 'sharp_adjacent_families.json').read_text())
        op = physical[self.base + '_operands']
        level = op['levels'][0]
        jump = adjacent[self.base + '_monodromy']
        self.mass = F(jump['mass_squared'])
        self.r = iq(self.mass)
        self.b = list(map(F, level['b']))
        self.poly = list(map(F, jump['beta_polynomial']))
        self.scale = 1 if channel == 'FW' else 6
        self.heat = iv.exp(-self.r)
        self.moments = {j: padded(level['moments']['I' + str(j)]) for j in [1, 2]}
        for j in range(3, order+4):
            self.moments[j] = (self.heat-self.r*self.moments[j-1])/j
        self.local1 = iq(F(level['D1_coefficient'])+2*self.b[2])*self.moments[1]
        self.local0 = -iq(self.b[0])*self.moments[2]

    def _reference(self, z, sheet, lib):
        cv = iq if lib is iv else lambda x: mp.mpf(x.numerator)/x.denominator
        convert = (lambda x: x) if lib is iv else midpoint
        r = cv(self.mass)
        aa = r-z/4
        root = z**cv(F(-1, 2))
        value = convert(self.local1)*z+convert(self.local0)
        for p, bp in enumerate(self.b):
            if not bp:
                continue
            n = 3-p
            nu = F(2*n+1, 2)
            term = lib.mpc(1)
            polynomial = term
            for j in range(1, self.order):
                term *= -cv(nu+j-1)/aa
                polynomial += term
            exponential = lib.sqrt(lib.pi)*root*lib.exp(-aa)*polynomial/aa
            term = -2/z
            algebraic = term*convert(self.moments[n])
            for j in range(1, self.order):
                term *= -4*cv(F(2*j-1, 2))/z
                algebraic += term*convert(self.moments[n+j])
            value += cv(bp)*z**p*(exponential+algebraic)
        if sheet:
            beta = (1-4*r/z)**cv(F(1, 2))
            value += 2*lib.j*lib.pi*sheet*self.scale*z*z*sum(
                cv(p)*beta**(2*l+1)/(2*l+1) for l, p in enumerate(self.poly))
        return value

    def reference(self, z, sheet=0, interval=False):
        return self._reference(z, sheet, iv if interval else mp)

    def remainder(self, z):
        """Uniform upper disk radius over an interval rectangle in Im z>0."""
        y = iv.mpf(lo(z.imag))
        x = iv.mpf(max(abs(lo(z.real)), abs(hi(z.real))))
        if lo(y) <= 0 or hi(x/y) > mp.mpf('.5'):
            raise ValueError('Sector remainder requires Im z>0 and |Re z|<=Im z/2')
        zmin = iv.mpf(lo(abs(z)))
        zmax = iv.mpf(hi(abs(z)))
        # Along the real algebraic s contour, |1+4t/(s z)|>=delta.
        delta = 1/iv.sqrt(1+(x/y)**2)
        aa = self.r-z/4
        amin = iv.mpf(lo(abs(aa)))
        decay = (self.r-iv.mpf(hi(z.real))/4+y/4)/iv.sqrt(2)
        if lo(decay) <= 0 or lo(amin) <= 0:
            raise ValueError('Rotated Schwinger contour lacks strict decay')
        exponential_modulus = iv.exp(iv.mpf(hi(z.real))/4-self.r)
        half_factorial = iq(F(1))
        for j in range(self.order):
            half_factorial *= iq(F(2*j+1, 2))
        total = iv.mpf(0)
        pieces = []
        for p, bp in enumerate(self.b):
            n = 3-p
            nu_factorial = iq(F(1))
            for j in range(self.order):
                nu_factorial *= iq(F(2*n+1, 2)+j)
            algebraic = 2*4**self.order*half_factorial*self.heat / (
                delta**iq(F(2*self.order+1, 2))*(n+self.order)*zmin**(self.order+1))
            exponential = iv.sqrt(iv.pi)*exponential_modulus*nu_factorial / (
                iv.sqrt(zmin)*amin**self.order*decay)
            total += iq(abs(bp))*zmax**p*(algebraic+exponential)
            pieces.append({'p': p, 'algebraic': algebraic, 'exponential': exponential})
        return total, pieces

    def enclosure(self, z, sheet=0):
        reference = self.reference(z, sheet, True)
        error, pieces = self.remainder(z)
        e = hi(error)
        return reference+iv.mpc(iv.mpf([-e, e]), iv.mpf([-e, e])), error, pieces

PROOF = {
    'identity': 'Jn(r,z)=sqrt(pi) z^(-1/2) integral_1^infinity s^(-n-1/2) exp[-(r-z/4)s] ds - (2/z) integral_1^infinity s^(-n-1) exp(-rs) integral_0^infinity exp(-t)(1+4t/(sz))^(-1/2) dt ds. The exponential s contour is rotated by pi/4; the algebraic s contour remains real.',
    'continuation': 'The split follows from the exact erfc representation of f(-sz). Establish the real-contour identity in the common convergence domain at r>0 and continue each analytic piece into the upper half plane; r=0 follows by dominated convergence of the algebraic part and analytic continuation of the exponential part.',
    'algebraic_terms': '-2 sum_(j=0..N-1) (-4)^j (1/2)_j I_(n+j)(r) / z^(j+1), with I_j=int_1^infinity s^(-j-1)exp(-rs)ds.',
    'algebraic_remainder': 'For Im z=y>0 and |Re z|<=eta*y, delta=(1+eta^2)^(-1/2), the Taylor integral remainder of (1+w)^(-1/2) is at most (1/2)_N |w|^N/[N! delta^(N+1/2)]. Its positive t and s integrals give 2*4^N*(1/2)_N*exp(-r)/[(n+N)*delta^(N+1/2)*|z|^(N+1)].',
    'exponential_terms': 'With a=r-z/4 and nu=n+1/2, N integrations by parts give sqrt(pi)z^(-1/2)exp(-a)/a * sum_(j=0..N-1)(-1)^j(nu)_j/a^j.',
    'exponential_remainder': 'The remaining integral is bounded on s=1+exp(i*pi/4)t by exp(-Re a)/Re(a exp(i*pi/4)), since |s|>=1. Thus its magnitude is at most sqrt(pi)|z|^(-1/2)(nu)_N |a|^(-N) exp(-Re a)/Re(a exp(i*pi/4)). The denominator is positive for eta<=1/2.',
    'kernel': 'K/h=local1*z+local0+sum_p b_p*z^p*J_(3-p), plus the exact adjacent-sheet monodromy. Saved exact BV coefficients and I1/I2 intervals are reused.',
    'scope': 'Upper half-plane enclosure, physical and explicitly signed adjacent sheet; lower half-plane follows by conjugation with sheet orientation reversed. These formulas do not themselves count zeros.'
}
