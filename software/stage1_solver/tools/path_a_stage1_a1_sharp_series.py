"""Sharp-cutoff analytic continuation with a bounded entire-function series.

The logarithmic part carries all branch monodromy. No complex E1 quadrature
or finite imaginary-offset replacement of a cut bank is used.
Import only from a guarded scientific job.
"""
import math
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_r2_boundary import beta_weights
from path_a_stage1_a1_r2_interval_census_bank import iq, lo, hi

iv = mp.iv


def mid(x):
    return (lo(x) + hi(x)) / 2


def upper_abs(z):
    return hi(abs(z))


class SharpSeries:
    def __init__(self, species, order=320):
        self.order = order
        self.mass = F(species[0][2]) ** 2
        self.poly = [[F(0)] * 3 for _ in range(2)]
        a = F(0)
        for spin, xi, mass, count in species:
            if F(mass) ** 2 != self.mass:
                raise ValueError('This evaluator requires a common physical mass.')
            aa, w, r = beta_weights(spin, xi)
            a += count * aa
            for ch, p in enumerate([w, r]):
                self.poly[ch] = [x + count * y for x, y in zip(self.poly[ch], p)]
        r = iq(self.mass)
        # Alternating Taylor series, r<=1/4 for every required R1 preparation.
        if self.mass > F(1, 4):
            raise ValueError('Mass exceeds the alternating-series range.')
        c0 = -iv.euler
        if self.mass:
            c0 -= sum((-r) ** j / (j * math.factorial(j)) for j in range(1, 81))
            err = hi(r ** 81 / (81 * math.factorial(81)))
            c0 += iv.mpf([-err, err])
            e1 = c0 - iv.log(r)
            I1 = iv.exp(-r) - r * e1
        else:
            I1 = iv.mpf(1)
        self.A = iq(a) * I1
        self.constants = [sum(iq(p[l]) * c0 / (2*l+1) for l in range(3)) for p in self.poly]
        self.coeff = [[], []]
        moment = [F(1, 2*l+1) for l in range(3)]
        for n in range(1, order + 1):
            moment = [x * F(n, 2 * (2*l+2*n+1)) for l, x in enumerate(moment)]
            if self.mass:
                h = sum((-r)**j / (math.factorial(j)*(n+j)) for j in range(81))
                error = hi(r**81 / (math.factorial(81)*(n+81)))
                h += iv.mpf([-error, error])
            else:
                h = iq(F(1, n))
            for ch in range(2):
                self.coeff[ch].append(-h * iq(sum(x*y for x, y in zip(self.poly[ch], moment))) / math.factorial(n))
        self.mpA = mid(self.A)
        self.mpconstants = list(map(mid, self.constants))
        self.mpcoeff = [[mid(c) for c in row] for row in self.coeff]

    def logarithmic(self, z, ch, adjacent=0, interval=False):
        lib = iv if interval else mp
        cv = iq if interval else lambda v: mp.mpf(v.numerator)/v.denominator
        p = list(map(cv, self.poly[ch]))
        if self.mass == 0:
            beta = lib.mpc(1)
            value = -sum(p[l] * (lib.log(-z) - 2*sum(cv(F(1, 2*j+1)) for j in range(l+1))) / (2*l+1) for l in range(3))
        else:
            r = cv(self.mass)
            beta = (1-4*r/z)**cv(F(1, 2))
            lr = lib.log(-z/r) + 2*lib.log((1+beta)/2)
            value = -sum(p[l]*(lib.log(r)+beta**(2*l+1)*lr-2*sum(beta**(2*j)/(2*(l-j)+1) for j in range(l+1)))/(2*l+1) for l in range(3))
        if adjacent:
            value += adjacent*2j*lib.pi*sum(p[l]*beta**(2*l+1)/(2*l+1) for l in range(3))
        return value

    def curvature(self, z, ch, adjacent=0, interval=False):
        coefficients = self.coeff[ch] if interval else self.mpcoeff[ch]
        value = coefficients[-1]
        for c in reversed(coefficients[:-1]):
            value = c + z*value
        value = (self.constants[ch] if interval else self.mpconstants[ch]) + z*value
        value += self.logarithmic(z, ch, adjacent, interval)
        if interval:
            radius = abs(z)/4
            ratio = radius/(self.order+2)
            if hi(ratio) >= 1:
                raise ValueError('Entire-series geometric remainder not applicable.')
            norm = iq(sum(abs(self.poly[ch][l])/F(2*l+1) for l in range(3)))
            error = hi(norm*radius**(self.order+1)/((self.order+1)*math.factorial(self.order+1)*(1-ratio)))
            value += iv.mpc(iv.mpf([-error,error]),iv.mpf([-error,error]))
        return value

    def H(self, z, ch, adjacent=0, interval=False):
        a = self.A if interval else self.mpA
        return (a/2 if ch == 0 else -a)+(1 if ch == 0 else 6)*z*self.curvature(z,ch,adjacent,interval)

    def K(self,z,ch,adjacent=0):
        return z*self.H(z,ch,adjacent)
