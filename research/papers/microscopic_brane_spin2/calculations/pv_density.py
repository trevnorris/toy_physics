"""Full PV radial density shared by this engine's algebra and quadrature."""
def density(q,m,a,power):
 z=a*q**4+q*q+m*m
 return q**4*(4*a**4*q**10+36*a**3*m*m*q**6+8*a**3*q**8-48*a*a*m**4*q*q+16*a*a*m*m*q**4-3*a*a*q**6-20*a*m**4+13*a*m*m*q*q-2*a*q**4+5*m*m)/(15*z**power)
