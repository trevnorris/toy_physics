"""High-precision comparisons at an upper-half-plane point, including the continuum."""
from path_a_stage3_a3a_common import Ledger,cases
from path_a_stage3_a3a_kernel import Model,acb,compact
out=Ledger("spots");z=acb(2,3)
for case in cases():
    m=Model(case);h=m.H(z)
    out.emit("spot",case=case,A=str(m.A),H=list(map(compact,h)),C_B=[compact((h[0]-m.A/2)/z),compact((h[1]+m.A)/(6*z))])
