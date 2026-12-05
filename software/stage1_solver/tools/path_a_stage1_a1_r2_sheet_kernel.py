"""Threshold-exact adjacent-sheet evaluator independent of float/string mass identities."""
import mpmath as mp
from path_a_stage1_a1_metric_kernel import MetricKernel
from path_a_stage1_a1_r2_boundary import BoundaryKernel,mpfraction
class SheetKernel:
 def __init__(self,reg,species):self.physical=MetricKernel(reg,species);self.bank=BoundaryKernel(reg,species)
 def K(self,z,crossed=None):
  z=mp.mpc(z);values=list(self.physical.lorentzian(z))
  if crossed is None:return values
  for mass,polys in self.bank.channels.items():
   if mass>crossed:continue
   beta=mp.sqrt(1-4*mpfraction(mass)/z)
   for ch in range(2):values[ch]+=2j*mp.pi*(1 if ch==0 else 6)*z*z*sum(mpfraction(v)*beta**(2*l+1)/(2*l+1) for l,v in enumerate(polys[ch]))
  return values
