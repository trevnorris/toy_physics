#!/usr/bin/env python3
"""Outward complex-interval Rouche disks around independently located R2 zeros."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations
from path_a_stage1_a1_r2_boundary import BoundaryKernel
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi,eval_exact
iv=mp.iv

def midpoint(v):return (lo(v)+hi(v))/2
def upperabs(z):
 re=iq(F(str(max(abs(lo(z.real)),abs(hi(z.real))))));im=iq(F(str(max(abs(lo(z.imag)),abs(hi(z.imag))))));return hi(iv.sqrt(re*re+im*im))
def exact_lowerabs(z):
 re=iq(F(str(max(mp.mpf(0),lo(z.real),-hi(z.real)))));im=iq(F(str(max(mp.mpf(0),lo(z.imag),-hi(z.imag)))));return lo(iv.sqrt(re*re+im*im))
def lowerabs(z):
 def dist(v):return max(mp.mpf(0),lo(v),-hi(v))
 return mp.sqrt(dist(z.real)**2+dist(z.imag)**2)
def cint(z):return iv.mpc(iq(F(str(mp.re(z)))),iq(F(str(mp.im(z)))))

def main():
 p=argparse.ArgumentParser();p.add_argument('--catalog',type=Path,required=True);p.add_argument('--outer',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=110;iv.dps=100;old=json.loads(a.catalog.read_text());outer=json.loads(a.outer.read_text());reg=old['scope']['regulator'];pop=old['scope']['population'];bank=BoundaryKernel(reg,dict(populations())[pop]);A=eval_exact(outer[reg+'_'+pop+'_FW_physical']['A_over_hLambda2']);out={}
 def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
 def bounds(z):return {'real':[mp.nstr(lo(z.real),90),mp.nstr(hi(z.real),90)],'imag':[mp.nstr(lo(z.imag),90),mp.nstr(hi(z.imag),90)]}
 def evaluate(z,ch,crossed,center):
  curv=iv.mpc(0);prime=iv.mpc(0)
  for mass,polys in bank.channels.items():
   poly=polys[ch]
   if not any(poly):continue
   if mass==0:
    b=sum(poly[l]/F(2*l+1) for l in range(3));const=sum(2*poly[l]*sum(F(1,2*j+1) for j in range(l+1))/F(2*l+1) for l in range(3));curv+=iq(const)
    if b:curv-=iq(b)*iv.log(-z);prime-=iq(b)/z
    beta=iv.mpc(1);dbeta=iv.mpc(0)
   else:
    lam=iq(mass)
    if abs(mp.im(center))<mp.mpf('1e-50') and 0<mp.re(center)<4*mp.mpf(mass.numerator)/mass.denominator:
     beta=iv.j*(4*lam/z-1)**iq(F(1,2));lr=iv.log(z/lam)-iv.j*iv.pi+2*iv.log((1+beta)/2)
    else:
     beta=(1-4*lam/z)**iq(F(1,2));lr=iv.log(-z/lam)+2*iv.log((1+beta)/2)
    dbeta=2*lam/(z*z*beta);J=[(iv.log(lam)+beta**(2*l+1)*lr-2*sum(beta**(2*j)/(2*(l-j)+1) for j in range(l+1)))/(2*l+1) for l in range(3)];L=[-2*lr/(z*beta)]
    for n in range(1,4):L.append(beta*beta*L[-1]+4/(z*(2*n-1)))
    JP=[-(L[l]-L[l+1])/4 for l in range(3)];curv-=sum(iq(poly[l])*J[l] for l in range(3));prime-=sum(iq(poly[l])*JP[l] for l in range(3))
   if crossed is not None and mass<=crossed:
    curv+=2*iv.j*iv.pi*sum(iq(poly[l])*beta**(2*l+1)/(2*l+1) for l in range(3));prime+=2*iv.j*iv.pi*sum(iq(poly[l])*beta**(2*l)*dbeta for l in range(3))
  eh=A/2 if ch==0 else -A;scale=1 if ch==0 else 6
  return z*(eh+scale*z*curv),eh+2*scale*z*curv+scale*z*z*prime
 emit('scope',{'catalog':str(a.catalog),'interval_dps':100,'method':'A complex rectangle encloses the disk. With b the point derivative midpoint, |K(z0)|+r sup_disk |Kprime-b| < r |b| gives one zero by Rouche. Values and margins are emitted before assessment.','real_bank_poles':'Already isolated by the saved boundary-gap monotonicity and Rouche disks; they are not replayed here.'})
 failed=[]
 for key,row in old.items():
  if not key.endswith('_catalog'):continue
  ch=0 if '_FW_' in key else 1;crossed=None if '_physical_catalog' in key else F(key.split('_across_through_m2_')[1].split('_catalog')[0])
  for i,root in enumerate(row['root_records']):
   if root.get('location')=='isolated real bank pole':emit(key+'_root'+str(i),{'reuse':'The separate census has an existing analytic-bank isolation certificate.','coordinate':root['z_over_Lambda2']});continue
   z=mp.mpc(root['z_over_Lambda2']['real'],root['z_over_Lambda2']['imag']);point=cint(z);value,dp=evaluate(point,ch,crossed,z);b=mp.mpc(midpoint(dp.real),midpoint(dp.imag));radius_q=F(1+max(int(mp.ceil(abs(z.real))),int(mp.ceil(abs(z.imag)))),10**24);rr=iq(radius_q);radius=mp.mpf(radius_q.numerator)/radius_q.denominator;offset=iv.mpf([(-rr).a,rr.b]);box=iv.mpc(point.real+offset,point.imag+offset);_,derivatives=evaluate(box,ch,crossed,z);variation=upperabs(derivatives-cint(b));residual=upperabs(value);leading=lo(iq(F(str(exact_lowerabs(cint(b)))))*rr);remainder=hi(iq(F(str(residual)))+rr*iq(F(str(variation))));margin=lo(iq(F(str(leading)))-iq(F(str(remainder))));record={'coordinate':root['z_over_Lambda2'],'radius_exact':str(radius_q),'radius':mp.nstr(radius,90),'kernel_interval_at_center':bounds(value),'derivative_interval_at_center':bounds(dp),'derivative_interval_on_square':bounds(derivatives),'residue_interval_times_hLambda2':bounds(1/derivatives),'linear_term_lower':mp.nstr(leading,90),'remainder_upper':mp.nstr(remainder,90),'margin':mp.nstr(margin,90)};emit(key+'_root'+str(i),record);valid=bool(mp.isfinite(margin) and margin>0);emit(key+'_root'+str(i)+'_assessment',{'one_zero_in_disk':valid})
   if not valid:failed.append(key+'_root'+str(i))
 emit('coverage',{'uncertified':failed,'all_reported_disks_certified':not failed,'count_completeness':'Requires the separate global count and alias/reconciliation records; a local disk alone is never a global census.'})

if __name__=='__main__':main()
