"""Five-angle Wilson heat-kernel cross-check and explicit homogeneous matching flags."""
import csv
import gzip
import itertools
import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import ive,jv

data=Path("research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data")
def separated(t,m,terms):
    n=np.arange(terms)
    coeff=ive(n,t/2)*np.where(n==0,1.,2.)*(-1.)**n
    def moment(s): return float(coeff @ jv(2*n,s))
    val=quad(lambda s:math.exp(-s*s/(4*t))*math.cos((5+m)*s)*moment(s)**5,
             0,np.inf,epsabs=2e-14,epsrel=2e-12,limit=250)[0]
    return val/math.sqrt(np.pi*t)
def direct(t,m,n):
    grid=np.cos((np.arange(n)+.5)*np.pi/n)
    axes=np.ix_(*([grid]*5))
    b=m+sum(1-c for c in axes); ss=sum(1-c*c for c in axes)
    return float(np.mean(np.exp(-t*(ss+b*b))))
def main():
    rows=[]
    for t,m in itertools.product([.125,.5,1.],[-.2,-.1,.1,.2]):
        rows.append(dict(t=t,m=m,bessel12=separated(t,m,12),bessel18=separated(t,m,18),
                         cube8=direct(t,m,8),cube12=direct(t,m,12)))
    (data/"five_angle_heat.json").write_text(json.dumps(rows,indent=2)+"\n")
    fields=["screen_row","epsilon_target","kappa2_target","kappa2_untuned","tachyon_or_marginal",
            "first_bare","half_bare","bare_first_positive","epsilon_bare","matched_height_residual","matched_curvature_residual"]
    count=0; unstable={};negative={}; peak=0
    with (data/"homogeneous_screen.csv").open() as src, gzip.open(data/"matched_conditions.csv.gz","wt") as dest:
        writer=csv.writer(dest);writer.writerow(fields)
        for index,row in enumerate(csv.DictReader(src),1):
            de=float(row["delta_epsilon"]);dk=float(row["delta_kappa2"]);sector=row["sector"]
            for e in [1e-6,1e-4,.01,.1,.5,3.5,3.9,4.5]:
                k=1+e/4
                b=e-de; a=k-dk-b/4
                err1=b+de-e;err2=a+b/4+dk-k
                writer.writerow([index,e,k,k+dk,k+dk<=0,a,b,a>0,b/a if a!=0 else "",err1,err2])
                count+=1;unstable[sector]=unstable.get(sector,0)+int(k+dk<=0)
                negative[sector]=negative.get(sector,0)+int(a<=0)
                peak=max(peak,abs(err1),abs(err2))
    stats=dict(rows=count,untuned_nonpositive_curvature=unstable,matched_nonpositive_first_amplitude=negative,
               max_absolute_roundoff_residual=peak,
               max_heat_difference=max(abs(r["bessel18"]-r["cube12"]) for r in rows),
               max_bessel_refinement=max(abs(r["bessel18"]-r["bessel12"]) for r in rows),
               max_tensor_refinement=max(abs(r["cube8"]-r["cube12"]) for r in rows))
    (data/"matching_summary.json").write_text(json.dumps(stats,indent=2)+"\n"); print(stats)
if __name__=="__main__": main()
