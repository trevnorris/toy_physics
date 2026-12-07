"""Bennett neighboring-surface free energies with forward/reverse and sampling spreads."""
import math
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from m1c_common import DATA,ensembles
from m1c_static import stat,write_csv
def main():
    steps=[];rows=[]
    for c in ensembles():
        if c["kind"]!="static" or c["winding"] or c["lo"]==c["hi"]==1.27:continue
        l=c["lt"];name=c["name"]
        series=[np.fromfile(DATA/"exterior"/f"{name}-{rev}.bin").reshape(-1,2) for rev in (0,1)]
        gauges=[];errors=[];forwards=[];reverses=[]
        for j in range(3*l):
            up,down=[r[r[:,0]==j,1] for r in series]
            if len(up)!=72 or len(down)!=72:raise RuntimeError("missing source step")
            def eq(x):return expit(up+x).mean()-expit(down-x).mean()
            d=brentq(eq,-12,12);a,b=expit(up+d),expit(down-d)
            der=np.mean(a*(1-a)+b*(1-b))
            e=math.hypot(stat(a)["se"],stat(b)["se"])/der
            fw=-np.log(np.exp(up).mean());rv=np.log(np.exp(down).mean())
            gauges.append(d);errors.append(e);forwards.append(fw);reverses.append(rv)
            steps.append(dict(name=name,area=j,increment=d,se=e,forward=fw,reverse=rv))
        for r in (1,2,3):
            ind=slice((r-1)*l,r*l)
            rows.append(dict(name=name,R=r,H=c["h"],L=c["ls"],Lt=l,Lw=c["lw"],beta=c["hi"],
                 V=sum(gauges[:r*l])/l,V_se_bound=sum(errors[:r*l])/l,
                 slope=float(np.mean(gauges[ind])),slope_se_bound=float(np.mean(errors[ind])),
                 direction_spread=float(abs(np.mean(forwards[ind])-np.mean(reverses[ind]))),
                 layer_step_scatter=float(np.std(gauges[ind],ddof=1)/np.sqrt(l))))
    write_csv(DATA/"exterior_steps.csv",steps);write_csv(DATA/"exterior_potential.csv",rows)
if __name__=="__main__":main()
