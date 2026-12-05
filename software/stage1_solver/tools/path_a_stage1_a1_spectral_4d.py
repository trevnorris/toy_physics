#!/usr/bin/env python3
"""Physical cut-bank spectral grids, including the exact threshold limits.

This computes continuum density only. Pole distributions and subtractions
are retained as separate operands for the dispersion calculation.
"""
import argparse,json,math
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import mpmath as mp
from path_a_stage1_a1_metric_kernel import populations,sharp_massless_moments
from path_a_stage1_a1_r2_boundary import beta_weights


def main():
    p=argparse.ArgumentParser();p.add_argument('--axis',type=Path,required=True);p.add_argument('--regulator',required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();mp.mp.dps=65;axis=json.loads(a.axis.read_text());out={}
    def enc(x):return mp.nstr(x,60)
    def rat(x):x=F(x);return mp.mpf(x.numerator)/x.denominator
    def emit(k,v):out[k]=v;a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'key':k,'value':v}),flush=True)
    samples=[mp.mpf(row['Q2_over_Lambda2']) for row in axis['R1_Pop-S0_m0_axis']['rows']]
    emit('scope',{'regulator':a.regulator,'s_range':['1e-6','1e6'],'grid_points':len(samples),'working_dps':65,'definition':'rho_j(s)*h = Im(K_j(s+i0)/h)/(pi*abs(K_j(s+i0)/h)^2). Discrete massless and massive poles are separate distributions.','branch':'Exact upper cut bank, not a finite imaginary-offset prescription.'})
    @lru_cache(maxsize=None)
    def real_moments(mass2,s):
        if a.regulator=='R1':
            if mass2==0:
                vals=[mp.re(v) for v in sharp_massless_moments(mp.mpc(-s))];errors=[mp.mpf(0)]*3;method='exact massless hypergeometric expression'
            else:
                # y=sqrt(s)*v/2 removes the narrow exponential peak at large s.
                upper=mp.sqrt(s)/2;turn=mp.sqrt(max(mp.mpf(0),s/4-mass2));nodes=sorted({mp.mpf(0),upper,*[min(upper,mp.mpf(x)) for x in ['.001','.01','.1','1','2','4','8','16','32','64']],turn if 0<turn<upper else upper})
                vals=[];errors=[]
                for l in range(3):
                    def fun(y):
                        arg=s/4-mass2-y*y
                        if arg==0:return mp.mpf(0) # Integrable logarithmic endpoint; no finite neighborhood is removed.
                        return -2/mp.sqrt(s)*(2*y/mp.sqrt(s))**(2*l)*mp.ei(arg)
                    value,error=mp.quad(fun,nodes,error=True,maxdegree=10);vals.append(value);errors.append(error)
                method='rescaled real Ei quadrature, split at the integrable threshold logarithm'
            emit('moment_m2_'+enc(mass2)+'_s_'+enc(s),{'mass2':enc(mass2),'s':enc(s),'real_beta_moments':list(map(enc,vals)),'quadrature_estimates':list(map(enc,errors)),'method':method});return vals
        if mass2==0:return [(mp.log(s)-2*sum(mp.mpf(1)/(2*j+1) for j in range(l+1)))/(2*l+1) for l in range(3)]
        beta=mp.sqrt(1-4*mass2/s)
        if beta==0:return [mp.log(mass2)/(2*l+1)-mp.mpf(2)/(2*l+1)**2 for l in range(3)]
        lr=mp.log(s/mass2)-1j*mp.pi+2*mp.log((1+beta)/2)
        return [mp.re((mp.log(mass2)+beta**(2*l+1)*lr-2*sum(beta**(2*j)/(2*(l-j)+1) for j in range(l+1)))/(2*l+1)) for l in range(3)]
    for name,species in populations():
        A=mp.mpf(axis[a.regulator+'_'+name+'_axis']['A_over_hLambda2']);channels={}
        for spin,xi,mass,n in species:
            m2=F(mass)**2;_,w,r=beta_weights(spin,xi)
            if a.regulator=='R1':masses=[m2];co=[F(1)]
            elif a.regulator=='R2a':masses=[m2,F(2),F(4),F(6)];co=[F(1),-(m2-4)*(m2-6)/8,(m2-2)*(m2-6)/4,-(m2-2)*(m2-4)/8]
            else:
                order=int(a.regulator[-1]);masses=[m2+j for j in range(order+1)];co=[F((-1)**j*math.comb(order,j)) for j in range(order+1)]
            for m,c in zip(masses,co):
                entry=channels.setdefault(m,[[F(0)]*3,[F(0)]*3])
                for ch,poly in enumerate([w,r]):
                    for l in range(3):entry[ch][l]+=n*c*poly[l]
        rows=[]
        for ss in samples:
            values=[]
            for ch in range(2):
                real=imag=mp.mpf(0)
                for mass,polys in channels.items():
                    m=rat(mass);poly=polys[ch];co=list(map(rat,poly));mom=real_moments(m,ss);real+=(1 if a.regulator=='R1' else -1)*sum(c*v for c,v in zip(co,mom))
                    if mass==0:cut=rat(sum(poly[l]/F(2*l+1) for l in range(3)))
                    elif ss>4*m:
                        beta=mp.sqrt(1-4*m/ss);cut=sum(co[l]*beta**(2*l+1)/(2*l+1) for l in range(3))
                    else:cut=mp.mpf(0)
                    imag+=mp.pi*cut
                scale=1 if ch==0 else 6;kr=ss*((A/2 if ch==0 else -A)+scale*ss*real);ki=scale*ss**2*imag
                rho=ki/(mp.pi*(kr*kr+ki*ki));values.append({'K_real_over_hLambda4':enc(kr),'K_imag_over_hLambda4':enc(ki),'rho_times_hLambda4':enc(rho),'continuum_sign':int(mp.sign(ki))})
            rows.append({'s_over_Lambda2':enc(ss),'spin2':values[0],'spin0':values[1]})
        emit(name+'_raw',{'A_over_hLambda2':enc(A),'massless_simple_pole_residues_times_hLambda2':None if A==0 else {'spin2':enc(2/A),'spin0':enc(-1/A)},'thresholds':[str(4*m) for m in sorted(channels)],'rows':rows})
        emit(name+'_assessment',{'spin2_negative_grid_points':[v['s_over_Lambda2'] for v in rows if v['spin2']['continuum_sign']<0],'spin0_negative_grid_points':[v['s_over_Lambda2'] for v in rows if v['spin0']['continuum_sign']<0],'sign_scope':'Sampled continuum density; separate interval sign analysis and pole terms are required for a global positivity/dispersion claim.','dispersion_closure':'separate calculation'})


if __name__=='__main__':main()
