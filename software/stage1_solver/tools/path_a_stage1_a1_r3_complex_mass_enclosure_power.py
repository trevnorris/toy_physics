"""Complex continuum mass uncertainty after exact beta integration.

The Schwinger square is reduced to its triangular one-dimensional measure.
Finite-mode derivatives are combined before absolute values. Original
infinite-tail uncertainty remains explicit and is never discarded.
"""
from fractions import Fraction as F
import mpmath as mp
from path_a_stage1_a1_r2_interval_census_bank import iq,lo,hi
iv=mp.iv
def upper(v):return iv.mpf(hi(v))
def derivative(R,q,ell,poly,scale):
    delta=4*R/q;v=1+delta;sv=v**iq(F(1,2))
    A=iv.ln(1+sv)-iv.ln(delta)/2
    d0=(2-4*delta)/v**2+6*delta*A/v**iq(F(5,2))
    dJ0=-2/v-2*delta*A/v**iq(F(3,2))
    dJ2=2*delta*A/sv-2
    p0,p2,p4=map(iq,poly)
    return -iq(ell)*q/R**2+scale*(2*p0*d0+2*p2*dJ0+6*p4*dJ2)/R

def full_H_uncertainty(model,z,parts=64,details=False):
    q=-z;poly=model.pplus;ap=model.ap;ch=model.ch
    scale=1 if ch==0 else -6
    ell=ap/2-2*sum(poly) if ch==0 else ap+12*sum(poly)
    norm=sum(abs(p)/F(2*l+1) for l,p in enumerate(poly));Q=upper(abs(q));E=iv.mpf(0);rows=[]
    for j,(lam,mid) in enumerate(zip(model.intervals,model.mid),1):
        displacement=upper(abs(lam-mid));minimum=iv.mpf(lo(lam))+iq(model.mass)
        if lo(minimum)>2*hi(Q):
            linear=abs(iq(ap))*Q/(2 if ch==0 else 1)/minimum**2
            curv=abs(scale)*Q**2*2*iq(norm)/(minimum-Q/4)**3
            bound=upper(linear+curv);method='positive distant-mode denominator bound'
        else:
            bound=iv.mpf(0)
            for section in [0,1]:
                for k in range(parts):
                    left=F(section)+F(k,parts);right=left+F(1,parts)
                    ss=iv.mpf([iq(left).a,iq(right).b]);R=lam+iq(model.mass)+ss
                    measure=(right*right-left*left)/2 if section==0 else 2*(right-left)-(right*right-left*left)/2
                    value=derivative(R,q,ell,poly,scale)
                    bound+=iq(measure)*upper(abs(value))
            bound=upper(bound);method='exact micro derivative, interval triangular-square integral'
        contribution=upper(displacement*bound);E+=contribution
        if details:rows.append({'mode':j,'derivative_bound':bound,'mass_displacement':displacement,'contribution_to_K_error':contribution,'method':method})
    finite=upper(E/iv.mpf(lo(abs(z))))
    tailA=upper(abs(iq(ap)*(model.tail_I1-model.tail_I1mid)))/(2 if ch==0 else 1)
    tailC=upper(model.scale*abs(z)*model.tail_uncertainty(z))
    return upper(finite+tailA+tailC),{'finite_H_error':finite,'tail_A_error':tailA,'tail_curvature_H_error':tailC,'local_coefficient':ell,'Euclidean_scale':scale,'mode_bounds':rows}
