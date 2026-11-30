"""Independent local check: impedance roots and dispersion-energy derivative.

Does not import the experiment or original guided-mode implementation.
The supplied preparation is a symmetric lossless angular slab with two welded
sliding-reference half-spaces, C=2, rho_core=rho_bulk=4, I_ref=8192.
One nodeless even-depth polarization; fixed-frequency width sensitivity.
"""
import json
import argparse
from pathlib import Path
import mpmath as mp
mp.mp.dps=45
C=mp.mpf(2); rho=mp.mpf(4); I=mp.mpf(8192)
w0=mp.sqrt(C/I)
def modulus(w):return -C*I*w*w/(C-I*w*w)
def impedance(k,w,h):
    p=mp.sqrt(rho*w*w/C-k*k)
    b=mp.sqrt(k*k-rho*w*w/modulus(w))
    return mp.re(C*p*mp.tan(p*h/2)-modulus(w)*b)
def solve(w,h):
    ks=w*mp.sqrt(rho/C); m=modulus(w)
    if m>0:
        lo=max(w*mp.sqrt(rho/m),mp.sqrt(max(mp.mpf(0),ks*ks-(mp.pi/h)**2)))
        hi=ks
    else:
        lo=ks;hi=2*ks
        while impedance(lo,w,h)*impedance(hi,w,h)>0:hi*=2
    fl=impedance(lo,w,h)
    for _ in range(180):
        mid=(lo+hi)/2;fm=impedance(mid,w,h)
        if fl*fm<=0:hi=mid
        else:lo=mid;fl=fm
    return (lo+hi)/2
rows=[]
for h,ratio in [(40,'.12'),(80,'.12'),(160,'.12'),(80,'.6'),(80,'1.6'),(80,'2.5')]:
    h=mp.mpf(h);w=mp.mpf(ratio)*w0;k=solve(w,h)
    fk=mp.diff(lambda v:impedance(v,w,h),k)
    fw=mp.diff(lambda v:impedance(k,v,h),w)
    fh=mp.diff(lambda v:impedance(k,w,v),h)
    phase=w/k;group=-fk/fw;sensitivity=h*fh/(k*fk)
    p=mp.sqrt(rho*w*w/C-k*k);b=mp.sqrt(k*k-rho*w*w/modulus(w))
    core=2*mp.quad(lambda z:abs(mp.cos(p*z))**2,[0,h/2])
    coregrad=2*mp.quad(lambda z:abs(p*mp.sin(p*z))**2,[0,h/2])
    tail=abs(mp.cos(p*h/2))**2/b
    m=modulus(w);storage=m-w*mp.diff(modulus,w)
    energy=(rho*w*w*(core+tail)+C*(k*k*core+coregrad)+storage*(k*k+b*b)*tail)/4
    power=w*k*(C*core+m*tail)/2
    row=dict(width=float(h),frequency_ratio=float(ratio),k=float(k),phase_speed=float(phase),
        group_speed=float(group),dlog_phase_speed_dlog_width=float(sensitivity),
        dispersion_storage_speed=float(power/energy),energy_difference=float(power/energy-group),
        impedance_residual=float(impedance(k,w,h)))
    rows.append(row);print(json.dumps(row,sort_keys=True),flush=True)
    assert abs(power/energy-group)<mp.mpf('1e-30')
    assert abs(impedance(k,w,h))<mp.mpf('1e-35')
ap=argparse.ArgumentParser();ap.add_argument('--output',required=True,type=Path);args=ap.parse_args()
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(rows,indent=2)+'\n')
