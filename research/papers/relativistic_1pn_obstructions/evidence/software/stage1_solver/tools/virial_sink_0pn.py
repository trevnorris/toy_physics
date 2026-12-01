"""High-precision conditional virial families and two-sphere source shielding.
All varying radii, support strengths, speeds and conductances remain live.
No production state, no radius-three sample, no target-answer guards.
"""
import argparse,json
from pathlib import Path
import mpmath as mp
import sympy as sp
mp.mp.dps=45
rho=mp.mpf(1);delta=mp.mpf('.02');a=2*mp.pi*rho*delta**2

def root_log(fun):
    lo=mp.mpf(-45);hi=mp.mpf(45)
    for _ in range(170):
        mid=(lo+hi)/2
        if fun(mp.exp(mid))>0:hi=mid
        else:lo=mid
    return mp.exp((lo+hi)/2)

def flow(R,H=0):return a*R**3/(R*R+3*H*H)
def flowprime(R,H=0):return a*R*R*(R*R+9*H*H)/(R*R+3*H*H)**2
def required_B(R,S,L,H):return R*R*(flowprime(R,H)+2*S*R+L)
def state(R,B,S=0,L=0,H=0,cs=1,cg=1,cw=1):
    ef=flow(R,H);ew=S*R*R+L*R;ei=B/R;mass=ef/cs**2+ei/cg**2+ew/cw**2;D=2*ef/delta
    return dict(R=R,B=B,E_flow=ef,E_wall=ew,E_int=ei,E_total=ef+ew+ei,M=mass,D=D,C=D,D_over_M=D/mass,C_over_M=D/mass,C_over_D=mp.mpf(1),eta_wall=ew/ef,kappa=(ef+ew+ei)/ef,cs=cs,cgamma=cg,cw=cw,H=H,S_area=S,S_len=L,equilibrium_residual=flowprime(R,H)+2*S*R+L-B/R**2,G_eff=(D/mass)**2/(4*mp.pi*rho),compactness=(D/mass)**2*2*mass/(4*mp.pi*rho*cg**2*R))

def capacitance_images(R1,R2,d,terms=90):
    # Normalize potential to one; each image cancels the other sphere's incident potential.
    total=R1+R2;last=mp.mpf(0)
    for seed in (0,1):
        owner=seed;x=mp.mpf(0) if seed==0 else d;q=R1 if seed==0 else R2
        for j in range(terms):
            other=1-owner;center=mp.mpf(0) if other==0 else d;R=R1 if other==0 else R2
            distance=abs(x-center);q=-R*q/distance;x=center+R*R*(x-center)/distance**2;owner=other;total+=q;last=max(last,abs(q)) if j==terms-1 else last
    return total,last

def equal_series(R,d):
    alpha=mp.acosh(d/(2*R))
    return 2*R*mp.sinh(alpha)*mp.fsum([(-1)**(j+1)/mp.sinh(j*alpha) for j in range(1,91)])

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();rows=[]
    def serial(x):
        if isinstance(x,mp.mpf):return {'decimal':mp.nstr(x,44),'float':float(x)}
        if isinstance(x,dict):return {k:serial(v) for k,v in x.items()}
        if isinstance(x,(list,tuple)):return [serial(v) for v in x]
        return x
    def emit(**r):r=serial(r);rows.append(r);print(json.dumps(r),flush=True)
    R,A,S,L,B,cs,cg,cw,rh,de,c=sp.symbols('R A S L B c_s c_gamma c_w rho Delta c',positive=True)
    Est=A*R+S*R**2+L*R+B/R;Bs=sp.solve(sp.diff(Est,R),B)[0];Ms=(A*R/cs**2+(B/R)/cg**2+(S*R**2+L*R)/cw**2).subs(B,Bs)
    ratio=sp.factor((2*A*R/de)/Ms);emit(test='symbolic',equilibrium_B=str(Bs),mass=str(sp.factor(Ms)),D_over_M=str(ratio),linear_radius_derivative=str(sp.simplify(sp.diff(ratio.subs(S,0),R))),common_speed_area_ratio=str(sp.factor(ratio.subs({cs:c,cg:c,cw:c}))),baseline_B_ratio_1836=1836**2,baseline_six_decade_mass_ratio='1000; a 2000 ratio requires B ratio 4000000')
    # Six decades in B, with no output at radius three; separate exact target mass-ratio comparisons below.
    for eta in (mp.mpf(0),mp.mpf('.1'),mp.mpf(1)):
        S=mp.mpf(0);L=eta*a;H=mp.mpf(0);B0=required_B(mp.mpf(1),S,L,H)
        for j in range(61):
            B=B0*mp.power(10,mp.mpf(j)/10);R=root_log(lambda R:required_B(R,S,L,H)-B)
            emit(test='six_decade_family',eta_len=eta,B_over_B0=B/B0,**state(R,B,S,L,H))
    cases=[]
    for kind in ('area','linear'):
        for eta in ('0','.000001','.0001','.01','.1','1','10'):
            cases.append((kind,mp.mpf(eta)*a if kind=='area' else mp.mpf(0),mp.mpf(eta)*a if kind=='linear' else mp.mpf(0),mp.mpf(0),mp.mpf(1),mp.mpf(1),mp.mpf(1)))
    for H in ('.01','.1','1','10','100'):cases.append(('conduit',mp.mpf(0),mp.mpf(0),mp.mpf(H),mp.mpf(1),mp.mpf(1),mp.mpf(1)))
    for cs0 in ('.25','.5','1','2','4'):
        for kind,area in (('speed_linear','0'),('speed_area','.01')):cases.append((kind,mp.mpf(area)*a,mp.mpf(0),mp.mpf(0),mp.mpf(cs0),mp.mpf(1),mp.mpf(1)))
    for cw0 in ('.5','2'):cases.append(('wall_speed_area',mp.mpf('.01')*a,mp.mpf(0),mp.mpf(0),mp.mpf(1),mp.mpf(1),mp.mpf(cw0)))
    for kind,S,L,H,cs0,cg0,cw0 in cases:
        B1=required_B(mp.mpf(1),S,L,H);first=state(mp.mpf(1),B1,S,L,H,cs0,cg0,cw0)
        for factor in (100,1836):
            R2=root_log(lambda R:state(R,required_B(R,S,L,H),S,L,H,cs0,cg0,cw0)['M']-factor*first['M']);last=state(R2,required_B(R2,S,L,H),S,L,H,cs0,cg0,cw0)
            x=first['D_over_M'];y=last['D_over_M']
            emit(test='sensitivity',kind=kind,target_mass_ratio=factor,first=first,last=last,mass_ratio=last['M']/first['M'],B_ratio=last['B']/first['B'],signed_fractional_shift=y/x-1,eotvos=2*abs(y-x)/(x+y))
    # Extra baseline state reaches the requested approximate 2000 mass span beyond six B decades.
    emit(test='extended_mass_span',**state(mp.mpf(2000),a*2000**2))
    B=a;iso=state(mp.mpf(1),B);Eiso=2*iso['E_total'];Diso=2*iso['D']
    for dd in (8,12,20,40,80,160):
        d=mp.mpf(dd)
        def ep(r1,r2):
            cap,_=capacitance_images(r1,r2,d)
            return a*cap+B/r1+B/r2
        # Symmetric stationary branch, checked in both independent radius directions.
        fun=lambda rr:mp.diff(lambda x:ep(x,x),rr)
        relaxed=mp.findroot(fun,(mp.mpf(1),mp.mpf('1.2')))
        for prep,R0 in (('held',mp.mpf(1)),('relaxed',relaxed)):
            cap,tail=capacitance_images(R0,R0,d);eq=equal_series(R0,d);D=4*mp.pi*rho*delta*cap;ef=.5*delta*D;ei=2*B/R0;E=ef+ei;U=E-Eiso
            H11=mp.diff(lambda x:ep(x,R0),R0,2);H12=mp.diff(lambda x:mp.diff(lambda y:ep(x,y),R0),R0)
            emit(test='pair',preparation=prep,d=d,R=R0,R_over_d=R0/d,capacity_length=cap,image_tail=tail,series_difference=cap-eq,D_pair=D,intake_fraction=D/Diso-1,E_flow_pair=ef,flow_energy_change=ef-2*iso['E_flow'],fixed_potential_legendre_pair=ef-delta*D,legendre_change=-(ef-2*iso['E_flow']),delta_phi_times_delta_D=delta*(D-Diso),E_internal_pair=ei,E_total_pair=E,U_bind=U,binding_mass_fraction=U/(2*iso['M']),newtonian_mass_fraction=-iso['G_eff']*iso['M']/(2*d),source_minus_binding_fraction=(D/Diso-1)-U/(2*iso['M']),radial_gradient=mp.diff(lambda x:ep(x,R0),R0),hessian_symmetric=H11+H12,hessian_antisymmetric=H11-H12,force_d= -mp.diff(lambda sep:a*capacitance_images(R0,R0,sep)[0]+2*B/R0,d),mass_convention='cs=cgamma=cw=c_reference=1; virial rest-energy ansatz')
    emit(test='ensemble_scope',isolated_positive_flow_energy_gradient=a-B,isolated_legendre_plus_internal_gradient=-a-B,positive_flow_branch='minimize E_flow+B/R as requested',alternative='E_flow-Delta*D+B/R has no finite stationary radius for D proportional R, S_area=S_len=0; dynamics must identify the correct source/reservoir functional')
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'rho':str(rho),'delta':str(delta),'precision_digits':mp.mp.dps,'rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
