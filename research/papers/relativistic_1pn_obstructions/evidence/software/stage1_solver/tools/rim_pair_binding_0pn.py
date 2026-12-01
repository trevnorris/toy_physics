"""Live two-radius rim-energy pair test. Substrate-time model, no production state.
Explicit input/output; emit raw results before numerical or geometry guards.
No physics target determines successful completion.
"""
import argparse,json
from pathlib import Path
import mpmath as mp
import sympy as s
from virial_sink_0pn import capacitance_images,equal_series

def symbolic(emit):
    x,z,h,mu=s.symbols('x z h mu',positive=True)
    sig,alpha,cs,cg,cw,c,rho,delta=s.symbols('sigma alpha c_s c_gamma c_w c rho Delta',positive=True)
    # Independent formal image expansion: distance signs fixed by disjoint spheres.
    def image_series(r1,r2,t,order):
        total=r1+r2
        for seed in (0,1):
            owner=seed;pos=s.Integer(0) if seed==0 else 1/t;q=r1 if seed==0 else r2
            for _ in range(order+1):
                other=1-owner;center=s.Integer(0) if other==0 else 1/t;R=r1 if other==0 else r2
                distance=pos if other==0 else center-pos
                q=s.series(-R*q/distance,t,0,order+1).removeO()
                pos=s.series(center+R**2*(pos-center)/distance**2,t,0,order+1).removeO()
                total+=q;owner=other
        return s.factor(s.series(total,t,0,order+1).removeO())
    f=s.expand(image_series(s.Integer(1),s.Integer(1),x,4)/2)
    r=s.symbols('r',positive=True);radius=s.Integer(1)
    force=f.subs(x,r*x)+r*x*s.diff(f,x).subs(x,r*x)-1+(1-1/r**2)/h
    for n in range(1,5):
        b=s.symbols('b'+str(n));trial=radius+b*x**n
        term=s.series(force.subs(r,trial),x,0,n+1).removeO().expand().coeff(x,n)
        radius=trial.subs(b,s.solve(term,b)[0])
    expand=lambda e:s.factor(s.series(e,x,0,5).removeO())
    intake=expand(radius*f.subs(x,radius*x)-1)
    bnum=expand(radius*f.subs(x,radius*x)+(1/h-1)*radius+1/(h*radius)-2/h)
    residual=expand(intake-bnum/mu);matched=expand(intake-bnum*(1-h))
    m=alpha/cs**2+(1+sig)/cg**2+sig/cw**2
    A=c**2*(1/cg**2+1/cw**2);B=c**2*(alpha/cs**2+1/cg**2)-1
    positive=(-B+s.sqrt(B*B+4*A))/(2*A)
    emit(test='symbolic_definitions',h='1/(1+sigma)',m=str(m),mu=str(c*c*m),D_over_M=str(2/(delta*m)),C_over_M='D/M only under the supplied C/D=1 recoil law',G_eff=str(1/(s.pi*rho*delta**2*m**2)),compactness='4/mu',reference_c='Independent comparison speed c, not silently identified with c_s or c_gamma')
    emit(test='equal_expansion',capacity_per_2R=str(f),radius_shift=str(s.expand(radius-1)),intake_fraction=str(intake),binding_mass_fraction=str(bnum/mu),newtonian_fraction='-x/mu',intake_minus_binding=str(residual),matched_residual=str(matched),matched_residual_coefficients={str(j):str(s.factor(s.expand(matched).coeff(x,j))) for j in range(1,5)},through_power=4,remainder='O(x^5)')
    emit(test='matching_condition',equation='c^2*sigma*(alpha/c_s^2+(1+sigma)/c_gamma^2+sigma/c_w^2)=1+sigma',polynomial=str(s.expand(A*sig**2+B*sig-1)),positive_sigma=str(positive),status='Matched O(x) condition; not a prediction of lattice physics')
    for coeff in (s.Integer(1),s.Rational(2,3)):
        root=s.simplify(positive.subs({alpha:coeff,cs:1,cg:1,cw:1,c:1}));hh=s.simplify(1/(1+root));mm=s.simplify(m.subs({alpha:coeff,sig:root,cs:1,cg:1,cw:1}))
        emit(test='matched_equal_speed',alpha=str(coeff),sigma_exact=str(root),sigma_decimal=str(s.N(root,45)),mu_exact=str(mm),compactness_exact=str(s.simplify(4/mm)),compactness_decimal=str(s.N(4/mm,45)),radius_shift=str(s.simplify((radius-1).subs(h,hh))),intake_fraction=str(s.simplify(intake.subs(h,hh))),binding_mass_fraction=str(s.simplify((bnum/mu).subs({h:hh,mu:mm}))),residual_coefficients={str(j):str(s.simplify(s.expand(matched).coeff(x,j).subs(h,hh))) for j in range(1,5)},G_denominator_mu_squared=str(s.simplify(mm**2)))
    p,q,r1,r2=s.symbols('p q r1 r2',positive=True)
    cap=image_series(r1,r2,z,2)
    energy=cap+(1/h-1)*(r1+r2)+(p*p/r1+q*q/r2)/h
    u1,u2,v1,v2=s.symbols('u1 u2 v1 v2')
    ans={r1:p+u1*z+v1*z*z,r2:q+u2*z+v2*z*z}
    grad=[s.series(s.diff(energy,r).subs(ans),z,0,3).removeO().expand() for r in (r1,r2)]
    first=s.solve([g.coeff(z,1) for g in grad],(u1,u2));second=s.solve([g.coeff(z,2).subs(first) for g in grad],(v1,v2));sol={**first,**second};ans={k:s.factor(v.subs(sol)) for k,v in ans.items()}
    I=s.series(cap.subs(ans)/(p+q)-1,z,0,3).removeO().expand()
    U=s.series((energy.subs(ans)-2*(p+q)/h)/((p+q)*mu),z,0,3).removeO().expand()
    diff=s.factor((I-U).subs(mu,1/(1-h)))
    emit(test='unequal_expansion',variable='z=1/d, p=R_10, q=R_20; no equal-radius restriction',capacity=str(cap),R1=str(ans[r1]),R2=str(ans[r2]),intake_fraction=str(s.factor(I)),binding_mass_fraction=str(s.factor(U)),newtonian_fraction='-2*p*q/((p+q)*mu*d)',matched_intake_minus_binding=str(diff),matched_second_order_coefficient=str(s.factor(diff.coeff(z,2) if diff.is_Add else s.expand(diff).coeff(z,2))),through_power=2,remainder='O(d^-3)')
    # Numerical script receives matched constants from these symbolic solutions.
    return mp.mpf(str(s.N(positive.subs({alpha:1,cs:1,cg:1,cw:1,c:1}),mp.mp.dps)))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();cfg=json.loads(args.input.read_text());mp.mp.dps=cfg['precision_digits'];rows=[]
    def serial(v):
        if isinstance(v,mp.mpf):return {'decimal':mp.nstr(v,mp.mp.dps-1),'float':float(v)}
        if isinstance(v,dict):return {k:serial(x) for k,x in v.items()}
        if isinstance(v,(list,tuple)):return [serial(x) for x in v]
        return v
    def emit(**r):r=serial(r);rows.append(r);print(json.dumps(r),flush=True)
    matched=symbolic(emit);rho=mp.mpf(cfg['rho_3']);delta=mp.mpf(cfg['delta_phi']);aa=2*mp.pi*rho*delta**2
    cs,cg,cw,c=[mp.mpf(cfg['speeds'][k]) for k in ('c_s','c_gamma','c_w','c_reference')];terms=cfg['image_terms']
    def number(v):
        if '/' in v:
            p,q=v.split('/');return mp.mpf(p)/mp.mpf(q)
        return mp.mpf(v)
    alphas=[number(v) for v in cfg['flow_mass_coefficients']]
    cases=[]
    p_equal,q_equal=[mp.mpf(v) for v in cfg['equal_radii']]
    for ss in cfg['equal_rim_ratios']:
        for dd in cfg['equal_separations_over_R0']:cases.append(('equal',p_equal,q_equal,mp.mpf(ss),mp.mpf(dd)*p_equal))
    for pp,qq in cfg['unequal_radii']:
        p,q=mp.mpf(pp),mp.mpf(qq)
        for ss in cfg['unequal_rim_ratios']:
            sig=matched if ss=='matched_equal_speed_unit_flow_mass' else mp.mpf(ss)
            for dd in cfg['unequal_separations_over_sum']:cases.append(('unequal',p,q,sig,mp.mpf(dd)*(p+q)))
    for family,p,q,sig,d in cases:
        B1=aa*(1+sig)*p*p;B2=aa*(1+sig)*q*q;S=aa*sig
        def E(r1,r2):return aa*capacitance_images(r1,r2,d,terms)[0]+S*(r1+r2)+B1/r1+B2/r2
        def gradient(r1,r2):return mp.diff(lambda x:E(x,r2),r1),mp.diff(lambda x:E(r1,x),r2)
        # Both coordinates are free even for identical isolated objects.
        relaxed=mp.findroot(gradient,(p,q),maxsteps=40)
        for prep,r1,r2 in [('held',p,q),('relaxed',relaxed[0],relaxed[1])]:
            cap,tail=capacitance_images(r1,r2,d,terms);D=4*mp.pi*rho*delta*cap;Dsum=4*mp.pi*rho*delta*(p+q)
            ef=aa*cap;ew=S*(r1+r2);ei=B1/r1+B2/r2;Etot=ef+ew+ei;Eiso=2*aa*(1+sig)*(p+q);U=Etot-Eiso
            H11=mp.diff(lambda x:E(x,r2),r1,2);H22=mp.diff(lambda x:E(r1,x),r2,2);H12=mp.diff(lambda x:mp.diff(lambda y:E(x,y),r2),r1)
            eiglo=(H11+H22-mp.sqrt((H11-H22)**2+4*H12**2))/2;eighi=(H11+H22+mp.sqrt((H11-H22)**2+4*H12**2))/2;g1,g2=gradient(r1,r2)
            for alpha in alphas:
                m=alpha/cs**2+(1+sig)/cg**2+sig/cw**2;mu=m*c*c;M1=aa*m*p;M2=aa*m*q;G=(2/(delta*m))**2/(4*mp.pi*rho);bind=U/((M1+M2)*c*c);intake=D/Dsum-1;res=intake-bind
                emit(test='pair',family=family,preparation=prep,alpha=alpha,sigma=sig,R10=p,R20=q,R1=r1,R2=r2,d=d,d_over_initial_sum=d/(p+q),B1=B1,B2=B2,S_len=S,c_s=cs,c_gamma=cg,c_w=cw,c_reference=c,mu=mu,D_pair=D,D_isolated_sum=Dsum,intake_fraction=intake,E_flow_pair=ef,E_rim_pair=ew,E_int_pair=ei,E_pair=Etot,U_bind=U,legendre_flow_pair=ef-delta*D,M1=M1,M2=M2,mass_weighted_change=(alpha*ef/cs**2+ei/cg**2+ew/cw**2-M1-M2)/(M1+M2),binding_mass_fraction=bind,newtonian_mass_fraction=-G*M1*M2/((M1+M2)*c*c*d),intake_minus_binding=res,residual_times_d=res*d,residual_times_d2=res*d*d,G_eff=G,C_over_D=mp.mpf(1),D_over_M=2/(delta*m),C_over_M=2/(delta*m),compactness1=2*G*M1/(c*c*p),compactness2=2*G*M2/(c*c*q),gradient1=g1,gradient2=g2,H11=H11,H22=H22,H12=H12,hessian_eigen_min=eiglo,hessian_eigen_max=eighi,hessian_symmetric_direction=(H11+H22+2*H12)/2,hessian_antisymmetric_direction=(H11+H22-2*H12)/2,hessian_sym_antisym_mixing=(H11-H22)/2,image_tail=tail,equal_series_difference=cap-equal_series(r1,d) if r1==r2 else None)
                # Geometry/finite-arithmetic checks only, after raw emission. No target-result guards.
                if r1<=0 or r2<=0 or r1+r2>=d or not all(mp.isfinite(v) for v in (Etot,g1,g2,eiglo,eighi)):raise ArithmeticError('Invalid geometry or nonfinite calculation')
                if any(abs(rr-3)<mp.mpf('1e-30') for rr in (p,q,r1,r2)):raise ArithmeticError('Blind radius encountered')
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'config':cfg,'rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
