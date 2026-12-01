#!/usr/bin/env python3
"""Paper 3 cross-engine implementation of the author's construction, SymPy. Emits; never asserts physics."""
import argparse, hashlib, json, platform
from pathlib import Path
import sympy as s
from sympy.printing.mathematica import mathematica_code
import mpmath as mp

P=s.Rational

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True)
    args=ap.parse_args(); cfg=json.loads(Path(args.input).read_text()); out=Path(args.output);out.parent.mkdir(parents=True,exist_ok=True)
    rows=[]
    def emit(key,expr,kind='exact'):
        expr=s.simplify(expr) if kind=='exact' else expr
        row={'id':key,'kind':kind,'expression':mathematica_code(expr) if kind=='exact' else str(expr)}
        rows.append(row);print(json.dumps(row),flush=True)
        out.write_text(json.dumps({'engine':'SymPy','version':s.__version__,'rows':rows,'complete':False},indent=2)+'\n')
    sy=lambda names:s.symbols(names,positive=True)
    # Euler-Lagrange variation of the full local slab density, before linearization.
    hh,hzero,th,lam,rho,vp,laph,gg,al,cc,rr,ma,mb,bt=sy('hh hzero th lam rho vp laph gg al cc rr ma mb bt')
    hx,hy,hz,hxx,hyy,hzz=s.symbols('hx hy hz hxx hyy hzz')
    pot=s.Function('pot'); density=th*(hx*hx+hy*hy+hz*hz)/2+pot(hh)+lam*rho*s.log(hh/hzero)
    el=s.diff(density,hh)-sum(s.diff(density,v,2)*vv for v,vv in zip([hx,hy,hz],[hxx,hyy,hzz]))
    emit('slab.variation',el.subs({s.diff(pot(hh),hh):vp,hxx:laph-hyy-hzz}))
    amp=sy('amp')[0] if False else s.Symbol('amp',positive=True)
    flux=4*s.pi*rr**2*s.diff(-amp/rr,rr);av=s.solve(th*flux-lam*ma/hzero,amp)[0]
    match=s.solve(al*(-av/rr)/hzero+2*gg*ma/(rr*cc**2),lam)[0]
    emit('slab.flux',flux);emit('slab.amplitude',av);emit('slab.lambda',match)
    pair=-lam*mb*av/(hzero*rr);emit('slab.pair',pair)
    force=s.diff(pair,rr);emit('slab.force',force)
    emit('slab.fraction',s.cancel(force/(gg*ma*mb/rr**2)).subs(lam,match).subs(th,bt*cc**4/(4*s.pi*gg*hzero**2)))
    soft,stiff=s.symbols('soft stiff',positive=True)
    eldecl=el.subs(s.diff(pot(hh),hh),vp)
    emit('slab.scale_EL_residual',eldecl.subs({th:soft*th,vp:soft*vp,lam:soft*lam},simultaneous=True)-soft*eldecl)
    emit('slab.scale_profile_residual',av.subs({th:soft*th,lam:soft*lam},simultaneous=True)-av)
    ell2=th/stiff
    emit('slab.scale_range_residual',ell2.subs({th:soft*th,stiff:soft*stiff},simultaneous=True)-ell2)
    emit('slab.scale_force_residual',force.subs({th:soft*th,lam:soft*lam},simultaneous=True)-soft*force)
    emit('slab.scale_fraction',s.cancel(force/(gg*ma*mb/rr**2)).subs(lam,match).subs(th,soft*bt*cc**4/(4*s.pi*gg*hzero**2)))
    # S1 parent: the source and kinetic terms must feed every downstream quantity.
    eps,phi,vv,curv,deform=s.symbols('eps phi vv curv deform',real=True)
    parent=-ma*cc**2*(1+eps*phi/cc**2+curv*(eps*phi/cc**2)**2/2)*s.sqrt(1-eps*vv/cc**2)
    expansion=s.series(parent,eps,0,3).removeO()
    source=s.series(-s.diff(expansion,phi).subs(phi,0)/(ma*eps),eps,0,2).removeO()
    free=s.expand(expansion.subs(phi,0));free4=free.coeff(eps,2)
    quadratic=s.diff(expansion,phi,2).subs(phi,0)/2
    emit('s1.parent',expansion);emit('s1.charge',source);emit('s1.free4',free4);emit('s1.quadratic',quadratic)
    xx=s.Matrix(s.symbols('xx yy zz',real=True)); radius=s.sqrt(xx.dot(xx))
    v1=s.Matrix(s.symbols('vax vay vaz'));v2=s.Matrix(s.symbols('vbx vby vbz'))
    green=1/(4*s.pi*radius);bih=-radius/(8*s.pi);ker=-s.hessian(bih,list(xx))
    emit('kernel.green_laplacian',sum(s.diff(green,x,2) for x in xx))
    emit('kernel.bih_laplacian',sum(s.diff(bih,x,2) for x in xx))
    kval,om,cs=sy('kval om cs');kap=s.Symbol('kap',real=True)
    modephi,ja0,jb0,retard=s.symbols('modephi ja0 jb0 retard')
    # Field stationarity and on-shell mixed-source derivative determine the exchange kernel.
    modeaction=-(kval**2-eps*retard*om**2/cs**2)*modephi**2/(8*s.pi*gg)-(ja0+jb0)*modephi
    stationary=s.solve(s.diff(modeaction,modephi),modephi)[0]
    exchange=s.series(s.diff(modeaction.subs(modephi,stationary),ja0,jb0),eps,0,2).removeO()
    emit('kernel.stationary_field',stationary);emit('kernel.exchange',exchange)
    emit('kernel.inverse',exchange.subs(retard,1)/(4*s.pi*gg))
    t1,t2=s.symbols('t1 t2',real=True)
    separation=xx+v1*t1-v2*t2
    mixed=s.diff(-s.sqrt(separation.dot(separation))/(8*s.pi),t1,t2).subs({t1:0,t2:0})
    emit('kernel.mixed_time',mixed.subs({xx[0]:0,xx[1]:0,xx[2]:rr}))
    emit('kernel.mixed_hessian_residual',mixed-(v1.T*ker*v2)[0])
    # Fourier k^-2 -> Green, omega^2 k^-4 -> d_t1 d_t2 biharmonic.
    # Both coefficients come from the on-shell field action, including its normalization.
    def kernel_weights(speed,retard_value=1):
        wired=s.expand(exchange.subs({cs:speed,retard:retard_value}))
        static=wired.coeff(eps,0)*kval**2
        dynamic=wired.coeff(eps,1)*kval**4/om**2
        return static,dynamic
    _,dynamic_family=kernel_weights(cs,retard)
    emit('kernel.dynamic_k_residual',s.diff(dynamic_family,kval))
    emit('kernel.dynamic_omega_residual',s.diff(dynamic_family,om))
    # Nonzero emitted residuals invalidate this Green-function mapping, even if engines agree.
    def eliminate(j1,j2,speed,retard_value=1):
        static,dynamic=kernel_weights(speed,retard_value)
        return s.series(static*j1*j2*green,eps,0,2).removeO()+eps*dynamic*(j1*j2).subs(eps,0)*mixed
    s1pair=eliminate(ma*source.subs(vv,v1.dot(v1)),mb*source.subs(vv,v2.dot(v2)),cc)
    s2pair=eliminate(ma*(1+eps*kap*v1.dot(v1)/(2*cc**2)),mb*(1+eps*kap*v2.dot(v2)/(2*cc**2)),cs)
    onaxis={xx[0]:0,xx[1]:0,xx[2]:rr}
    emit('s1.pair',s1pair.subs(onaxis));emit('s2.pair',s2pair.subs(onaxis))
    emit('s1.s2_difference',(s2pair.subs({kap:-1,cs:cc})-s1pair).subs(onaxis))
    vx,vy,vz,wx,wy,wz=s.symbols('vx vy vz wx wy wz');vel=s.Matrix([vx,vy,vz]);boost=s.Matrix([wx,wy,wz]);mass=ma+mb;mu=ma*mb/mass
    relative={**onaxis,**dict(zip(v1,mb/mass*vel)),**dict(zip(v2,-ma/mass*vel))}
    rel1=s.diff(s1pair,eps).subs(eps,0).subs(relative,simultaneous=True)
    rel2=s.diff(s2pair,eps).subs(eps,0).subs(relative,simultaneous=True)
    kinetic=free4.subs(vv,(mb/mass)**2*vel.dot(vel))+free4.subs({ma:mb,vv:(ma/mass)**2*vel.dot(vel)},simultaneous=True)
    aa=s.simplify(kinetic.subs({vy:0,vz:0})/(mu*vx**4/cc**2))
    def bc(rel):
        b=s.simplify(s.diff(rel,vx,2)*rr*cc**2/(2*gg*ma*mb))
        c=s.simplify((s.diff(rel,vz,2)-s.diff(rel,vx,2))*rr*cc**2/(2*gg*ma*mb))
        return b,c
    bs1,cs1=bc(rel1);bs2,cs2=bc(rel2)
    # Evaluate the parent phi^2 vertex in the other body's Newtonian potential.
    vertex=quadratic.subs(eps,1)*(-gg*mb/rr)**2+quadratic.subs({ma:mb,eps:1})*(-gg*ma/rr)**2
    dd=s.simplify(vertex*rr**2*cc**2/(gg**2*ma*mb*mass))
    dbase=dd.subs(curv,0)
    for key,val in [('A',aa),('B',bs1),('C',cs1),('D',dbase),('curvature_D',dd)]:emit('s1.'+key,val)
    emit('s2.B',bs2);emit('s2.C',cs2)
    boosted={**onaxis,**dict(zip(v1,boost+mb/mass*vel)),**dict(zip(v2,boost-ma/mass*vel))}
    db=s.diff(s2pair-s1pair,eps).subs(eps,0).subs(boosted,simultaneous=True)
    delta=s.simplify((db-db.subs({wx:0,wy:0,wz:0}))*rr*cc**2/(gg*ma*mb));emit('s2.boost',delta)
    chi=cc**2/cs**2;dm=(mb-ma)/mass
    formula=(kap+1)*(boost.dot(boost)+dm*boost.dot(vel))+(chi-1)/2*(wx**2+wy**2+dm*(wx*vx+wy*vy))
    emit('s2.boost_residual',delta-formula)
    # Delaunay averaging from contour residues of the eccentric-anomaly measure.
    aorb,jj,ecc,zz,gm=sy('aorb jj ecc zz gm');AA,BB,CC,DD,ld,jd=s.symbols('AA BB CC DD ld jd',positive=True)
    poles=[(1-jj)/ecc,(1+jj)/ecc];av=[s.Integer(1)]
    for order in [1,2]:
        regular=(-2/ecc)**order*zz**(order-1)/(zz-poles[1])**order
        av.append(s.simplify(s.diff(regular,zz,order-1).subs(zz,poles[0])/s.factorial(order-1)))
    for i,x in enumerate(av):emit('delaunay.average'+str(i+1),x)
    ir=[av[n-1]/aorb**n for n in [1,2,3]]
    hp=-(AA*mu*gm**2*(4*ir[1]-4*ir[0]/aorb+1/aorb**2)+BB*mu*gm**2*(2*ir[1]-ir[0]/aorb)+CC*mu*gm**2*(2*ir[1]-ir[0]/aorb-aorb*jj**2*ir[2])+DD*gm**2*mu*ir[1])/cc**2
    hd=s.simplify(hp.subs({aorb:ld**2/(mu**2*gm),jj:jd/ld}));emit('delaunay.H',hd)
    ratio=s.simplify(s.diff(hd,jd)*2*s.pi*ld**3/(mu**3*gm**2)/(6*s.pi*mu**2*gm**2/(cc**2*jd**2)))
    emit('delaunay.ratio',ratio)
    emit('s1.ratio',ratio.subs({AA:aa,BB:bs1,CC:cs1,DD:dbase}))
    emit('s2.ratio',ratio.subs({AA:aa,BB:bs2,CC:cs2,DD:dbase}))
    # Temporal-coefficient ablation inside the omega^2/k^4 family: retard = -3.
    # This is a deliberately different differential operator, not a candidate physical theory.
    emit('kernel.control_inverse',exchange.subs(retard,-3)/(4*s.pi*gg))
    kc1=eliminate(ma*source.subs(vv,v1.dot(v1)),mb*source.subs(vv,v2.dot(v2)),cc,-3)
    kc2=eliminate(ma*(1+eps*kap*v1.dot(v1)/(2*cc**2)),mb*(1+eps*kap*v2.dot(v2)/(2*cc**2)),cs,-3)
    kcoeff=[]
    for name,changed,base in [('s1',kc1,s1pair),('s2',kc2,s2pair)]:
        bkc,ckc=bc(s.diff(changed,eps).subs(eps,0).subs(relative,simultaneous=True));kcoeff.append((bkc,ckc))
        emit('kernel.control_'+name+'_pair_delta',(changed-base).subs(onaxis))
        baseb,basec=(bs1,cs1) if name=='s1' else (bs2,cs2)
        emit('kernel.control_'+name+'_C_delta',ckc-basec)
        emit('kernel.control_'+name+'_ratio_delta',ratio.subs({AA:aa,BB:bkc,CC:ckc,DD:dbase})-ratio.subs({AA:aa,BB:baseb,CC:basec,DD:dbase}))
    kdb=s.diff(kc2-kc1,eps).subs(eps,0).subs(boosted,simultaneous=True)
    emit('kernel.control_boost_delta',(kdb-kdb.subs({wx:0,wy:0,wz:0}))*rr*cc**2/(gg*ma*mb)-delta)
    # Extract the constant and symmetric mass-ratio slope directly from the pair result.
    massfrac,nucheck,chicheck=s.symbols('massfrac nucheck chicheck')
    masspoly=s.factor(ratio.subs({AA:aa,BB:bs2,CC:cs2,DD:dbase}).subs({ma:massfrac,mb:1-massfrac,cs:cc/s.sqrt(chicheck)}))
    constant=s.expand(masspoly).coeff(massfrac,0)
    slope=s.expand(masspoly).coeff(massfrac,1)
    fitkap=s.solve(constant-1,kap)[0]
    emit('s2.nu_form_residual',masspoly-(constant+slope*massfrac*(1-massfrac)))
    emit('s2.testmass_fit',fitkap);emit('s2.nu_independent_chi',s.solve(slope.subs(kap,fitkap),chicheck)[0])
    emit('s2.fitted_boost_coefficient',(kap+1).subs(kap,fitkap))
    # Will's weak-body semi-conservative pair Lagrangian (xi=zeta_i=alpha3=0).
    # This reference is supplied; solve its coefficients against the computed S2 pair.
    ge,apone,aptwo,be=s.symbols('ge apone aptwo be')
    ppnpair=gg*ma*mb/rr*(1+eps/cc**2*((2*ge+1)*(v1.dot(v1)+v2.dot(v2))/2
        -(4*ge+3+apone-aptwo)*v1.dot(v2)/2-(1+aptwo)*v1[2]*v2[2]/2))
    pairdiff=s.expand(ppnpair-s2pair.subs(onaxis))
    equations=[pairdiff.coeff(v1[0],2),pairdiff.coeff(v1[0],1).coeff(v2[0],1),
        pairdiff.coeff(v1[2],1).coeff(v2[2],1),s.Rational(1,2)-be-dbase]
    ppnmap=s.solve(equations,[ge,apone,aptwo,be],dict=True)[0]
    for name,symbol in [('gamma',ge),('alpha1',apone),('alpha2',aptwo),('beta',be)]:emit('s2.ppn_'+name,ppnmap[symbol])
    emit('s2.ppn_pair_residual',pairdiff.subs(ppnmap))
    ppnratio=((2+2*ge-be)/3+(2*apone-aptwo)*ma*mb/(6*mass**2)).subs(ppnmap)
    emit('s2.ppn_ratio',ppnratio)
    emit('s2.ppn_ratio_residual',ppnratio-ratio.subs({AA:aa,BB:bs2,CC:cs2,DD:dbase}))
    ppnboost=s.diff(ppnpair.subs(ppnmap)-s1pair.subs(onaxis),eps).subs(eps,0).subs(boosted,simultaneous=True)
    emit('s2.ppn_boost_residual',(ppnboost-ppnboost.subs({wx:0,wy:0,wz:0}))*rr*cc**2/(gg*ma*mb)-delta)
    emit('s2.ppn_alpha1_fitted',ppnmap[apone].subs(kap,fitkap))
    emit('s2.ppn_nu_line',((2*apone-aptwo).subs(ppnmap)).subs(kap,fitkap))
    noframe=s.solve([ppnmap[apone],ppnmap[aptwo].subs(cs,cc/s.sqrt(chicheck))],[kap,chicheck],dict=True)[0]
    emit('s2.ppn_noframe_kappa',noframe[kap]);emit('s2.ppn_noframe_chi',noframe[chicheck])
    # Form perturbation: source velocity law changes while free action is retained.
    mutated=-ma*eps*phi*s.sqrt(1-(1+deform)*eps*vv/cc**2)-ma*cc**2*s.sqrt(1-eps*vv/cc**2)
    mutq=s.series(-s.diff(mutated,phi)/(ma*eps),eps,0,2).removeO()
    mutpair=eliminate(ma*mutq.subs(vv,v1.dot(v1)),mb*mutq.subs(vv,v2.dot(v2)),cc)
    mutrel=s.diff(mutpair,eps).subs(eps,0).subs(relative,simultaneous=True);bm,cm=bc(mutrel)
    emit('s1.form_control_charge',mutq);emit('s1.form_control_pair_delta',(mutpair-s1pair).subs(onaxis))
    emit('s1.form_control_ratio_delta',ratio.subs({AA:aa,BB:bm,CC:cm,DD:dbase})-ratio.subs({AA:aa,BB:bs1,CC:cs1,DD:dbase}))
    emit('s1.curvature_control_ratio_delta',ratio.subs({AA:aa,BB:bs1,CC:cs1,DD:dd})-ratio.subs({AA:aa,BB:bs1,CC:cs1,DD:dbase}))
    nu,gamma,beta,fsc,alpha0,phie=s.symbols('nu gamma beta fsc alpha0 phie')
    metricratio=ratio.subs({AA:(1-3*nu)/8,BB:gamma+P(1,2)+nu/2,CC:nu/2,DD:P(1,2)-beta})
    emit('ppn.ratio',metricratio);emit('ppn.eh',metricratio.subs({gamma:1,beta:1}));emit('ppn.linear',metricratio.subs({gamma:1,beta:0}))
    conformal=1+alpha0*phie;aslope=s.diff(s.log(conformal),phie).subs(phie,0);bcurv=s.diff(s.log(conformal),phie,2).subs(phie,0)
    gam=1-2*aslope**2/(1+aslope**2);bet=1+bcurv*aslope**2/(2*(1+aslope**2)**2)
    gam=s.cancel(gam).subs(alpha0**2,fsc/(1-fsc));bet=s.cancel(bet).subs(alpha0**2,fsc/(1-fsc))
    emit('t3b.beta0',bcurv);emit('t3b.gamma',gam);emit('t3b.beta',bet);emit('t3b.ratio',metricratio.subs({gamma:gam,beta:bet}))
    # Constitutive exponents, operational clocks, coordinate kinetic coefficient.
    ne,nm,nmass,nlen,nrad=s.symbols('ne nm nmass nlen nrad')
    speed=-(ne+nm)/2;imp=(nm-ne)/2;fine=-ne-speed;atomic=nmass-2*ne;cavity=speed-nlen;throat=speed-nrad
    sol=s.solve([speed-al,imp,atomic-al/2,cavity-al/2,throat-al/2],[ne,nm,nmass,nlen,nrad])
    for name,val in sol.items():emit('clock.'+str(name),val)
    emit('clock.bohr',(ne-nmass).subs(sol));emit('clock.rest',(nmass+2*speed).subs(sol));emit('clock.fine',fine.subs(sol))
    for i,val in enumerate([atomic,cavity,throat]):emit('clock.unmatched'+str(i),s.simplify(val.subs({ne:0,nm:-2*al,nmass:0,nlen:0,nrad:0})*2/al))
    for i,val in enumerate([atomic,cavity,throat]):emit('clock.coscaled'+str(i),s.simplify(val.subs(sol)*2/al))
    emit('clock.unmatched_fine',fine.subs({ne:0,nm:-2*al})*2/al)
    uu=s.Symbol('uu');emit('clock.coordinate_mass',s.series((1+uu)**2/(1-uu),uu,0,2).removeO())
    emit('clock.metric_index',s.series((1+uu)/(1-uu),uu,0,2).removeO())
    b1,b2,pp,cg=s.symbols('b1 b2 pp cg');hlocal=1-b1*uu+b2*uu**2
    index=s.series(s.sqrt(1-2*al+2*al/hlocal),uu,0,3).removeO();emit('optics.index',index)
    bsol=s.solve([index.coeff(uu)-2,index.coeff(uu,2)-P(7,4)],[b1,b2],dict=True)[0]
    emit('optics.beta1',bsol[b1]);emit('optics.beta2',bsol[b2]);emit('optics.linear_coefficient',index.coeff(uu,2).subs({b1:bsol[b1],b2:0}))
    glob=(1+cg*uu)**(-pp);gser=s.series(glob,uu,0,3).removeO();psol=s.solve([gser.coeff(uu)+b1,gser.coeff(uu,2)-b2],[pp,cg],dict=True)[0]
    emit('optics.p',psol[pp]);emit('optics.cglobal',psol[cg])
    ua,ub=s.symbols('ua ub');emit('optics.superposition_cross',s.expand(hlocal.subs(uu,ua+ub)-hlocal.subs(uu,ua)-hlocal.subs(uu,ub)+1))
    # T1 STF divergence Gram and on-shell angular integrals, no supplied ratios.
    basis=[s.diag(1,-1,0)/s.sqrt(2),s.Matrix([[0,1,0],[1,0,0],[0,0,0]])/s.sqrt(2),s.Matrix([[0,0,1],[0,0,0],[1,0,0]])/s.sqrt(2),s.Matrix([[0,0,0],[0,0,1],[0,1,0]])/s.sqrt(2),s.diag(-1,-1,2)/s.sqrt(6)]
    dustvel=s.Matrix(s.symbols('dustx dusty dustz'));duststress=rho*(dustvel*dustvel.T-dustvel.dot(dustvel)*s.eye(3)/3)
    for i,b in enumerate(basis):
        emit('t1.divergence'+str(i),(b*s.Matrix([0,0,1])).dot(b*s.Matrix([0,0,1])))
        coupling=s.trace(b*duststress);emit('t1.moving_dust'+str(i),coupling)
        emit('t1.dust'+str(i),coupling.subs(dict.fromkeys(dustvel,0)))
    zzang,az=s.symbols('zzang az',real=True);normal=s.Matrix([s.sqrt(1-zzang**2)*s.cos(az),s.sqrt(1-zzang**2)*s.sin(az),zzang]);angular=[0,0,0]
    for qmat in [s.diag(1,-1,0),s.Matrix([[0,1,0],[1,0,0],[0,0,0]])]:
        q=(normal.T*qmat*normal)[0];v=qmat*normal-q*normal;ss=P(3,2)*q*(normal*normal.T-s.eye(3)/3);ve=normal*v.T+v*normal.T;tt=qmat-ss-ve
        for i,z in enumerate([tt,ve,ss]):angular[i]+=s.trigsimp(s.trace(z.T*z))
    for i,z in enumerate(angular):emit('t1.angular'+str(i),s.integrate(s.integrate(s.expand_trig(z),(az,0,2*s.pi)),(zzang,-1,1)))
    # Full ten-component action with generic wavevector; axes are never reduced first.
    fields=s.symbols('h00 h01 h02 h03 h11 h12 h13 h22 h23 h33');h=s.zeros(4);pairs=[(i,j) for i in range(4) for j in range(i,4)]
    for val,(i,j) in zip(fields,pairs):h[i,j]=val;h[j,i]=val
    metric=s.diag(1,-1,-1,-1);w,k=s.symbols('w k');wave=s.Matrix([w,2*k/7,3*k/7,6*k/7]);hu=metric*h*metric;trace=s.trace(metric*h);div=hu*wave;p2=(wave.T*metric*wave)[0]
    a1,a2,a3,a4,mh1,mh2,ep=s.symbols('a1 a2 a3 a4 mh1 mh2 ep');contr=s.trace(h*hu)
    lag=a1*p2*contr/4-a2*(div.T*metric*div)[0]/2+a3*trace*wave.dot(div)/2-a4*p2*trace**2/4-mh1*contr/4+mh2*trace**2/4
    full=s.hessian(lag,fields);fp={a1:1,a2:1,a3:1,a4:1}
    # A rational spatial rotation exposes helicities only after constructing the Hessian.
    n=s.Matrix([2,3,6])/7;e1=s.Matrix([3,-2,0])/s.sqrt(13);e2=n.cross(e1);rot=s.eye(4);rot[1:4,1:4]=s.Matrix.hstack(e1,e2,n)
    nn,sh,qq,pt,ux,zx,uy,zy,plus,cross=s.symbols('nn sh qq pt ux zx uy zy plus cross');hv=[nn,sh,qq,pt,ux,zx,uy,zy,plus,cross]
    aligned=s.Matrix([[nn,ux,uy,sh],[ux,pt+plus/s.sqrt(2),cross/s.sqrt(2),zx],[uy,cross/s.sqrt(2),pt-plus/s.sqrt(2),zy],[sh,zx,zy,qq]])
    rotated=rot*aligned*rot.T;trans=s.Matrix([[s.diff(rotated[i,j],v) for v in hv] for i,j in pairs]);block=s.simplify(trans.T*full*trans)
    for i in range(10):
        for j in range(i,10):
            emit('fp.hessian.'+str(i)+'.'+str(j),block[i,j])
    massive=block.subs(fp);det=s.factor(massive.det());emit('fp.determinant',det)
    tracevec=s.Matrix([1,0,-1,-2,0,0,0,0,0,0]);scalar=massive[:4,:4];trsrc=tracevec[:4,0];prop=s.factor((trsrc.T*scalar.inv()*trsrc)[0]);emit('fp.trace_propagator',prop)
    ww=s.Symbol('ww')
    for tag,mm in [('low',P(9,10)),('tuned',1),('high',P(11,10))]:
        d=s.factor(det.subs({mh1:1,mh2:mm,k:1}).subs(w**2,ww));pr=s.factor(prop.subs({mh1:1,mh2:mm,k:1}).subs(w**2,ww));emit('fp.det_'+tag,d);emit('fp.trace_'+tag,pr)
        roots=s.roots(d,ww)
        for i,(rt,mult) in enumerate(sorted(roots.items(),key=lambda a:float(a[0]))):emit('fp.pole_'+tag+str(i),rt);emit('fp.multiplicity_'+tag+str(i),s.Integer(mult));emit('fp.residue_'+tag+str(i),s.limit((ww-rt)*pr,ww,rt))
    tdiff=block[:4,:4].subs({**fp,a4:1+ep,mh1:0,mh2:0}).extract([0,1,3],[0,1,3]);trvec=s.Matrix([1,0,-2]);tprop=s.factor((trvec.T*tdiff.inv()*trvec)[0]);emit('fp.massless_trace',tprop);emit('fp.massless_residue',s.limit((w*w-k*k)*tprop,w,k))
    vm=block[4:6,4:6].subs({a1:1,a2:0,a3:1,a4:1,mh1:0,mh2:0});kin=s.diff(vm,w,2)/2
    emit('fp.vector_kinetic0',kin[0,0]);emit('fp.vector_kinetic1',kin[1,1])
    # Conserved-source inversion in the rotated basis, built from same full Hessian.
    t00,txx,tyy,txy=s.symbols('t00 txx tyy txy');source4=s.Matrix([[t00,0,0,-w*t00/k],[0,txx,txy,0],[0,txy,tyy,0],[-w*t00/k,0,0,w*w*t00/k**2]])
    jsrc=s.Matrix([s.diff(sum(aligned[i,j]*source4[i,j] for i in range(4) for j in range(4)),v) for v in hv]);q=s.Matrix([w,0,0,k]);up=metric*aligned*metric;gf=up*q-metric*q*s.trace(metric*aligned)/2
    kg=block.subs({**fp,mh1:0,mh2:0})+s.hessian((gf.T*metric*gf)[0]/2,hv)
    sat0=s.factor((jsrc.T*kg.inv()*jsrc)[0]);satm=s.factor((jsrc.T*massive.subs(mh2,mh1).inv()*jsrc)[0]);tcontr=s.trace(source4*metric*source4*metric);ttrace=s.trace(metric*source4)
    wa,wb=s.symbols('wa wb');weights=[]
    for name,sat,den in [('massless',sat0,w*w-k*k),('massive',satm,w*w-k*k-mh1)]:
        poly=s.Poly(s.expand(s.cancel(sat*den)-wa*tcontr-wb*ttrace**2),t00,txx,tyy,txy);ws=s.solve(poly.coeffs(),[wa,wb]);weights.append(ws[wb]/ws[wa]);emit('fp.exchange_'+name,ws[wb]/ws[wa])
    light=(1+weights[0])/(1+weights[1]);emit('fp.light_ratio',light);emit('fp.gamma',2*light-1)
    # Aether comparison is declared; solve its zero surfaces and speed inversion.
    c1,c2,c3,c4=s.symbols('c1 c2 c3 c4');c13=c1+c3;c14=c1+c4;c123=c1+c2+c3
    alp1=-8*(c3*c3+c1*c4)/(2*c1-c1*c1+c3*c3);alp2=alp1/2-(c1+2*c3-c4)*(2*c1+3*c2+c3+c4)/(c123*(2-c14))
    z4=s.solve(alp1,c4)[0];z2=s.solve(alp2.subs(c4,z4),c2)[0]
    emit('aether.s2',1/(1-c13));emit('aether.alpha1',alp1);emit('aether.alpha2',alp2);emit('aether.zero4',z4);emit('aether.zero2',z2)
    emit('aether.zero_alpha1',alp1.subs(c4,z4));emit('aether.zero_alpha2',alp2.subs({c4:z4,c2:z2},simultaneous=True))
    ds=s.Symbol('ds');emit('aether.speed_inverse',s.solve(1/(1-s.Symbol('c13'))-(1+ds)**2,s.Symbol('c13'))[0])
    # Kepler Fourier identities: complex coefficients and independent time quadrature.
    mp.mp.dps=cfg['numeric_digits']
    for ie,estr in enumerate(cfg['bessel_eccentricities']):
        e=mp.mpf(str(s.N(s.sympify(estr),cfg['numeric_digits'])))
        for n in cfg['bessel_harmonics']:
            phase=lambda E:mp.exp(-1j*n*(E-e*mp.sin(E)))
            weight=lambda E:1-e*mp.cos(E)
            integrands=[lambda E:phase(E),lambda E:(2-weight(E))*phase(E),lambda E:(mp.cos(E)-e)*weight(E)*phase(E),lambda E:mp.sqrt(1-e*e)*mp.sin(E)*weight(E)*phase(E)]
            formulas=[mp.besselj(n,n*e),2*mp.besselj(n,n*e),(mp.besselj(n-1,n*e)-mp.besselj(n+1,n*e))/(2*n),-1j*mp.sqrt(1-e*e)*(mp.besselj(n-1,n*e)+mp.besselj(n+1,n*e))/(2*n)]
            for j,(fun,formula) in enumerate(zip(integrands,formulas)):
                value=mp.quad(fun,[0,mp.pi,2*mp.pi])/(2*mp.pi)
                for suffix,z in [('quadrature',value),('bessel',formula),('residual',value-formula)]:
                    emit(f'kepler.{ie}.{n}.{j}.{suffix}.re',mp.nstr(mp.re(z),32),'numeric');emit(f'kepler.{ie}.{n}.{j}.{suffix}.im',mp.nstr(mp.im(z),32),'numeric')
    # Instantaneous STF quadrupole third derivative followed by Kepler time average.
    ee,ct,st=s.symbols('ee ct st',real=True);den=1-ee*ct;pos=s.Matrix([ct-ee,s.sqrt(1-ee**2)*st,0]);vel=s.Matrix([-st,s.sqrt(1-ee**2)*ct,0])/den
    acc=-pos/den**3;jerk=-vel/den**3+3*pos*(pos.dot(vel))/den**5
    deriv=jerk*pos.T+pos*jerk.T+3*(acc*vel.T+vel*acc.T);deriv-=s.eye(3)*s.trace(deriv)/3
    numerator,denominator=s.fraction(s.cancel(s.trace(deriv.T*deriv)))
    # Reduce the polynomial only after combining the rational expression.
    norm=s.factor(sum(coef*(1-ct**2)**(powers[0]//2)*st**(powers[0]%2)
                      for powers,coef in s.Poly(numerator,st).terms())/denominator)
    emit('kepler.quad_norm',norm)
    for ie,estr in enumerate(cfg['bessel_eccentricities']):
        e=mp.mpf(str(s.N(s.sympify(estr),40)));fn=s.lambdify((ee,ct),norm,'mpmath')
        avg=mp.quad(lambda E:fn(e,mp.cos(E))*(1-e*mp.cos(E)),[0,mp.pi,2*mp.pi])/(2*mp.pi)
        pm=32*(1+mp.mpf(73)/24*e**2+mp.mpf(37)/96*e**4)/(1-e**2)**mp.mpf('3.5')
        emit(f'kepler.pm{ie}',mp.nstr(avg/pm,32),'numeric');emit(f'kepler.scalar_quad{ie}',mp.nstr((avg/30)/(pm/5),32),'numeric')
    for ell in range(3):emit('kepler.threshold'+str(ell),s.Rational(2*ell+1,2))
    # Uniform sphere Yukawa transfer derived from spherical source integration.
    x,y,z=s.symbols('x y z',positive=True);form=s.integrate(z*s.sinh(z),(z,0,x))*3/x**3
    emit('bounds.sphere',form*(1+y)*s.exp(-y));emit('bounds.point_limit',s.limit(form,x,0))
    ampY=s.Symbol('ampY');eff=fsc*ampY/(1-fsc+fsc*ampY);emit('bounds.effective',eff);emit('bounds.alphaY',fsc/(1-fsc));emit('bounds.gamma',-2*eff)
    # Two-face counting and uniform full-thickness projection.
    face,uvel,rho4=s.symbols('face uvel rho4');emit('trilogy.two_faces',face*uvel**2/2+face*(-uvel)**2/2);emit('trilogy.projection',s.integrate(rho4,(z,-hzero/2,hzero/2)))
    result={'engine':'SymPy','version':s.__version__,'python':platform.python_version(),'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(Path(args.input).read_bytes()).hexdigest(),'rows':rows,'complete':True}
    out.write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
