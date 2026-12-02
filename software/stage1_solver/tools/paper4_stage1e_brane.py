#!/usr/bin/env python3
"""Full-cover E1 backgrounds, junction response and modulus from parent geometry."""
import argparse,itertools,json
from pathlib import Path
import sympy as s
import numpy as np
from scipy.integrate import quad
from scipy.special import sici,kve
from paper4_stage1e_foundations import curvature,enc

def gamma(g,x):
    n=len(x);iv=g.inv();return [[[s.simplify(sum(iv[a,e]*(s.diff(g[e,d],x[b])+s.diff(g[e,b],x[d])-s.diff(g[b,d],x[e])) for e in range(n))/2) for d in range(n)] for b in range(n)] for a in range(n)]

def linear_einstein(g,h,x):
    n=len(x);iv=g.inv();di=-iv*h*iv;g0=gamma(g,x)
    g1=[[[s.simplify(sum(iv[a,e]*(s.diff(h[e,d],x[b])+s.diff(h[e,b],x[d])-s.diff(h[b,d],x[e]))+di[a,e]*(s.diff(g[e,d],x[b])+s.diff(g[e,b],x[d])-s.diff(g[b,d],x[e])) for e in range(n))/2) for d in range(n)] for b in range(n)] for a in range(n)]
    r0,R0,_=curvature(g,x)
    r1=s.Matrix(n,n,lambda b,d:s.simplify(-sum(s.diff(g1[a][b][d],x[a])-s.diff(g1[a][b][a],x[d])+sum(g1[a][a][e]*g0[e][b][d]+g0[a][a][e]*g1[e][b][d]-g1[a][d][e]*g0[e][b][a]-g0[a][d][e]*g1[e][b][a] for e in range(n)) for a in range(n))))
    R1=s.simplify(s.trace(iv*r1+di*r0));return (r1-h*R0/2-g*R1/2).applyfunc(s.simplify)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);ar=ap.parse_args();cfg=json.loads(ar.input.read_text());old=json.loads(Path(cfg['foundations']).read_text());out={'base_commit':cfg['base_commit'],'cover':'Full real line for E1a/b; periodic circle length 2H5 for E1c; one localized action per fixed point; distributional curvature retained.'}
    def emit(k,v):
        out[k]=enc(v);ar.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    A5,A4,k,H,sg,ds,c,G5,G4,rc=s.symbols('A5 A4 k_w H sigma Delta_sigma c G5 G4br r_c',positive=True);ep=s.symbols('branch_sign',real=True)
    # Use the already-derived delta Einstein coefficient, not a supplied junction answer.
    jd=s.sympify(old['E1_local_distribution']['delta_Einstein_tangent'],locals={'a':s.Function('a')})
    # At a(0)=1, reflection sets jump a'=2 epsilon H in flat bulk.
    jd0=jd.subs({v:2*ep*H for v in jd.free_symbols if str(v)=='jump_a_prime'}).replace(lambda z:z.func==s.Function('a'),lambda z:s.S.One)
    # Explicit scalar simplification for arbitrary named y in saved expression.
    for f in list(jd0.atoms(s.Function)):
        if f.func.__name__=='a':jd0=jd0.subs(f,1)
    t,x,y,z,yy=s.symbols('x0 x y z y5',real=True);metric4=s.diag(1,-s.exp(2*H*t),-s.exp(2*H*t),-s.exp(2*H*t));_,R4,E4=curvature(metric4,[t,x,y,z])
    sigmaD=s.solve(A5*jd0+A4*E4[0,0]+sg/2,sg)[0]
    local_sigma=s.sympify(old['E1_local_distribution']['warp_sigma_if_covering_jump_minus_2k'],locals={'A5':A5,'k_w':k})
    K=s.symbols('K');bulk_constraint=6*(H**2-K**2)+6*k**2
    Hsq=s.solve(bulk_constraint.subs(K,-sg/(12*A5)),H**2)[0]
    emit('backgrounds',{'delta_Einstein_cover':jd0,'fourD_Einstein_00':E4[0,0],'DGP_sigma_of_H':sigmaD,'DGP_flat_sigma':sigmaD.subs(H,0),'DGP_roots_sigma0':s.solve(sigmaD,H),'RS_sigma_flat':local_sigma,'RS_H_squared':Hsq,'RS_H_squared_tension_shift':s.factor(Hsq.subs(sg,local_sigma+ds)),'circle_face_tensions':[local_sigma,-local_sigma],'flat_circle_tensions':[local_sigma.subs(k,0),-local_sigma.subs(k,0)],'H_units':'inverse length; physical Hubble rate is c H','normalization':{'A5':c**4/(16*s.pi*G5),'A4':c**4/(16*s.pi*G4),'r_c':A4/(2*A5)}})
    # Flat 5D parent GammaGamma Hessian in temporal gauge at timelike momentum.
    et=s.diag(1,-1,-1,-1,-1);pp=[1,0,0,0,0];vs=s.symbols('h0:10');pairs=[(i,j) for i in range(1,5) for j in range(i,5)];hh=s.zeros(5)
    for v,(i,j) in zip(vs,pairs):hh[i,j]=v;hh[j,i]=v
    ga=[[[et[a,a]*(pp[b]*hh[a,d]+pp[d]*hh[a,b]-pp[a]*hh[b,d])/2 for d in range(5)] for b in range(5)] for a in range(5)]
    LEH=sum(et[m,m]*sum(ga[a][m][m]*ga[b][a][b]-ga[a][m][b]*ga[b][m][a] for a in range(5) for b in range(5)) for m in range(5));HH=s.hessian(LEH,vs);Tv=s.Matrix(s.symbols('T0:10'));response=HH.inv()*Tv
    i0=pairs.index((1,1));ii=pairs.index((2,2));traceweight=s.simplify(s.diff(response[i0],Tv[ii])/(s.diff(response[i0],Tv[i0])-s.diff(response[i0],Tv[ii])))
    emit('bulk_parent_tensor_structure',{'parent_GammaGamma_quadratic':s.expand(LEH),'Hessian_temporal_gauge':HH,'inverse_source_response':response,'trace_weight_from_inverse':traceweight,'scope':'Conserved-source coefficient is obtained by inversion of the 5D EH quadratic form; pure longitudinal gauge pieces are omitted from the brane response.'})
    # TT operator directly from the warped parent metric; spatial h_xy with arbitrary t,z,y.
    aw=s.Function('a')(yy);b=s.Function('b')(t,z,yy);g=s.diag(aw**2,-aw**2,-aw**2,-aw**2,-1);h=s.zeros(5);h[1,2]=h[2,1]=-aw**2*b
    ge=linear_einstein(g,h,[t,x,y,z,yy]);La=s.symbols('Lambda5');TT=s.simplify((ge[1,2]+La*h[1,2]).subs({s.diff(aw,yy,2):k**2*aw,s.diff(aw,yy):-k*aw,La:-6*k*k})/aw**2)
    emit('TT_parent_operator',{'linearized_Einstein_plus_Lambda_xy':TT,'coefficient_b_tt':s.diff(TT,s.diff(b,t,2)),'coefficient_b_yy':s.diff(TT,s.diff(b,yy,2)),'coefficient_b_y':s.diff(TT,s.diff(b,yy))})
    P=s.symbols('p',positive=True);Y=s.symbols('Y',nonnegative=True);u=s.symbols('u',positive=True);f0=s.exp(-P*Y)
    action=s.simplify(2*s.integrate(A5*(s.diff(f0,Y)**2+P**2*f0**2)/2,(Y,0,s.oo))+A4*P**2/2)
    tt_kernel=s.diff(action*s.Symbol('amplitude')**2,s.Symbol('amplitude'),2)
    xx=s.symbols('x',positive=True);F=2/s.pi*(s.sin(xx)*s.Ci(xx)+s.cos(xx)*(s.pi/2-s.Si(xx)))
    rows=[]
    for rr in cfg['dgp_r_over_rc']:
        numeric,err=quad(lambda q:1/(q+1),0,np.inf,weight='sin',wvar=rr,epsabs=1e-11,limlst=400)
        si,ci=sici(rr);closed=2/np.pi*(np.sin(rr)*ci+np.cos(rr)*(np.pi/2-si))
        rows.append({'r_over_rc':rr,'F_quadrature':2/np.pi*numeric,'F_CiSi':float(closed),'quad_abs_error':err,'Phi_over_G4M_c2r':-4/3*closed,'Psi_over_Phi':.5})
    emit('DGP_response',{'full_cover_TT_boundary_action_per_amplitude_squared':action,'TT_boundary_Hessian':tt_kernel,'metric_kernel':-1/tt_kernel,'trace_weight':traceweight,'static_F':F,'small_x_limit':s.limit(F,xx,0,dir='+'),'large_x_xF_limit':2/s.pi,'Phi':'-4 G4br M F(r/rc)/(3 c^2 r)','Psi':'Phi/2','quadratures':rows,'linear_scope':'Unscreened linear response only; no nonlinear Vainshtein completion has been evaluated.'})
    # Normal displacement from the geometric Israel variation. K trace = 4K + Box xi.
    boxxi,Ts=s.symbols('Box_xi Ttrace');trace_eq=2*A5*(boxxi-4*boxxi)-Ts/2
    xi_box=s.solve(trace_eq,boxxi)[0];bend=-2*k*xi_box/P**2
    zarg=P/k;fwarp=s.exp(2*k*Y)*s.besselk(2,zarg*s.exp(k*Y))/s.besselk(2,zarg)
    fd=s.diff(fwarp,Y).subs(Y,0).subs(s.besselk(3,zarg),s.besselk(1,zarg)+4/zarg*s.besselk(2,zarg));fd=s.simplify(fd)
    rsK=s.simplify(1/(2*A5*fd));zero=s.simplify(-k/(A5*P**2));trzero=s.simplify(zero*traceweight+bend/Ts)
    moment=s.integrate(2*A5*s.exp(-2*k*Y),(Y,0,s.oo));G_eff=s.simplify(c**4/(16*s.pi*moment))
    rsrows=[]
    for rr in cfg['rs_kr']:
        def ratio(q):return 0. if q==0 else float(kve(0,q)/kve(1,q))
        integ,err=quad(ratio,0,np.inf,weight='sin',wvar=rr,epsabs=2e-11,limlst=500,limit=300)
        dp=4*integ/(3*np.pi);ds_=2*integ/(3*np.pi)
        rsrows.append({'kr':rr,'K0_K1_sine_integral':integ,'quad_abs_error':err,'delta_Phi':dp,'delta_Psi':ds_,'leading_delta_Phi':2/(3*rr**2),'leading_delta_Psi':1/(3*rr**2),'Psi_over_Phi':(1+ds_)/(1+dp)})
    emit('RS_response',{'normal_displacement_trace_equation':trace_eq,'Box_xi':xi_box,'induced_bending_metric_etaT':bend/Ts,'normalized_bulk_mode':fwarp,'normal_derivative_at_brane':fd,'TT_brane_kernel':rsK,'zero_mode_kernel':zero,'zero_mode_TT_etaT_coefficient':s.simplify(zero*traceweight),'combined_zero_mode_etaT_coefficient':trzero,'combined_etaT_relative_to_T':s.simplify(trzero/zero),'zero_mode_EH_coefficient':moment,'G4':G_eff,'quadratures':rsrows,'KK_kernel_identity':s.Eq(s.besselk(2,zarg),s.besselk(0,zarg)+2/zarg*s.besselk(1,zarg))})
    # Principal boundary-bending sign from the exact geometric Gauss and traced junction equations.
    dK,dR=s.symbols('delta_K delta_R');gauss=dR-6*ep*H*dK;trace=-6*A5*dK+A4*dR-Ts/2;tr=s.expand(trace.subs(dR,s.solve(gauss,dR)[0]));beta=s.simplify(s.diff(tr,dK)/(-6*A5));Zpi=s.simplify(3*A4*beta)
    # Independent dS radial TT mode: separated Euler equation follows the same tensor parent.
    power,mass=s.symbols('radial_power mass_squared');radialpoly=power*(power+3)*H**2+mass;juncpoly=power*H+rc*mass;massbranches=s.solve(radialpoly.subs(power,s.solve(juncpoly,power)[0]),mass)
    emit('bending_branches',{'Gauss_linearization':gauss,'traced_junction':trace,'eliminated_trace':tr,'beta_from_geometry':beta,'pi_normalization':'pi=xi/r_c in the principal, short-wavelength boundary reduction','Zpi_in_half_Zpi_dpi_squared':Zpi,'flat_Zpi':Zpi.subs(H,0),'self_accelerating_Zpi':s.simplify(Zpi.subs({ep:1,H:2*A5/A4})),'dS_TT_radial_polynomial':radialpoly,'dS_TT_boundary_polynomial':juncpoly,'dS_discrete_mass_branches':massbranches,'self_accelerating_discrete_mass':[s.simplify(v.subs(rc,1/H)) for v in massbranches],'qualification':'Zpi is the local principal boundary kinetic coefficient, not an all-momentum isolated scalar action. At H r_c=1 the brane-displacement and spin-2 helicity-0 sectors are degenerate and mix. The negative principal direction diagnoses a ghost; no singular diagonalization is used as a finite normalization.'})
    # Modulus: substitute a variable inter-face distance into the actual 5D metric.
    zz=s.symbols('zeta',real=True);d=s.Function('d')(t);a4=s.Function('a4')(t);warp=s.exp(-2*k*d*zz)
    gm=s.diag(warp,-warp*a4**2,-warp*a4**2,-warp*a4**2,-d**2)
    _,Rm,_=curvature(gm,[t,x,y,z,zz]);dens=s.simplify(2*A5*d*s.exp(-4*k*d*zz)*a4**3*(Rm+12*k*k))
    # Isolate derivative terms; potential and distributional tensions cancel at the tuned values.
    derivs=[s.diff(d,t),s.diff(d,t,2),s.diff(a4,t),s.diff(a4,t,2)]
    potential=dens.subs({v:0 for v in derivs});kin=s.expand(dens-potential);integrated=s.simplify(s.integrate(kin,(zz,0,1)))
    # Integrate second derivatives by parts algebraically in x0.
    pd2=s.diff(integrated,s.diff(d,t,2));pa2=s.diff(integrated,s.diff(a4,t,2))
    first=s.simplify(integrated-pd2*s.diff(d,t,2)-pa2*s.diff(a4,t,2)-s.diff(pd2,t)*s.diff(d,t)-s.diff(pa2,t)*s.diff(a4,t))
    F=s.simplify(pa2/(6*a4**2))
    # Jordan R action integrated by parts gives -6 F a a'^2 -6 F' a^2 a' d'.
    KJ=s.simplify(s.diff(first,s.diff(d,t),2)/(2*a4**3));Fp=s.diff(F,d);Z=s.simplify(2*KJ+3*Fp**2/F);g_d=s.simplify(Fp/(2*F));strength=s.simplify(4*F*g_d**2/Z)
    h5=s.symbols('H5',positive=True);ambient={d:h5};Gtensor=s.simplify(c**4/(16*s.pi*F));omvar=s.symbols('Omega_rad',positive=True)
    emit('radion_from_parent',{'metric':gm,'R5_modulus':Rm,'smooth_bulk_derivative_density':kin,'integrated_derivative_parent':integrated,'first_derivative_parent':first,'F_R4':F,'Jordan_K_dprime_squared':KJ,'Einstein_frame_Z_d':Z,'trace_coupling_before_canonical_normalization':g_d,'canonical_trace_coupling':g_d/s.sqrt(Z),'mass_squared':0,'mass_reason':'The tuned potential is independent of the modulus; no stabilization potential exists in the supplied action.','G_tensor':Gtensor,'scalar_relative_strength':strength,'Phi_factor':1+strength,'Psi_factor':1-strength,'Psi_over_Phi':s.simplify((1-strength)/(1+strength)),'flat_limit':{'F':s.limit(F.subs(ambient),k,0,dir='+'),'Z_d':s.limit(Z.subs(ambient),k,0,dir='+'),'relative_strength':s.limit(strength.subs(ambient),k,0,dir='+')},'large_separation_limit_strength':s.limit(strength.subs(d,h5),h5,s.oo),'scope':'Two-derivative massless modulus effective action; static factors describe zero-mode/radion long-range response, not the full massive KK tower at r comparable to the compactification scale.'})
if __name__=='__main__':main()
