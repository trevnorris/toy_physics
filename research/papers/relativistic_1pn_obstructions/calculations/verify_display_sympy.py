#!/usr/bin/env python3
"""Remaining display derivations, paired implementation of the author's construction."""
import argparse,json,hashlib
from pathlib import Path
import sympy as s
from sympy.printing.mathematica import mathematica_code

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();cfg=json.loads(Path(a.input).read_text());rows=[]
 def emit(key,v):rows.append({'id':key,'kind':'exact','expression':mathematica_code(s.simplify(v))})
 # Radial jets through fourth transverse order implement the spatial TT projector.
 x,y,rr=s.symbols('x y rr',real=True,positive=True);eps=s.Symbol('eps');rho=s.sqrt(rr**2+eps*(x*x+y*y))
 f0,f1,f2,f3,f4=s.symbols('f0 f1 f2 f3 f4');delta=s.series(rho-rr,eps,0,3).removeO()
 jet=s.series(f0+f1*delta+f2*delta**2/2,eps,0,3).removeO().subs(eps,1)
 dxx=s.diff(jet,x,2).subs({x:0,y:0});dxxxx=s.diff(jet,x,4);dxxyy=s.diff(jet,x,2,y,2)
 emit('display.tt_second',dxx);emit('display.tt_fourth',(dxxxx+s.diff(jet,y,4)-2*dxxyy)/4)
 emit('display.tt_polar',f0-2*dxx+(dxxxx+s.diff(jet,y,4)-2*dxxyy).subs({f1:f3,f2:f4})/4)
 # The original Foster-Jacobson alpha2 form and its compact representation.
 c1,c2,c3,c4=s.symbols('c1 c2 c3 c4');c13=c1+c3;c14=c1+c4;c123=c1+c2+c3
 al1=-8*(c3*c3+c1*c4)/(2*c1-c1*c1+c3*c3)
 published=(2*c13-c14)**2/(c123*(2-c14))-(12*c3*c13+2*c1*c14*(1-2*c14)+(c1*c1-c3*c3)*(4-6*c13+7*c14))/((2-c14)*(2*c1-c1*c1+c3*c3))
 compact=al1/2-(c1+2*c3-c4)*(2*c1+3*c2+c3+c4)/(c123*(2-c14))
 emit('display.aether_original_alpha2',published);emit('display.aether_form_difference',published-compact)
 emit('display.aether_vector_speed',(2*c1-c1*c1+c3*c3)/(2*c14*(1-c13)));emit('display.aether_scalar_speed',c123*(2-c14)/(c14*(1-c13)*(2+c13+3*c2)))
 # Stationary closed-stress identity: product rule supplies the boundary term.
 xyz=s.symbols('x y z');tt=s.Matrix(3,3,lambda i,j:s.Function('T'+str(i)+str(j))(*xyz))
 for j in range(3):
  emit('display.laue_product'+str(j),sum(s.diff(xyz[j]*tt[i,0],xyz[i])-xyz[j]*s.diff(tt[i,0],xyz[i]) for i in range(3)))
 # Conditional density and clock normalization; equations remain in substrate t.
 nn,cc=s.symbols('nn cc',positive=True);px,py,pz=s.symbols('px py pz');pp=s.Matrix([px,py,pz]);hray=cc*s.sqrt(pp.dot(pp))/nn
 for j in range(3):emit('display.ray_velocity'+str(j),s.diff(hray,pp[j]))
 emit('display.ray_speed2',sum(s.diff(hray,q)**2 for q in pp))
 # Pair-to-relative coefficients for declared EIH/scalar-tensor actions.
 ma,mb,ka,kb,kn,kd,nu=s.symbols('ma mb ka kb kn kd nu');mass=ma+mb;mu=ma*mb/mass;vx,vy,vz=s.symbols('vx vy vz');v=s.Matrix([vx,vy,vz]);v1=mb/mass*v;v2=-ma/mass*v
 pair=ka*(v1.dot(v1)+v2.dot(v2))+kb*v1.dot(v2)+kn*v1[2]*v2[2]
 b=s.diff(pair,vx,2)/2;c=(s.diff(pair,vz,2)-s.diff(pair,vx,2))/2
 emit('display.metric_B',b);emit('display.metric_C',c)
 # Dimensionless equivalent follows from nu=m1 m2/M^2.
 emit('display.metric_B_residual',b-(ka*(1-2*ma*mb/mass**2)-kb*ma*mb/mass**2))
 emit('display.metric_C_residual',c+kn*ma*mb/mass**2)
 # Soundness of no-phi^2 vertex and no cubic field term is explicit in the model.
 phi,phidot,gradphi,gg,cs=s.symbols('phi phidot gradphi gg cs');field=(phidot**2/cs**2-gradphi**2)/(8*s.pi*gg)
 emit('display.scalar_field_cubic',s.diff(field,gradphi,3))
 # Constant density projection and two-face energy do not follow from units alone.
 bface,udot=s.symbols('bface udot');emit('display.face_energy',bface*udot**2/2+bface*(-udot)**2/2)
 # On-shell radial Jacobian, Gaussian source form factor and explicit linearization.
 ca,om,sig,k=s.symbols('ca om sig k',positive=True)
 shell=k**2/s.diff(ca**2*k**2-om**2,k)
 emit('display.phase_space',4*s.pi*shell.subs(k,om/ca))
 emit('display.gaussian_power',s.exp(-sig**2*k**2).subs(k,om/ca))
 th,hh0,eta,kl,lam,rho,lapeta=s.symbols('th hh0 eta kl lam rho lapeta');eps=s.Symbol('eps')
 linear=-th*eps*lapeta+kl*eps*eta+lam*eps*rho/(hh0+eps*eta)
 emit('display.slab_linear',s.diff(linear,eps).subs(eps,0))
 emit('display.screening_length2',s.solve(th*s.Symbol('invell2')-kl,s.Symbol('invell2'))[0]**(-1))
 uu=s.Symbol('uu');emit('display.coord_mass',s.series((1+uu)**2/(1-uu),uu,0,2).removeO());emit('display.clock_tau',s.series(s.sqrt(1-2*uu),uu,0,2).removeO())
 fsc,trans,contrast,budget=s.symbols('fsc trans contrast budget');eff=fsc*trans/(1-fsc+fsc*trans)
 emit('display.wep_inversion',s.solve(eff*contrast-budget,fsc)[0]);emit('display.cassini_inversion',s.solve(2*eff-budget,fsc)[0])
 sA,sB=s.symbols('sA sB');emit('display.charge_difference',(1-2*sA)-(1-2*sB))
 audit={k:s.Rational(v) for k,v in cfg['observation_audit_inputs'].items()}
 emit('display.J1738_symmetric',(abs(audit['J1738_mean'])+audit['z']*audit['J1738_plus'])/audit['J1738_GR'])
 emit('display.J1738_loss',(audit['z']*audit['J1738_minus']-audit['J1738_mean'])/audit['J1738_GR'])
 ds,c13=s.symbols('ds c13');inverse=s.solve(1/(1-c13)-(1+ds)**2,c13)[0];linear=s.diff(inverse,ds).subs(ds,0)*ds
 for key,speedshift in [('c13_upper',audit['GW_upper']),('c13_chosen_lower',-audit['Cherenkov_chosen']),('c13_published_lower',-audit['Cherenkov_published'])]:emit('display.'+key,linear.subs(ds,speedshift))
 out={'engine':'SymPy','version':s.__version__,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(Path(a.input).read_bytes()).hexdigest(),'complete':True,'rows':rows};Path(a.output).write_text(json.dumps(out,indent=2)+'\n');print(len(rows))
if __name__=='__main__':main()
