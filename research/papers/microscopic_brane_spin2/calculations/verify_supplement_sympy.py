#!/usr/bin/env python3
"""Saved-kernel verification and additional analytic/dimensional consequences."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import *
import sympy as s
R=s.Rational;rows=[]
def ck(id,v,kind='algebraic',neg=False):
 v=s.simplify(v);rows.append({'id':id,'value':str(v),'category':kind,'negative_control':neg,'ok':bool(v!=0 if neg else v==0)})
def main():
 inp,out=cli();guarded();root=Path(__file__).resolve().parents[1]
 data=read(root/MEAS/'paper4_stage1c_tensor.json')
 # Independent root formula compared against the full saved reduced kernels.
 k,w,rho,lam,KB,gam,KR,KRic,alpha,ct,Lam,b1,b2,Me=s.symbols('k omega rho_E lambda_E K_B gamma_B K_R K_Ric alpha_HL c_2 Lambda_HL beta_1 beta_2 M_eff2')
 lHL=s.Symbol('lambda_HL')
 targets={'C1':{'tensor_doublet':KB*(1+gam)*k*k/rho+KRic*k**4/(4*rho),'vector_doublet':KB*k*k/(2*rho),'scalar':(lam-1)/(rho*(3*lam-1))*(KB*(1-gam)*k*k+(2*KR+3*KRic/4)*k**4)},'C2':{'tensor_doublet':ct**2*k*k*(1+b2*k*k/Lam**2),'scalar':ct**2*(lHL-1)/(3*lHL-1)*((2-alpha)*k*k/alpha+(8*b1+3*b2)*k**4/Lam**2)}}
 for cls,modes in targets.items():
  for name,target in modes.items():
   kernel=s.sympify(data['helicity'][cls+'_modes'][name]['kernel']);ck(cls+'-saved-kernel-'+name,kernel.subs(w**2,target))
  mat=s.Matrix([[s.sympify(v) for v in row] for row in data['parents_and_axis_hessians'][cls+'_H']])
  subst={v:R(3,2) for v in mat.free_symbols};subst.update({w:5,k:2,lam:R(1,5),lHL:R(1,5),alpha:R(1,2)})
  ck(cls+'-full-rank',mat.subs(subst).rank()-(6 if cls=='C1' else 7),'structural')
 r,b,m,GN,M,c,al=s.symbols('r b m GN M c al',positive=True);x=s.symbols('x',real=True)
 # Exact line integral gives K0, whose derivative yields the deflection K1.
 ck('C2-Bessel-deflection',s.diff(s.besselk(0,m*b),b)+m*s.besselk(1,m*b))
 n=s.symbols('n',real=True);rr=s.sqrt(b*b+x*x)
 # Derive the point-drain index integral before differentiating impact parameter.
 delay=s.integrate((R(1,2)*(1+x*x/rr**2)+n/2)/rr**4,(x,-s.oo,s.oo))
 ck('D1-ray-four',-s.diff(delay,b)-3*s.pi*(5+4*n)/(16*b**4))
 # The m=1 delay has an irrelevant divergent constant; differentiate before integrating.
 index=(R(1,2)*(1+x*x/rr**2)+n/2)/rr
 ck('D1-ray-one',s.integrate(-s.diff(index,b),(x,-s.oo,s.oo))-(2+n)/b)
 # Metric common cone from the inverse ADM metric, to first perturbative order.
 e,Phi,Psi,h,Nk,kn=s.symbols('e Phi Psi h Nk kn');om=c*kn*(1+e*(Phi+Psi-h/2))-e*Nk
 cone=(om+e*Nk)**2-(1+2*e*Phi)*c*c*kn*kn*(1+2*e*Psi-e*h)
 ck('probe-common-cone',s.diff(cone,e).subs(e,0))
 # Positive static vector vs opposite-sign constraint exchange.
 aa,j,K=s.symbols('aa j K',nonzero=True)
 ck('sign-vector-elimination',(-K*aa**2/2+j*aa).subs(aa,j/K)-j*j/(2*K))
 ck('sign-shift-elimination',(K*aa**2/2+j*aa).subs(aa,-j/K)+j*j/(2*K))
 # Threshold functions independently differentiated against their defining lower limit.
 mu,L=s.symbols('mu L',positive=True);xx=mu*mu/(L*L)
 vals=[(L**4*s.exp(-xx)-mu*mu*L*L*s.exp(-xx)+mu**4*s.expint(1,xx))/2,L*L*s.exp(-xx)-mu*mu*s.expint(1,xx),s.expint(1,xx)]
 for i,v in enumerate(vals):ck('E2-threshold-'+str(i),s.diff(v,L)-2*L**(3-2*i)*s.exp(-xx))
 # Dimension terms cover all displayed parent sectors and response families.
 # Euler--Maclaurin from sphere eigenvalues/degeneracies; no saved coefficient is the left-hand side.
 t,l,xis=s.symbols('heat_t l xis',positive=True)
 spectra={}
 for name,deg,eig,norm,target in [('S2',2*l+1,l*(l+1),t,[1,R(1,3),R(1,15)]),('S4',(l+1)*(l+2)*(2*l+3)/6,l*(l+3),6*t*t,[1,2,R(29,15)])]:
  fun=deg*s.exp(-t*eig)
  u=s.Symbol('spectral_u',positive=True);inverse=s.solve(eig-u,l)[-1]
  transformed=s.simplify(fun.subs(l,inverse)*s.diff(inverse,u))
  integral=s.integrate(transformed,(u,0,s.oo))
  em=integral+fun.subs(l,0)/2-sum(s.bernoulli(2*j)/s.factorial(2*j)*s.diff(fun,l,2*j-1).subs(l,0) for j in range(1,4))
  expansion=s.series(norm*em,t,0,3).removeO().expand();spectra[name]=expansion
  ck('E2-spectrum-'+name+'-full',s.series(norm*em-sum(target[j]*t**j for j in range(3)),t,0,3).removeO())
  for j in range(3):ck('E2-spectrum-'+name+'-'+str(j),expansion.coeff(t,j)-target[j])
 for name,expr,target in [('S2xR2',spectra['S2'],[1,s.Rational(1,3),s.Rational(1,15)]),('S2xS2',spectra['S2']**2,[1,s.Rational(2,3),s.Rational(11,45)]),('S4xi',s.exp(-12*xis*t)*spectra['S4'],[1,2-12*xis,s.Rational(29,15)-24*xis+72*xis**2])]:
  ex=s.series(expr,t,0,3).removeO().expand()
  ck('E2-spectrum-'+name+'-full',s.series(expr-sum(target[j]*t**j for j in range(3)),t,0,3).removeO())
  for j in range(3):ck('E2-spectrum-'+name+'-'+str(j),ex.coeff(t,j)-target[j])
 # The same leading-integral construction must detect wrong degeneracy AND eigenvalue normalization.
 deg=(l+1)*(l+2)*(2*l+3)/6;eig=l*(l+3)
 for name,dd,ee in [('degeneracy',2*deg,eig),('eigenvalue',deg,2*eig)]:
  inv=s.solve(ee-u,l)[-1];fun=dd*s.exp(-t*ee)
  integral=s.integrate(s.simplify(fun.subs(l,inv)*s.diff(inv,u)),(u,0,s.oo))
  leading=s.expand(6*t*t*integral)
  for j,expected in enumerate([1,2]):
   ck('control-S4-'+name+'-'+str(j),leading.coeff(t,j)-expected,'mutation',True)
   rows[-1]['corruption']='Double S4 '+name+' before integrating the spectral density'
 # Offset degeneracies expose fractional powers invisible to integer coefficients.
 for name,deg,eig,norm,target in [('S4',(l+1)*(l+2)*(2*l+1)/6,l*(l+3),6*t*t,1+2*t+R(29,15)*t*t),('S2',2*l+3,l*(l+1),t,1+t/3+t*t/15)]:
  fun=deg*s.exp(-t*eig);inv=s.solve(eig-u,l)[-1]
  integral=s.integrate(s.simplify(fun.subs(l,inv)*s.diff(inv,u)),(u,0,s.oo))
  em=integral+fun.subs(l,0)/2-sum(s.bernoulli(2*j)/s.factorial(2*j)*s.diff(fun,l,2*j-1).subs(l,0) for j in range(1,4))
  residual=s.series(norm*em-target,t,0,3).removeO().expand()
  heat_root=s.Symbol('heat_root',positive=True)
  witness=s.expand(residual.subs(t,heat_root**2)).coeff(heat_root,1)/s.sqrt(s.pi)
  ck('control-'+name+'-half-integer',witness,'mutation',True)
  rows[-1].update(corruption='Offset '+name+' degeneracy linear factor by two',full_series_residual=str(residual),witness='coefficient of heat_t^(1/2), divided by sqrt(pi)')
 dims={'rho':(1,-3,0,0),'v':(0,1,-1,0),'u':(0,1,0,0),'grad':(0,-1,0,0),'dt':(0,0,-1,0),'elastic':(1,-1,-2,0),'Irot':(1,-1,0,0),'Krot':(1,1,-2,0),'theta':(0,0,0,0),'rhopsi':(1,-1,0,0),'psi':(0,0,0,0),'omega':(0,0,-1,0),'muEM':(1,1,0,-2),'epsEM':(-1,-3,2,2),'W':(0,-1,0,1),'c':(0,1,-1,0),'A':(1,1,-2,0),'A5':(1,0,-2,0),'B':(1,3,-2,0),'R':(0,-2,0,0),'phi':(0,2,-1,0),'sigma':(1,-3,-1,0),'kappaQ':(0,4,-2,0),'rhoE':(1,-1,0,0),'KB':(1,1,-2,0),'KR':(1,3,-2,0),'Me':(1,-1,0,0),'density':(1,-1,-2,0),'G':(-1,3,-2,0),'mass':(1,0,0,0),'r':(0,1,0,0),'hbar':(1,2,-1,0),'Lambda':(0,-1,0,0),'Pi':(1,0,-1,-1),'qvac':(1,-3,0,0),'chi':(-1,5,-2,0),'E':(1,2,-2,0),'J':(1,2,-1,0)}
 terms=[('elastic-kinetic',{'rho':1,'v':2}),('elastic-strain',{'elastic':1,'grad':2,'u':2}),('Cosserat-time',{'Irot':1,'dt':2}),('Cosserat-space',{'Krot':1,'grad':2}),('scalar-time',{'rhopsi':1,'dt':2}),('scalar-space',{'rhopsi':1,'c':2,'grad':2}),('scalar-mass',{'rhopsi':1,'omega':2}),('W-time',{'muEM':1,'W':2,'dt':2}),('W-space',{'epsEM':-1,'W':2,'grad':2}),('C1-electric',{'rhoE':1,'dt':2}),('C1-magnetic',{'KB':1,'grad':2}),('C1-curvature',{'KR':1,'grad':4}),('C2-kinetic',{'Me':1,'dt':2}),('C2-gradient',{'Me':1,'c':2,'grad':2}),('fluid-symplectic',{'rho':1,'phi':1,'dt':1}),('fluid-source',{'sigma':1,'phi':1}),('quantum-pressure',{'kappaQ':1,'grad':2,'rho':1}),('Hamilton-Pi',{'Pi':2,'muEM':-1}),('Hamilton-advection',{'v':1,'Pi':1,'W':1,'grad':1}),('EH',{'A':1,'R':1}),('Weyl',{'B':1,'R':2}),('q-susceptibility',{'chi':1,'qvac':2})]
 corrupt={'rho':(1,-2,0,0),'elastic':(1,2,-2,0),'Irot':dims['rho'],'Krot':dims['elastic'],'rhopsi':dims['rho'],'muEM':dims['epsEM'],'epsEM':dims['muEM'],'rhoE':dims['density'],'KB':dims['rhoE'],'KR':dims['KB'],'Me':dims['A5'],'sigma':dims['rho'],'kappaQ':(0,2,-2,0),'Pi':(0,-3,0,1),'v':(0,1,-2,0),'A':dims['B'],'B':dims['A'],'chi':(1,-5,2,0)}
 for id,term in terms:
  def dim(table):return [sum(R(pow)*table[name][i] for name,pow in term.items()) for i in range(4)]
  got=dim(dims);target=(1,-1,-2,0)
  ck('dim-parent-'+id,sum((got[i]-target[i])**2 for i in range(4)),'dimensional')
  name=next(iter(term));bad=corrupt[name];table=dict(dims);table[name]=bad;invalid=dim(table)
  ck('dim-parent-negative-'+id,sum((invalid[i]-target[i])**2 for i in range(4)),'dimensional',True)
  rows[-1].update(corrupted_input=name,original_dimensions=list(dims[name]),mutated_dimensions=list(bad),target_dimensions=list(target))
 write(out,{'engine':'SymPy','version':s.__version__,'scope':'Saved Hessian kernels are inputs; independently evaluated spectra, analytic transforms and term dimensions.','checks':rows})
 print(json.dumps({'checks':len(rows),'failed':[x['id'] for x in rows if not x['ok']]}))
 if not all(x['ok'] for x in rows):raise SystemExit(1)
if __name__=='__main__':main()
