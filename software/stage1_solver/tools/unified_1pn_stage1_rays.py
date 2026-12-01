"""Live substrate-time Hamiltonian rays and explicitly assigned clock responses."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,quad

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ar=ap.parse_args();cfg=json.loads(ar.input.read_text());rows=[];alpha=cfg['alpha_H'];b1=2/alpha;b2=4/alpha**2-15/(4*alpha);pp=b1*b1/(2*b2-b1*b1);cc=b1/pp
 def emit(test,**kw):
  rr={'test':test,**kw};rows.append(rr);print(json.dumps(rr),flush=True)
 for model in ['unmatched','coscaled','T2_lin']:
  def index(u):
   if model=='T2_lin':return 1+2*u,2.
   n=np.sqrt(1-2*alpha+2*alpha*(1+cc*u)**pp)
   return n,alpha*pp*cc*(1+cc*u)**(pp-1)/n
  for bover in cfg['impact_over_rs']:
   b=2*cfg['GM']/cfg['c']**2*bover;X=cfg['endpoint_over_b']*b;ustart=cfg['GM']/(np.hypot(X,b)*cfg['c']**2);nstart=index(ustart)[0]
   for refinement in [1,2]:
    y0=[-X,b,nstart,0.]
    def fun(t,y):
     xx=y[:2];p=y[2:];r=np.linalg.norm(xx);u=cfg['GM']/(r*cfg['c']**2);n,du=index(u);mag=np.linalg.norm(p);grad=-du*u*xx/r**2
     return np.r_[cfg['c']*p/(n*mag),cfg['c']*mag*grad/n**2]
    def done(t,y):return y[0]-X
    done.terminal=True;done.direction=1
    sol=solve_ivp(fun,[0,4*X/cfg['c']],y0,method='DOP853',rtol=cfg['rtol']/refinement**2,atol=cfg['atol']/refinement**2,max_step=b/(8*refinement*cfg['c']),events=done,dense_output=True)
    ts=np.linspace(0,sol.t[-1],600);ys=sol.sol(ts).T
    hs=np.array([cfg['c']*np.linalg.norm(y[2:])/index(cfg['GM']/(np.linalg.norm(y[:2])*cfg['c']**2))[0] for y in ys]);err=float(np.max(np.abs(hs/cfg['c']-1)))
    last=ys[-1];bend=-np.arctan2(last[3],last[2]);delay=float(sol.t[-1]-2*X/cfg['c']);straight=quad(lambda x:(index(cfg['GM']/(np.hypot(x,b)*cfg['c']**2))[0]-1)/cfg['c'],-X,X,epsabs=1e-10)[0]
    u=cfg['GM']/(b*cfg['c']**2);h=(1+cc*u)**-pp;speed=1/index(u)[0]
    if model=='unmatched':clock={'atomic':1.,'cavity_fixed_length':speed,'throat_fixed_radius':speed,'alpha_em':1/speed,'impedance':1/speed,'mass':1.}
    elif model=='coscaled':clock={'atomic':h**(-1.5*alpha)*speed**2,'cavity':speed/h**(.5*alpha),'throat':speed/h**(.5*alpha),'alpha_em':1.,'impedance':1.,'mass':h**(-1.5*alpha),'a0':h**(1.5*alpha)/speed}
    else:clock={'atomic':1-u,'cavity':1-u,'throat':1-u,'alpha_em':1.,'impedance':1.,'mass_coordinate':1+3*u,'a0_coordinate':1-u}
    emit('ray',model=model,b_over_rs=bover,refinement=refinement,b=b,endpoint_x=X,deflection=float(bend),first_order_finite_endpoint_deflection=4*cfg['GM']/(b*cfg['c']**2)*X/np.hypot(X,b),delay=delay,straight_index_delay=straight,first_order_Shapiro=4*cfg['GM']/cfg['c']**3*np.arcsinh(X/b),hamiltonian_relative_error=err,endpoint_y=float(last[1]),clock_at_radius_b=clock,clock_slope_per_Phi_over_c2={k:float((v-1)/(-u)) for k,v in clock.items() if k in ['atomic','cavity','throat','cavity_fixed_length','throat_fixed_radius']},scope='Finite endpoints and finite impact strength; geometric path delay retained. Five-exponent tuning is local 1PN, not exact higher-order clock equality. No dynamic substrate time rescaling.')
    ar.output.write_text(json.dumps({'config':cfg,'rows':rows},indent=2)+'\n')
    if not sol.success or not len(sol.t_events[0]) or err>cfg['conservation_limit']:raise RuntimeError('Ray conservation/endpoint stop after raw emission')
 out={'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(ar.input.read_bytes()).hexdigest(),'base_commit':cfg['base_commit'],'config':cfg,'rows':rows};ar.output.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
