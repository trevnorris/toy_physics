"""Direct 3D spectral carrier PDE plus mobile constrained Gaussian mouths.
Velocity-Verlet RATTLE. Fourier zero mode is removed by a
uniform compensating return source. All times are substrate times.
The width is held in this test of the stipulated constant-M_body translation EOM.
"""
import argparse,json,hashlib,time
from pathlib import Path
import numpy as np
from zero_pn_effective_m2 import pair_state


class Wave:
    def __init__(self,cfg,decl):
        self.cfg=cfg;self.rho=cfg['rho_3'];self.cs=cfg['c_s'];self.drop=cfg['delta_phi'];self.L=cfg['L'];self.V=self.L**3;self.N=cfg['N'];self.h=cfg['dt'];self.z=cfg['rim_ratio']
        group=next(g for g in decl['groups'] if g['rim_ratio']==self.z);self.iso=group['isolated'];self.R0=np.array([r['R'] for r in self.iso]);self.Miso=np.array([r['M'] for r in self.iso]);self.G=group['isolated'][0]['G_eff'];self.R=self.R0.copy()
        d=cfg['separation'];self.X=np.array([[-d*self.Miso[1]/self.Miso.sum(),0.,0.],[d*self.Miso[0]/self.Miso.sum(),0.,0.]])
        if cfg['radius_preparation']=='relaxed_then_held':self.R=pair_state(self.R0,d,self.z,self.rho,self.drop)['R']
        a=2*np.pi*self.rho*self.drop**2;self.B=(1+self.z)*a*self.R0**2;self.Erim=self.z*a*self.R;self.Eint=self.B/self.R;self.Mbody=2*self.Erim/(3*cfg['c_w']**2)+4*self.Eint/(3*cfg['c_gamma']**2)
        speed=cfg['initial_relative_tangent_speed'];self.v=np.array([[0.,-speed*self.Mbody[1]/self.Mbody.sum(),0.],[0.,speed*self.Mbody[0]/self.Mbody.sum(),0.]])
        self.axes=[2*np.pi*np.fft.fftfreq(self.N,d=self.L/self.N),2*np.pi*np.fft.fftfreq(self.N,d=self.L/self.N),2*np.pi*np.fft.rfftfreq(self.N,d=self.L/self.N)]
        self.k=[self.axes[0][:,None,None],self.axes[1][None,:,None],self.axes[2][None,None,:]];self.k2=self.k[0]**2+self.k[1]**2+self.k[2]**2
        self.inv=np.zeros_like(self.k2);np.divide(1.,self.k2,out=self.inv,where=self.k2>0)
        weights=np.full(len(self.axes[2]),2.);weights[0]=1.;self.sqrtw=np.sqrt(weights)[None,None,:]
        self.g=[np.exp(-.5*(R/np.sqrt(np.pi))**2*self.k2)*self.sqrtw for R in self.R]
        for g in self.g:g[0,0,0]=0.
        self.b=self.kernels(self.X);self.J=np.array([[self.inner(self.b[i],self.b[j]*self.inv) for j in range(2)] for i in range(2)])
        self.qstat=np.linalg.solve(self.J,np.full(2,self.drop));self.phi=(self.qstat[0]*self.b[0]+self.qstat[1]*self.b[1])*self.inv;self.p=np.zeros_like(self.phi)
        self.forcegrad=self.gradients(self.b,self.phi);self.D=self.rho*self.qstat;self.iterations=[]
        # Independent static finite-box versus open Gaussian-capacity comparisons.
        Jinf=np.diag(1/(4*np.pi*self.R));Jinf[0,1]=Jinf[1,0]=1/(4*np.pi*d);qinf=np.linalg.solve(Jinf,np.full(2,self.drop));self.Finf=self.rho*qinf.prod()/(4*np.pi*d*d)
        self.static_box_force=self.D[:,None]*self.forcegrad
        self.static_info=dict(J_box=self.J.tolist(),J_infinite_far_gaussian=Jinf.tolist(),D_static_box=self.D.tolist(),D_static_infinite=(self.rho*qinf).tolist(),static_force_box=self.static_box_force.tolist(),static_force_infinite=self.Finf,box_force_ratio_to_open=self.static_box_force[0,0]/self.Finf,held_widths=self.R.tolist(),M_body=self.Mbody.tolist(),M_isolated=self.Miso.tolist(),uniform_return_mass_rate=float(-self.D.sum()),zero_mode='Removed: PDE source is sum q_i*(f_i-1/V), with a uniform compensating return. Mean-zero phase gauge. No production return closure is inferred.')
    def inner(self,a,b):return float(np.vdot(a,b).real/self.V)
    def kernels(self,X):
        out=[]
        for i in range(2):
            ex=[np.exp(-1j*self.axes[j]*X[i,j]) for j in range(3)]
            out.append(self.g[i]*ex[0][:,None,None]*ex[1][None,:,None]*ex[2][None,None,:])
        return out
    def gradients(self,b,phi):
        result=[]
        for bi in b:
            z=np.conj(bi)*phi
            result.append([-float(np.sum(z.imag*k)/self.V) for k in self.k])
        return np.array(result)
    def gram(self,b,grad):
        mat=np.array([[self.cs**2/self.rho*self.inner(b[i],b[j]) for j in range(2)] for i in range(2)])
        mat+=np.diag(np.sum(grad*grad,axis=1)/self.Mbody)
        return mat
    def instantaneous(self):
        grad=self.gradients(self.b,self.phi);pg=self.gradients(self.b,self.p);lap=-self.k2*self.phi
        rhs=[]
        for i in range(2):
            kv=self.k[0]*self.v[i,0]+self.k[1]*self.v[i,1]+self.k[2]*self.v[i,2]
            curvature=-float(np.sum((np.conj(self.b[i])*self.phi).real*kv*kv)/self.V)
            rhs.append(self.cs**2*self.inner(self.b[i],lap)+2*self.v[i]@pg[i]+curvature)
        D=np.linalg.solve(self.gram(self.b,grad),-np.array(rhs));acc=D[:,None]*grad/self.Mbody[:,None]
        return D,acc
    def step(self):
        h=self.h;oldb=self.b;oldgrad=self.forcegrad;xfree=self.X+h*self.v
        afree=self.phi+h*self.p-h*h/2*self.cs**2*self.k2*self.phi
        df=[h*h/2*self.cs**2/self.rho*b for b in oldb]
        dx=h*h/2*oldgrad/self.Mbody[:,None];lam=self.D.copy();residual=None
        for it in range(self.cfg['newton_iterations']):
            xn=xfree+dx*lam[:,None];an=afree+lam[0]*df[0]+lam[1]*df[1];bn=self.kernels(xn)
            residual=np.array([self.inner(b,an)-self.drop for b in bn])
            gradn=self.gradients(bn,an)
            if np.max(np.abs(residual))<self.cfg['constraint_tolerance']:break
            Jac=np.array([[self.inner(bn[i],df[j]) for j in range(2)] for i in range(2)])+np.diag(np.sum(gradn*dx,axis=1))
            lam-=np.linalg.solve(Jac,residual)
        else:
            print(json.dumps(dict(test='raw_constraint_failure',residual=residual.tolist(),multipliers=lam.tolist())),flush=True)
            raise RuntimeError('Position constraint Newton solve did not converge')
        pn=self.p-h/2*self.cs**2*self.k2*(self.phi+an)+h/2*self.cs**2/self.rho*(lam[0]*oldb[0]+lam[1]*oldb[1]);vn=self.v+h/2*lam[:,None]*oldgrad/self.Mbody[:,None]
        gd=np.array([self.inner(bn[i],pn)+gradn[i]@vn[i] for i in range(2)]);endlam=np.linalg.solve(self.gram(bn,gradn),-2*gd/h)
        pn+=h/2*self.cs**2/self.rho*(endlam[0]*bn[0]+endlam[1]*bn[1]);vn+=h/2*endlam[:,None]*gradn/self.Mbody[:,None]
        self.phi=an;self.p=pn;self.X=xn;self.v=vn;self.b=bn;self.forcegrad=gradn;self.D=endlam;self.iterations.append(it+1)
        return float(np.max(np.abs(residual)))
    def observe(self,t):
        D,acc=self.instantaneous();self.D=D
        Hfield=.5*self.rho/self.V*(np.vdot(self.p,self.p).real/self.cs**2+np.sum(self.k2*np.abs(self.phi)**2));Tbody=.5*np.sum(self.Mbody[:,None]*self.v*self.v);Pbody=np.sum(self.Mbody[:,None]*self.v,axis=0);z=(np.conj(self.p)*self.phi).imag;Pfield=self.rho/(self.cs**2*self.V)*np.array([np.sum(z*k) for k in self.k]);P=Pbody+Pfield
        g=np.array([self.inner(b,self.phi)-self.drop for b in self.b]);gd=np.array([self.inner(self.b[i],self.p)+self.forcegrad[i]@self.v[i] for i in range(2)])
        r=self.X[1]-self.X[0];d=np.linalg.norm(r);n=r/d;radial=acc@n;trans=acc-radial[:,None]*n
        Jinf=np.diag(1/(4*np.pi*self.R));Jinf[0,1]=Jinf[1,0]=1/(4*np.pi*d);qi=np.linalg.solve(Jinf,np.full(2,self.drop));Fopen=self.rho*qi.prod()/(4*np.pi*d*d)
        Jcurrent=np.array([[self.inner(self.b[i],self.b[j]*self.inv) for j in range(2)] for i in range(2)])
        qs=np.linalg.solve(Jcurrent,np.full(2,self.drop));static_phi=(qs[0]*self.b[0]+qs[1]*self.b[1])*self.inv
        static_force=self.rho*qs[:,None]*self.gradients(self.b,static_phi)
        local_mass=self.Mbody+self.rho*qs*qs*np.diag(Jcurrent)/(3*self.cs**2)
        return dict(t=t,X=self.X.tolist(),velocity=self.v.tolist(),D=D.tolist(),acceleration=acc.tolist(),radial_acceleration=radial.tolist(),transverse_acceleration=trans.tolist(),d=d,mean_drop_residual=g.tolist(),velocity_constraint_residual=gd.tolist(),T_body=float(Tbody),E_field=float(Hfield),E_rim_int=float(np.sum(self.Erim+self.Eint)),E_total=float(Tbody+Hfield+np.sum(self.Erim+self.Eint)),P_body=Pbody.tolist(),P_field=Pfield.tolist(),P_total=P.tolist(),G_from_a1=float(d*d*radial[0]/self.Miso[1]),G_from_a2=float(-d*d*radial[1]/self.Miso[0]),isolated_G=self.G,open_held_static_force=float(Fopen),open_held_a_with_isolated_masses=[float(Fopen/self.Miso[0]),float(-Fopen/self.Miso[1])],static_box_force_at_current_positions=static_force.tolist(),static_box_a_with_isolated_masses=(static_force/self.Miso[:,None]).tolist(),local_self_dressed_mass=local_mass.tolist(),static_box_a_with_local_self_dressing=(static_force/local_mass[:,None]).tolist(),local_mass_scope='Adiabatic self-field benchmark only; mutual kinetic response and retarded intake response remain in the live PDE.')


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args();cfg=json.loads(args.input.read_text());pin=Path(cfg['prediction_manifest']);decl=json.loads(pin.read_text());start=time.monotonic();wave=Wave(cfg,decl);rows=[]
    def emit(**row):rows.append(row);print(json.dumps(row),flush=True)
    emit(test='preparation',**wave.static_info,N=cfg['N'],L=cfg['L'],dx=cfg['L']/cfg['N'],dt=cfg['dt'],time_end=cfg['time_end'],maximum_mode_omega_dt=float(cfg['dt']*cfg['c_s']*np.sqrt(wave.k2.max())),conservative_initial_cross_image_path_time=(cfg['L']-cfg['separation'])/cfg['c_s'],method='Odd-grid rFFT Galerkin modes, velocity-Verlet RATTLE source/body constraints; no assigned carrier mass.')
    if cfg['dt']*cfg['c_s']*np.sqrt(wave.k2.max())>=2:raise ValueError('Explicit wave integrator stability limit exceeded')
    emit(test='state',**wave.observe(0.));steps=int(round(cfg['time_end']/cfg['dt']));maxres=0.
    for it in range(steps):
        maxres=max(maxres,wave.step())
        if (it+1)%cfg['observe_every']==0 or it+1==steps:
            state=wave.observe((it+1)*cfg['dt']);emit(test='state',**state)
            # Raw state precedes numerical validity guards. No force/energy target is asserted.
            if not np.isfinite(state['E_total']):raise FloatingPointError('Nonfinite wave state')
    states=[r for r in rows if r['test']=='state'];E0=states[0]['E_total'];P0=np.array(states[0]['P_total'])
    emit(test='summary',maximum_energy_change=max(abs(r['E_total']-E0) for r in states),maximum_total_momentum_change=max(float(np.linalg.norm(np.array(r['P_total'])-P0)) for r in states),maximum_position_constraint_residual=maxres,maximum_newton_iterations=max(wave.iterations),elapsed_seconds=time.monotonic()-start)
    result=dict(config=cfg,predeclaration_sha256=hashlib.sha256(pin.read_bytes()).hexdigest(),source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),rows=rows)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
