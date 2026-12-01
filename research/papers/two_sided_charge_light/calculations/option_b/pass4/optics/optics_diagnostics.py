"""New Pass 4 eigen/modal diagnostics; not a frozen-data-only reduction.

Cartesian matrices reproduce the declared archived edge Hamiltonian. The
fitted-sharp matrices reproduce its uniform packet preparation. This module
does not evolve a two-dimensional PDE or modify any prior result.
"""
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy import sparse, linalg
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq
from scipy.integrate import quad


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def row(obj, test):
    return next(r for r in obj['rows'] if r.get('test') == test)


def complex_json(a):
    a = np.asarray(a)
    return {'real': a.real.tolist(), 'imag': a.imag.tolist()}


class Continuum:
    def __init__(self, cfg):
        self.C, self.rho, self.Ib, self.H = (cfg[k] for k in ('C', 'rho', 'I_b', 'H0'))
        self.omega0 = np.sqrt(self.C / self.Ib)
        self.omega = cfg['omega_ratio'] * self.omega0
        self.k0 = self.wave(self.omega, self.H)
        self.lam = 2 * np.pi / self.k0

    def wave(self, omega, H):
        C, rho, Ib = self.C, self.rho, self.Ib
        mb = -C * Ib * omega**2 / (C - Ib * omega**2)
        def fun(k):
            p2 = rho * omega**2 / C - k*k
            if p2 >= 0:
                p = np.sqrt(p2); term = p * np.tan(p * H / 2)
            else:
                p = np.sqrt(-p2); term = -p * np.tanh(p * H / 2)
            return C * term - mb * np.sqrt(k*k - rho * omega**2 / mb)
        lo = omega * np.sqrt(rho / C) * (1 + 1e-10)
        return brentq(fun, lo, 4*lo, xtol=1e-16)

    def group(self, omega, H, relative_step=1e-4):
        e = relative_step
        return 2*e*omega / (self.wave(omega*(1+e), H) - self.wave(omega*(1-e), H))

    def delay(self, omega, delta, W, xstart, detector, relative_step=1e-4):
        base = 1/self.group(omega, self.H, relative_step)
        return quad(lambda x: 1/self.group(omega, self.H*(1-delta*np.exp(-.5*(x/W)**2)), relative_step)-base,
                    xstart, detector, epsabs=2e-6, epsrel=2e-9, limit=150)


class CartesianGuide:
    def __init__(self, cfg, assignment='interval_average'):
        self.cfg = cfg
        self.cont = Continuum(cfg)
        self.C, self.rho, self.Ib, self.H = (cfg[k] for k in ('C','rho','I_b','H0'))
        self.nx, self.nw, self.ell = cfg['Nx'], cfg['Nw'], cfg['layer_width']
        self.W = cfg['width_wavelengths'] * self.cont.lam
        self.L = cfg['domain_widths'] * self.W
        self.dx = self.L / self.nx
        self.w = np.linspace(-cfg['w_max'], cfg['w_max'], self.nw)
        self.dw = self.w[1]-self.w[0]
        self.x = (np.arange(self.nx)-self.nx//2)*self.dx
        self.vw = np.full(self.nw,self.dw); self.vw[[0,-1]] *= .5
        lo=self.w-self.vw/2; hi=self.w+self.vw/2
        lo[0]=self.w[0]; hi[0]=self.w[0]+self.dw/2
        lo[-1]=self.w[-1]-self.dw/2; hi[-1]=self.w[-1]
        def primitive(d):
            if self.ell == 0: return np.maximum(d,0.)
            t=np.clip(d/self.ell+.5,0.,1.)
            return self.ell*(t**6-3*t**5+2.5*t**4)+np.maximum(d-self.ell/2,0.)
        def fraction(low,high):
            H=self.H
            return np.clip((primitive(high-H/2)-primitive(low-H/2)+primitive(-low-H/2)-primitive(-high-H/2))/(high-low),0.,1.)
        self.fx=fraction(lo,hi)
        self.fw=fraction(self.w[:-1],self.w[1:])
        if assignment != 'interval_average':
            raise ValueError('A changed phase assignment requires its own explicit approved implementation')
        self.assignment=assignment
        self.ix=np.flatnonzero(self.fx>1e-12); self.iw=np.flatnonzero(self.fw>1e-12)
        nr=len(self.ix)+len(self.iw)
        self.m=np.r_[self.rho*self.vw,self.Ib*self.vw[self.ix]*self.fx[self.ix],self.Ib*self.dw*self.fw[self.iw]]
        self.Dw=sparse.diags([-np.ones(self.nw-1)/self.dw,np.ones(self.nw-1)/self.dw],[0,1],shape=(self.nw-1,self.nw)).tocsr()
        self.Ex=sparse.coo_matrix((np.ones(len(self.ix)),(self.ix,np.arange(len(self.ix)))),shape=(self.nw,nr)).tocsr()
        self.Ew=sparse.coo_matrix((np.ones(len(self.iw)),(self.iw,len(self.ix)+np.arange(len(self.iw)))),shape=(self.nw-1,nr)).tocsr()

    def matrix(self,k):
        g=(np.exp(1j*k*self.dx)-1)/self.dx
        gx=sparse.eye(self.nw,format='csr')*g
        Kuu=self.C*(gx.conj().T@sparse.diags(self.vw)@gx+self.Dw.T@self.Dw*self.dw)
        Kut=-self.C*(gx.conj().T@sparse.diags(self.vw*self.fx)@self.Ex+self.Dw.T@sparse.diags(self.dw*self.fw)@self.Ew)
        Ktt=self.C*sparse.diags(np.r_[self.vw[self.ix]*self.fx[self.ix],self.dw*self.fw[self.iw]])
        return sparse.bmat([[Kuu,Kut],[Kut.conj().T,Ktt]],format='csc')

    def unpack(self,v):
        tx=np.zeros(self.nw,complex); tw=np.zeros(self.nw-1,complex)
        tx[self.ix]=v[self.nw:self.nw+len(self.ix)]
        tw[self.iw]=v[self.nw+len(self.ix):]
        return v[:self.nw],tx,tw

    def profile(self,v):
        u,tx,tw=self.unpack(v)
        kinetic=self.m*abs(v)**2
        total=float(kinetic.sum())
        core=abs(self.w)<=self.H/4
        return {'normal_coordinate':self.w.tolist(), 'normal_edge_coordinate':((self.w[:-1]+self.w[1:])/2).tolist(),
                'U':complex_json(u), 'theta_x':complex_json(tx), 'theta_w':complex_json(tw),
                'mass_norm':total, 'U_inertia_density':(self.rho*self.vw*abs(u)**2/total).tolist(),
                'theta_x_inertia_density':(self.Ib*self.vw*self.fx*abs(tx)**2/total).tolist(),
                'theta_w_inertia_density':(self.Ib*self.dw*self.fw*abs(tw)**2/total).tolist(),
                'core_U_inertia_fraction':float(np.sum(self.rho*self.vw[core]*abs(u[core])**2)/total),
                'U_peak_normal_coordinate':float(self.w[np.argmax(abs(u))]),
                'reference_inertia_fraction':float(kinetic[self.nw:].sum()/total)}

    def selected(self,k,include_profile=False):
        K=self.matrix(k)
        vals,vecs=eigsh(K,k=6,M=sparse.diags(self.m),sigma=(.48435*k)**2,which='LM',tol=1e-11,v0=np.ones(len(self.m)))
        core=abs(self.w)<=self.H/4
        fractions=np.sum(self.rho*self.vw[core,None]*abs(vecs[:self.nw][core,:])**2,axis=0)/np.sum(self.m[:,None]*abs(vecs)**2,axis=0)
        pick=int(np.argmax(fractions)); ev=float(vals[pick]); v=vecs[:,pick]/vecs[self.nw//2,pick]
        diag={'k':float(k),'omega2':ev,'omega':float(np.sqrt(ev)),
              'candidate_omega2':vals.tolist(),'candidate_core_inertia_fractions':fractions.tolist(),'selected_candidate':pick,
              'residual':float(np.linalg.norm(K@v-ev*self.m*v)/np.linalg.norm(K@v)),
              'mass_norm':float(np.sum(self.m*abs(v)**2))}
        if include_profile: diag['profile']=self.profile(v)
        return np.sqrt(ev),v,diag

    def census(self,k):
        K=self.matrix(k)
        vals,vecs=linalg.eigh(K.toarray(),np.diag(self.m))
        core=abs(self.w)<=self.H/4
        fractions=np.sum(self.rho*self.vw[core,None]*abs(vecs[:self.nw][core,:])**2,axis=0)
        norm=np.sum(self.m[:,None]*abs(vecs)**2,axis=0)
        return {'k':float(k),'coordinate_count':len(self.m),'omega2':vals.tolist(),
                'core_U_inertia_fractions':(fractions/norm).tolist(),
                'reference_inertia_fractions':(np.sum(self.m[self.nw:,None]*abs(vecs[self.nw:,:])**2,axis=0)/norm).tolist(),
                'U_peak_normal_coordinates':self.w[np.argmax(abs(vecs[:self.nw,:]),axis=0)].tolist(),
                'scope':'Full finite-dimensional generalized spectrum at fixed k; not a continuum density limit'}

    def energies(self,U,V,tx,zx,tw,zw):
        gx=(np.roll(U,-1,axis=0)-U)/self.dx
        gw=np.diff(U,axis=1)/self.dw
        kinetic=.5*self.rho*self.dx*self.vw[None,:]*V*V
        ex=.5*self.C*self.dx*self.vw[None,:]*((1-self.fx)*gx*gx+self.fx*(gx-tx)**2)+.5*self.Ib*self.dx*self.vw[None,:]*self.fx*zx*zx
        ew=.5*self.C*self.dx*self.dw*((1-self.fw)*gw*gw+self.fw*(gw-tw)**2)+.5*self.Ib*self.dx*self.dw*self.fw*zw*zw
        nodal=kinetic+(ex+np.roll(ex,1,axis=0))/2
        nodal[:,:-1]+=ew/2; nodal[:,1:]+=ew/2
        return nodal,kinetic,ex,ew


class SharpGuide:
    """Uniform fitted-sharp packet eigenproblem; no fitted propagation here."""
    def __init__(self,cfg):
        self.cfg=cfg; self.cont=Continuum(cfg)
        self.C,self.rho,self.Ib,self.H=(cfg[k] for k in ('C','rho','I_b','H0'))
        self.nx,self.nw=cfg['Nx'],cfg['Nw']
        self.W=cfg['width_wavelengths']*self.cont.lam; self.L=cfg['domain_widths']*self.W; self.dx=self.L/self.nx
        self.w=np.linspace(-cfg['w_max'],cfg['w_max'],self.nw); self.dw=self.w[1]-self.w[0]
        centers=(self.w[:-1]+self.w[1:])/2; bulk=abs(centers)>self.H/2; self.nb=int(bulk.sum())
        vw=np.full(self.nw,self.dw); vw[[0,-1]]*=.5
        self.m=np.r_[self.rho*vw,np.full(2*self.nb,self.Ib*self.dw)]
        self.Av=sparse.diags([np.ones(self.nw-1)/2,np.ones(self.nw-1)/2],[0,1],shape=(self.nw-1,self.nw)).tocsr()
        self.Dv=sparse.diags([-np.ones(self.nw-1)/self.dw,np.ones(self.nw-1)/self.dw],[0,1],shape=(self.nw-1,self.nw)).tocsr()
        ib=np.flatnonzero(bulk)
        self.E=sparse.coo_matrix((np.ones(self.nb),(ib,np.arange(self.nb))),shape=(self.nw-1,self.nb)).tocsr()

    def selected(self,k):
        phase=np.exp(1j*k*self.dx); bx=(phase-1)/self.dx*self.Av; bw=(phase+1)/2*self.Dv
        kuu=self.C*self.dw*(bx.conj().T@bx+bw.conj().T@bw)
        kut=-self.C*self.dw*sparse.hstack([bx.conj().T@self.E,bw.conj().T@self.E])
        K=sparse.bmat([[kuu,kut],[kut.conj().T,self.C*self.dw*sparse.eye(2*self.nb)]],format='csc')
        vals,vecs=eigsh(K,k=1,M=sparse.diags(self.m),sigma=(.48435*k)**2,which='LM',tol=1e-11,v0=np.ones(len(self.m)))
        v=vecs[:,0]/vecs[self.nw//2,0]; ev=float(vals[0]); om=np.sqrt(ev)
        return om,v,{'k':float(k),'omega':float(om),'omega2':ev,'mass_norm':float(np.sum(self.m*abs(v)**2)),
                     'residual':float(np.linalg.norm(K@v-ev*self.m*v)/np.linalg.norm(K@v))}
