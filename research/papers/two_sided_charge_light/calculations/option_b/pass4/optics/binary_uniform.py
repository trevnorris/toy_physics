#!/usr/bin/env python3
"""Authorized binary phase-assignment control on the archived Cartesian stencil.

The local positive Hamiltonian is (rho V^2 + C[(1-f)|grad U|^2
+ f|grad U-theta|^2] + I_b f theta_dot^2)/2 with directional edge fractions.
The prior interval averaging is replaced by binary classification at each
directional interval midpoint. Exact interface points belong to the brane.
The stencil, inertia laws, packet selection, midpoint integration and flux
bookkeeping remain the archived implementation. This is a new coefficient-law
ablation, not a face translation under the original interval-average law.
Implicit midpoint evolves all reference coordinates. Flux is evaluated at the
same midpoint from the Hamiltonian with half-edge energy assigned to each node.
Run through scripts/s11c_guarded_run.py. No numerical physics target assertions.
"""
import argparse, hashlib, json, sys
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu, eigsh
from scipy.optimize import brentq
from scipy.integrate import quad
from binary_diagnostics import binary_fraction


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    if a.output.exists():raise SystemExit('Refusing to replay or overwrite a control output')
    cfg=json.loads(a.input.read_text());rows=[]
    parent=(a.input.parent/cfg['parent_source']).resolve()
    dependencies={name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() for name in ['binary_diagnostics.py','optics_diagnostics.py']}
    provenance={'status':'author-written post-baseline supplement; not yet independently reviewed','baseline':'3b9e18415017f3dcdee0f21771ab17ce8290fef8','input_sha256':hashlib.sha256(a.input.read_bytes()).hexdigest(),'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'parent_source':cfg['parent_source'],'parent_source_sha256':hashlib.sha256(parent.read_bytes()).hexdigest(),'dependency_sha256':dependencies,'phase_assignment':'Directional interval midpoint: f=1 for abs(midpoint)>H0/2; f=0 including equality. Changed coefficient quadrature, not unchanged-law alignment.'}
    def save():
        a.output.parent.mkdir(parents=True,exist_ok=True)
        tmp=a.output.with_suffix('.json.partial');tmp.write_text(json.dumps({'config':cfg,'post_baseline_provenance':provenance,'rows':rows},indent=2)+'\n');tmp.replace(a.output)
    def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
    emit(test='post_baseline_provenance',**provenance)
    if provenance['parent_source_sha256']!=cfg['parent_source_sha256']:save();raise RuntimeError('Archived parent source changed')
    if cfg['layer_width']!=0 or cfg['thin_fraction']!=0 or cfg['phase_assignment']!='binary_midpoint':save();raise RuntimeError('Invalid binary uniform-control configuration')
    C=cfg['C'];rho=cfg['rho'];Ib=cfg['I_b'];H0=cfg['H0'];ell=cfg['layer_width'];omega0=np.sqrt(C/Ib);omega=cfg['omega_ratio']*omega0
    def analytic(w,H):
        mb=-C*Ib*w*w/(C-Ib*w*w)
        def fun(k):
            p2=rho*w*w/C-k*k
            if p2>=0:p=np.sqrt(p2);tr=p*np.tan(p*H/2)
            else:p=np.sqrt(-p2);tr=-p*np.tanh(p*H/2)
            return C*tr-mb*np.sqrt(k*k-rho*w*w/mb)
        lo=w*np.sqrt(rho/C)*(1+1e-10)
        return brentq(fun,lo,4*lo,xtol=1e-16)
    def group(H):
        e=1e-4;return 2*e*omega/(analytic(omega*(1+e),H)-analytic(omega*(1-e),H))
    k0=analytic(omega,H0);cg=group(H0);lam=2*np.pi/k0;W=cfg['width_wavelengths']*lam;L=cfg['domain_widths']*W
    nx=cfg['Nx'];nw=cfg['Nw'];dx=L/nx;wm=cfg['w_max'];w=np.linspace(-wm,wm,nw);dw=w[1]-w[0];x=(np.arange(nx)-nx//2)*dx;xe=x+dx/2;we=(w[:-1]+w[1:])/2
    vw=np.full(nw,dw);vw[[0,-1]]*=.5;lo=w-vw/2;hi=w+vw/2;lo[0]=w[0];hi[0]=w[0]+dw/2;lo[-1]=w[-1]-dw/2;hi[-1]=w[-1]
    xstart=-cfg['start_widths']*W;tend=(cfg['start_widths']+cfg['end_widths'])*W/cg;steps=int(np.ceil(tend/cfg['dt']));dt=tend/steps;h=dt/2;den=1+h*h*C/Ib
    Hx=H0*(1-cfg['thin_fraction']*np.exp(-.5*(x/W)**2));Hxe=H0*(1-cfg['thin_fraction']*np.exp(-.5*(xe/W)**2))
    def primitive(d):
        if ell==0:return np.maximum(d,0.)
        t=np.clip(d/ell+.5,0.,1.)
        return ell*(t**6-3*t**5+2.5*t**4)+np.maximum(d-ell/2,0.)
    def fraction(low,high,H):
        return np.clip((primitive(high-H/2)-primitive(low-H/2)+primitive(-low-H/2)-primitive(-high-H/2))/(high-low),0.,1.)
    fx=binary_fraction(lo[None,:],hi[None,:],Hxe[:,None]);fw=binary_fraction(w[:-1][None,:],w[1:][None,:],Hx[:,None])
    star=1-cfg['omega_ratio']**2
    emit(test='setup',name=cfg['name'],Nx=nx,Nw=nw,L=L,dx=dx,dw=dw,W=W,wavelength=lam,omega=omega,omega0=omega0,analytic_cg=cg,dt=dt,steps=steps,time_end=tend,thin_fraction=cfg['thin_fraction'],layer_width=ell,layer_width_over_dw=ell/dw,f_star=star,physical_continuous_profile_crosses_fstar=False,geometry='Binary phase at each directional interval midpoint; abs(midpoint)<=H0/2 is brane, strict exterior is bulk',zero_width_caveat='Zero mixed coefficients come from changed phase assignment, not simultaneous alignment under the old staggered interval averages; same Cartesian stencil, not the fitted-sharp solver',phase_assignment=cfg['phase_assignment'],fx_interface_point_value=0.,solver='full live-reference implicit midpoint',flux='same-Hamiltonian midpoint power with half of each edge energy at each endpoint',time='substrate t',outer_boundary='free normal traction; periodic longitudinal boundary')
    for channel,arr,coord in [('fx',fx,w),('fw',fw,we)]:
        layers=[]
        for j in range(arr.shape[1]):
            mn=float(arr[:,j].min());mx=float(arr[:,j].max())
            if mx-mn>1e-12:layers.append({'w':float(coord[j]),'min':mn,'max':mx,'fstar_straddled_along_x':bool(mn<star<mx),'closest_sample_distance':float(np.min(abs(arr[:,j]-star)))})
        emit(test='fraction_geometry',channel=channel,partial_edges=int(np.sum((arr>1e-12)&(arr<1-1e-12))),nearest_fstar_distance=float(np.min(abs(arr-star))),varying_layers=layers,scope='Along-x continuous averaged-fraction crossing inferred from extrema, separately from physical normal grading; finite samples need not equal f_star.')
    tie=np.flatnonzero(abs(w)==H0/2)
    near=np.flatnonzero(abs(abs(we)-H0/2)<=dw/2)
    emit(test='phase_assignment_geometry',nominal_thickness=H0,
         fx_brane_normal_measure=float(np.sum(vw*(1-fx[0]))),fw_brane_normal_measure=float(dw*np.sum(1-fw[0])),
         fx_bulk_normal_measure=float(np.sum(vw*fx[0])),fw_bulk_normal_measure=float(dw*np.sum(fw[0])),
         fx_brane_two_dimensional_measure=float(dx*np.sum(vw[None,:]*(1-fx))),fw_brane_two_dimensional_measure=float(dx*dw*np.sum(1-fw)),
         prior_interval_average_fx_brane_normal_measure=float(np.sum(vw*(1-fraction(lo,hi,H0)))),
         prior_interval_average_fw_brane_normal_measure=float(dw*np.sum(1-fraction(w[:-1],w[1:],H0))),
         tangential_interface_coordinates=w[tie].tolist(),tangential_interface_fractions=fx[0,tie].tolist(),
         nearest_normal_midpoints=we[near].tolist(),nearest_normal_fractions=fw[0,near].tolist(),
         scope='Declared directional coefficient measures, not a continuum effective thickness. Binary tie assignment can change one directional measure by one grid spacing relative to interval averaging.')
    save()
    if np.any((fx!=0)&(fx!=1)) or np.any((fw!=0)&(fw!=1)):raise RuntimeError('Invalid supplied binary coefficient assignment')
    Dx=sparse.coo_matrix((np.tile([-1/dx,1/dx],nx),(np.repeat(np.arange(nx),2),np.stack((np.arange(nx),(np.arange(nx)+1)%nx),axis=1).ravel())),shape=(nx,nx)).tocsr()
    Dw=sparse.diags([-np.ones(nw-1)/dw,np.ones(nw-1)/dw],[0,1],shape=(nw-1,nw)).tocsr();Gx=sparse.kron(Dx,sparse.eye(nw),format='csr');Gw=sparse.kron(sparse.eye(nx),Dw,format='csr')
    vx=np.tile(vw,(nx,1))*dx;vwedge=np.full((nx,nw-1),dx*dw);mU=rho*vx
    ax=C*vx*((1-fx)+fx/den);aw=C*vwedge*((1-fw)+fw/den)
    A=sparse.diags(mU.ravel())+h*h*(Gx.T@sparse.diags(ax.ravel())@Gx+Gw.T@sparse.diags(aw.ravel())@Gw)
    solve=splu(A.tocsc()).solve;del A,Gx,Gw,Dx,ax,aw
    # The uniform reference of the same width defines the same packet preparation.
    f0x=binary_fraction(lo,hi,H0);f0w=binary_fraction(w[:-1],w[1:],H0);ix=np.flatnonzero(f0x>1e-12);iw=np.flatnonzero(f0w>1e-12);nr=len(ix)+len(iw)
    mf=np.r_[rho*vw,Ib*vw[ix]*f0x[ix],Ib*dw*f0w[iw]]
    Ex=sparse.coo_matrix((np.ones(len(ix)),(ix,np.arange(len(ix)))),shape=(nw,nr)).tocsr();Ew=sparse.coo_matrix((np.ones(len(iw)),(iw,len(ix)+np.arange(len(iw)))),shape=(nw-1,nr)).tocsr()
    def eigen(k):
        g=(np.exp(1j*k*dx)-1)/dx;gx=sparse.eye(nw,format='csr')*g
        Kuu=C*(gx.conj().T@sparse.diags(vw)@gx+Dw.T@Dw*dw)
        Kut=-C*(gx.conj().T@sparse.diags(vw*f0x)@Ex+Dw.T@sparse.diags(dw*f0w)@Ew)
        Ktt=C*sparse.diags(np.r_[vw[ix]*f0x[ix],dw*f0w[iw]])
        K=sparse.bmat([[Kuu,Kut],[Kut.conj().T,Ktt]],format='csc')
        vals,vecs=eigsh(K,k=6,M=sparse.diags(mf),sigma=(.48435*k)**2,which='LM',tol=1e-11,v0=np.ones(len(mf)))
        core=abs(w)<=H0/4
        fractions=np.sum(rho*vw[core,None]*abs(vecs[:nw][core,:])**2,axis=0)/np.sum(mf[:,None]*abs(vecs)**2,axis=0)
        pick=int(np.argmax(fractions));ev=float(vals[pick]);v=vecs[:,pick];anchor=v[nw//2];v=v/anchor
        thx=np.zeros(nw,complex);thw=np.zeros(nw-1,complex);thx[ix]=v[nw:nw+len(ix)];thw[iw]=v[nw+len(ix):]
        residual=float(np.linalg.norm(K@v-ev*mf*v)/np.linalg.norm(K@v))
        diag={'k':float(k),'omega2':ev,'candidate_omega2':vals.tolist(),'candidate_core_inertia_fractions':fractions.tolist(),'selected_candidate':pick,'residual':residual}
        return np.sqrt(ev),v[:nw],thx,thw,diag
    freq=np.fft.fftfreq(nx,d=dx)*2*np.pi;packetwidth=cfg['packet_wavelengths']*lam;arrays=[np.zeros((nx,n),complex) for n in [nw,nw,nw,nw,nw-1,nw-1]];eigenrows=[]
    for j,k in enumerate(freq):
        if k<=0 or abs(k-k0)*packetwidth>5.5:continue
        om,u,tx,tw,d=eigen(k);eigenrows.append(d);amp=np.exp(-.5*((k-k0)*packetwidth)**2)*np.exp(-1j*k*(xstart+L/2))
        for arr,v in zip(arrays,[u,-1j*om*u,tx,-1j*om*tx,tw,-1j*om*tw]):arr[j]=amp*v;arr[-j]=np.conj(amp*v)
    U,V,tx,zx,tw,zw=[np.fft.ifft(arr,axis=0).real for arr in arrays];del arrays
    eg=1e-4;omlo,*_,dlo=eigen(k0*(1-eg));omhi,*_,dhi=eigen(k0*(1+eg));gridcg=(omhi-omlo)/(2*eg*k0)
    emit(test='initial_eigenmode',grid_cg=float(gridcg),analytic_cg=cg,packet_width=packetwidth,spectral_modes=len(eigenrows),max_eigen_residual=max(d['residual'] for d in eigenrows),selection='maximum core-U inertia fraction among six eigenmodes nearest (0.48435 k)^2; deterministic v0; fixed for every width',modal_records=eigenrows,group_probe_records=[dlo,dhi]);save()
    def gradients(u):return (np.roll(u,-1,axis=0)-u)/dx,np.diff(u,axis=1)/dw
    def adj(ex,ew):
        ans=(np.roll(ex,1,axis=0)-ex)/dx;ans[:,:-1]-=ew/dw;ans[:,1:]+=ew/dw;return ans
    def energy(u,v,tx,zx,tw,zw):
        gx,gw=gradients(u)
        ex=.5*C*vx*((1-fx)*gx*gx+fx*(gx-tx)**2)+.5*Ib*vx*fx*zx*zx
        ew=.5*C*vwedge*((1-fw)*gw*gw+fw*(gw-tw)**2)+.5*Ib*vwedge*fw*zw*zw
        en=.5*mU*v*v+(ex+np.roll(ex,1,axis=0))/2;en[:,:-1]+=ew/2;en[:,1:]+=ew/2
        eb=.5*np.sum(mU*v*v*fx)+np.sum(.5*C*vx*fx*(gx-tx)**2+.5*Ib*vx*fx*zx*zx)+np.sum(.5*C*vwedge*fw*(gw-tw)**2+.5*Ib*vwedge*fw*zw*zw)
        return en,float(eb)
    def flux(vm,gx,gw,txm,twm):
        px=-C*np.sum(vw[None,:]*(gx-fx*txm)*(vm+np.roll(vm,-1,axis=0))/2,axis=1)
        pw=-C*dx*np.sum((gw-fw*twm)*(vm[:,:-1]+vm[:,1:])/2,axis=0)
        return px,pw
    ref=int(np.argmin(abs(xe+cfg['detector_widths']*W)));det=int(np.argmin(abs(xe-cfg['detector_widths']*W)))
    bottom=int(np.argmin(abs(we+cfg['flux_w'])));top=int(np.argmin(abs(we-cfg['flux_w'])))
    boundary=abs(x)>.9*L/2;central=abs(x)<W;cumulative=np.zeros(4);moments=np.zeros(2);negative=np.zeros(2);lastpower=np.zeros(4);E0=None;half=None;emax=lmax=fmax=bmax=0.
    pred=quad(lambda zz:1/group(H0*(1-cfg['thin_fraction']*np.exp(-.5*(zz/W)**2)))-1/group(H0),xstart,xe[det],epsabs=1e-5)[0]
    emit(test='optical_comparator',geometric_optics_delay=pred,detector_x=float(xe[det]),reference_x=float(xe[ref]),xstart=xstart,scope='Pure-phase monochromatic continuum comparison, independent of graded width; no fitted comparison')
    for step in range(steps+1):
        time=step*dt
        if step%cfg['observe_every']==0 or step==steps:
            en,eb=energy(U,V,tx,zx,tw,zw);total=float(en.sum());strip=float(en[ref+1:det+1].sum());far=float(en[:,:bottom+1].sum()+en[:,top+1:].sum())
            if E0 is None:E0=total;strip0=strip;far0=far
            er=(total-E0)/E0;local=(strip-strip0-cumulative[0]+cumulative[1])/E0;flocal=(far-far0-cumulative[2]-cumulative[3])/E0;boundaryfrac=float(en[boundary].sum()/E0)
            emax=max(emax,abs(er));lmax=max(lmax,abs(local));fmax=max(fmax,abs(flocal));bmax=max(bmax,boundaryfrac)
            emit(test='sample',t=time,total_energy=total,relative_energy_error=er,strip_flux_closure=local,far_bulk_flux_closure=flocal,periodic_boundary_energy_fraction=boundaryfrac,centroid=float(np.sum(x*en.sum(axis=1))/total),bulk_energy_fraction=eb/total,energy_left=float(en[x<-W].sum()/E0),energy_middle=float(en[central].sum()/E0),energy_right=float(en[x>W].sum()/E0),far_bulk_energy_fraction=far/E0,integrated_flux=cumulative.tolist(),integrated_negative_plane_flux=negative.tolist(),flux_time_moment=moments.tolist(),last_midpoint_power=lastpower.tolist(),half_input_flux_time=half)
            save()
            if not np.isfinite(total) or abs(er)>cfg['energy_relative_stop'] or boundaryfrac>cfg['boundary_limit']:
                emit(test='stop',reason='nonfinite/Hamiltonian conservation or periodic-boundary validity',t=time);save();raise RuntimeError('Numerical validity stop; raw diagnostics preserved')
        if step==steps:break
        rx=C*vx*fx*(tx+h*zx)/den;rw=C*vwedge*fw*(tw+h*zw)/den
        um=solve((mU*(U+h*V)+h*h*adj(rx,rw)).ravel()).reshape(nx,nw);vm=(um-U)/h;gxm,gwm=gradients(um)
        txm=(tx+h*zx+h*h*C/Ib*gxm)/den;twm=(tw+h*zw+h*h*C/Ib*gwm)/den
        px,pw=flux(vm,gxm,gwm,txm,twm);lastpower=np.array([px[ref],px[det],-pw[bottom],pw[top]])
        oldcum=cumulative[1];cumulative+=dt*lastpower;moments+=dt*(time+dt/2)*lastpower[:2];negative+=dt*np.maximum(-lastpower[:2],0)
        if half is None and oldcum<E0/2<=cumulative[1]:half=float(time+dt*(E0/2-oldcum)/(cumulative[1]-oldcum))
        U,V,tx,zx,tw,zw=2*um-U,2*vm-V,2*txm-tx,2*(txm-tx)/h-zx,2*twm-tw,2*(twm-tw)/h-zw
    emit(test='completed',max_relative_energy_error=emax,max_strip_flux_closure=lmax,max_far_flux_closure=fmax,max_boundary_energy_fraction=bmax,half_input_flux_time=half,conditional_flux_mean_arrival=float(moments[1]/cumulative[1]) if cumulative[1]!=0 else None,reflected_plane_fraction=float(negative[0]/E0),transmitted_plane_fraction=float(cumulative[1]/E0),final_middle_energy_fraction=rows[-1]['energy_middle'],scope='Finite-window net midpoint flux; negative reference flux is not a full directional scattering decomposition')
    save()
if __name__=='__main__':main()
