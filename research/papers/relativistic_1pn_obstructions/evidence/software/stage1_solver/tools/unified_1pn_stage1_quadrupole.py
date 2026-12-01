"""Approved full four-conserved mass-quadrupole source, standalone 3D wave test.

Septic ramp is differentiated before forming rho,j,T. All evolution uses t.
T2 TT projection is imposed. T1 retains all five nonzero-k polarizations.
The periodic k=0 homogeneous STF mode is retained separately, not called helicity 2.
No target-answer physics assertions; numerical guards follow raw emission.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import sympy as sy
from scipy.fft import irfftn, ifft2
from scipy.ndimage import map_coordinates


def source_certificate(emit):
    z, t, Tr, omega, amp = sy.symbols('z t T_ramp omega I0', positive=True)
    env = 35*z**4-84*z**5+70*z**6-20*z**7
    ea = env.subs(z,t/Tr)*amp*sy.cos(omega*t)
    eb = env.subs(z,t/Tr)*amp*sy.sin(omega*t)
    emit('envelope_certificate', polynomial=str(env),
         derivatives_at_0=[str(sy.diff(env,z,n).subs(z,0)) for n in range(4)],
         derivatives_at_1=[str(sy.diff(env,z,n).subs(z,1)) for n in range(4)],
         I_A=str(ea), I_A_dot=str(sy.diff(ea,t)), I_A_ddot=str(sy.diff(ea,t,2)),
         I_B_ddot=str(sy.diff(eb,t,2)))
    x=sy.symbols('x y z',real=True);sig=sy.symbols('sigma',positive=True)
    xx=sy.Matrix(x);v=sy.symbols('Ixx Iyy Izz Ixy Ixz Iyz')
    I=sy.Matrix([[v[0],v[3],v[4]],[v[3],v[1],v[5]],[v[4],v[5],v[2]]])
    rho=(xx.dot(I*xx)/sig**4-sy.trace(I)/sig**2)/2
    def moment(poly):
        ans=0
        for powers,co in sy.Poly(sy.expand(poly),*x).terms():
            factor=1
            for power in powers:
                if power%2:factor=0;break
                if power:factor*=sy.factorial2(power-1)*sig**power
            ans+=co*factor
        return sy.simplify(ans)
    quad=sy.Matrix(3,3,lambda i,j:moment(rho*x[i]*x[j]))
    ka,kb,kc=sy.symbols('kx ky kz',real=True);kv=sy.Matrix([ka,kb,kc]);g=sy.symbols('g_hat')
    Id=sy.Matrix(3,3,lambda i,j:sy.symbols('Id%d%d'%(min(i,j),max(i,j))))
    Idd=sy.Matrix(3,3,lambda i,j:sy.symbols('Idd%d%d'%(min(i,j),max(i,j))))
    rhod=-kv.dot(Id*kv)*g/2;j=-sy.I*Id*kv*g/2
    jd=-sy.I*Idd*kv*g/2;That=Idd*g/2
    emit('conserved_moment_certificate',rho_over_g=str(rho),monopole=str(moment(rho)),
         dipole=[str(moment(rho*xi)) for xi in x],quadrupole=str(quad),
         quadrupole_minus_I=str(sy.simplify(quad-I)),integrated_stress='I_ddot/2 because integral g=1',
         continuity=str(sy.simplify(rhod+sy.I*kv.dot(j))),
         momentum_continuity=[str(sy.simplify(q)) for q in jd+sy.I*That*kv],
         scope='Exact normalized whole-space Gaussian moments, arbitrary symmetric I. Numerical box moments are emitted separately; this signed perturbation is not a positive-density material binary.')


def split_tensor(T,n):
    Sn=np.einsum('ij...,j...->i...',T,n)
    nn=np.sum(Sn*n,axis=0);v=Sn-nn[None]*n
    eye=np.eye(3).reshape((3,3)+(1,)*(T.ndim-2))
    S0=1.5*nn[None,None]*(np.einsum('i...,j...->ij...',n,n)-eye/3)
    S1=np.einsum('i...,j...->ij...',n,v)+np.einsum('i...,j...->ij...',v,n)
    return np.array([T-S0-S1,S1,S0])


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());rows=[];history=[]
    def emit(test,**kw):
        row={'test':test,**kw};rows.append(row);print(json.dumps(row),flush=True)
    source_certificate(emit)
    N=cfg['N'];L=cfg['L'];dx=L/N;V=L**3;G=cfg['G'];cg=cfg['c_gw'];dt=cfg['dt'];end=cfg['time_end'];sig=cfg['sigma'];om=cfg['omega'];I0=cfg['I0'];Tr=cfg['ramp_time']
    shape=(N,N,N//2+1);ks=[2*np.pi*np.fft.fftfreq(N,dx)]*2+[2*np.pi*np.fft.rfftfreq(N,dx)]
    kk=np.array(np.broadcast_arrays(ks[0][:,None,None],ks[1][None,:,None],ks[2][None,None,:]));k2=np.sum(kk*kk,axis=0);kn=np.sqrt(k2)
    nh=np.divide(kk,kn[None],out=np.zeros_like(kk),where=kn[None]>0)
    weights=np.ones(shape);weights[:,:,1:]=2;gh=np.exp(-sig*sig*k2/2)
    QA=np.diag([1.,-1.,0.]);QB=np.array([[0.,1.,0.],[1.,0.,0.],[0.,0.,0.]])
    sources=[]
    for Q in [QA,QB]:
        T=Q[:,:,None,None,None]*gh
        pieces=split_tensor(T,nh);pieces[:,:,:,0,0,0]=0
        mean=np.zeros_like(T);mean[:,:,0,0,0]=Q
        sources.append(np.concatenate([pieces,mean[None]],axis=0))
    SA,SB=sources;del sources,T,pieces,mean
    AA=np.sum(SA*SA,axis=(1,2));AB=np.sum(SA*SB,axis=(1,2));BB=np.sum(SB*SB,axis=(1,2))
    speed=np.array([cg,cg*np.sqrt(1+cfg['K_div_over_K']/2),cg*np.sqrt(1+2*cfg['K_div_over_K']/3),0.])
    freq2=speed[:,None,None,None]**2*k2
    # c_gw^2/(64 pi G) is the kinetic prefactor. T1 uses the same declared
    # reference normalization, and its split propagation speeds remain distinct.
    energy_pref=cg**2/(64*np.pi*G);force_pref=16*np.pi*G/cg**2
    def source(t):
        if t<=0:e=ed=edd=0.
        elif t>=Tr:e=1.;ed=edd=0.
        else:
            z=t/Tr;e=35*z**4-84*z**5+70*z**6-20*z**7
            ed=(140*z**3-420*z**4+420*z**5-140*z**6)/Tr
            edd=(420*z**2-1680*z**3+2100*z**4-840*z**5)/Tr**2
        co=np.cos(om*t);si=np.sin(om*t)
        return I0*np.array([[e*co,e*si],[ed*co-om*e*si,ed*si+om*e*co],
                             [(edd-om*om*e)*co-2*om*ed*si,(edd-om*om*e)*si+2*om*ed*co]])
    nvec=cfg['angular_nmu'];nphi=cfg['angular_nphi'];mus,muw=np.polynomial.legendre.leggauss(nvec)
    detectors=[(r,0.,0.) for r in cfg['radii']];solid=[]
    for mu,mw in zip(mus,muw):
        for ph in np.arange(nphi)*2*np.pi/nphi:
            detectors.append((cfg['angular_radius'],float(np.arccos(mu)),float(ph)));solid.append(float(mw*2*np.pi/nphi))
    pos=np.array([[r*np.sin(th)*np.cos(ph),r*np.sin(th)*np.sin(ph),r*np.cos(th)] for r,th,ph in detectors]);coords=(pos/dx)%N
    ep=[];ec=[]
    for r,th,ph in detectors:
        et=np.array([np.cos(th)*np.cos(ph),np.cos(th)*np.sin(ph),-np.sin(th)]);ef=np.array([-np.sin(ph),np.cos(ph),0.])
        ep.append((np.outer(et,et)-np.outer(ef,ef))/2);ec.append((np.outer(et,ef)+np.outer(ef,et))/2)
    ep=np.array(ep);ec=np.array(ec)
    fit_delay=Tr+cfg['fit_tail_sigma']*sig/cg
    available=end-(cfg['angular_radius']/cg+fit_delay)
    emit('setup',N=N,L=L,dx=dx,dt=dt,c_gw=cg,c_gamma=cfg['c_gamma'],c_s=cfg['c_s'],c_w=cfg['c_w'],c=cfg['c'],speeds=speed.tolist(),
         kinetic_prefactor=energy_pref,source_force_prefactor=force_pref,source_norm_by_channel=[float(np.sum(weights*q)/V) for q in AA],
         primary_fit_cycles_available=available*om/(2*np.pi),primary_fit_start=cfg['angular_radius']/cg+fit_delay,
         fastest_center_to_face_time=L/(2*max(speed)),time_end=end,
         k0_policy='Retain homogeneous STF torus response as a separate nonradiative channel; not assigned a helicity. TT radiation excludes k=0; total T2 energy includes it.',
         scope='T2 TT imposed; T1 all five nonzero-k DOFs. Source is four-conserved signed mass-quadrupole perturbation with no time-dependent monopole or dipole.')
    args.output.write_text(json.dumps({'config':cfg,'rows':rows},indent=2)+'\n')
    if N%2!=1 or available<2*np.pi/om:raise RuntimeError('Numerical grid/window validity stop after raw emission')
    # Continuity is checked directly on every retained spectral grid mode,
    # including the envelope derivatives, independently of wave amplitudes.
    xyz1=np.fft.fftfreq(N)*L;xyz=np.array(np.broadcast_arrays(xyz1[:,None,None],xyz1[None,:,None],xyz1[None,None,:]))
    for t in [0.,Tr/4,Tr/2,3*Tr/4,Tr,Tr+2*np.pi/om]:
        coeff=source(t);I=QA*coeff[0,0]+QB*coeff[0,1];Id=QA*coeff[1,0]+QB*coeff[1,1];Idd=QA*coeff[2,0]+QB*coeff[2,1]
        rhoh=-np.einsum('i...,ij,j...->...',kk,I,kk)*gh/2
        rhodh=-np.einsum('i...,ij,j...->...',kk,Id,kk)*gh/2
        jh=-.5j*np.einsum('ij,j...->i...',Id,kk)*gh
        jdh=-.5j*np.einsum('ij,j...->i...',Idd,kk)*gh
        Th=Idd[:,:,None,None,None]*gh/2
        res=rhodh+1j*np.sum(kk*jh,axis=0);resj=jdh+1j*np.einsum('ij...,j...->i...',Th,kk)
        rg=irfftn(rhoh,s=(N,N,N))*N**3/V
        qnum=np.array([[np.sum(rg*xyz[i]*xyz[j])*dx**3 for j in range(3)] for i in range(3)])
        scale=max(I0,1e-30)
        emit('source_grid_check',t=t,I=I.tolist(),I_dot=Id.tolist(),I_ddot=Idd.tolist(),
             continuity_abs=float(np.max(abs(res))),momentum_continuity_abs=float(np.max(abs(resj))),
             grid_monopole=float(np.sum(rg)*dx**3),grid_dipole=(np.sum(rg[None]*xyz,axis=(1,2,3))*dx**3).tolist(),
             grid_quadrupole=qnum.tolist(),grid_quadrupole_error_over_I0=float(np.max(abs(qnum-I))/scale),
             integrated_stress_from_k0=Th[:,:,0,0,0].tolist(),scope='Box x_a*x_b moments are coordinate-cut diagnostics, not torus-invariant moments. Exact whole-space moment identity was emitted above.')
    del xyz,rhoh,rhodh,jh,jdh,Th,res,resj,rg
    qa=np.zeros((4,)+shape);qb=qa.copy();va=qa.copy();vb=qa.copy();work=np.zeros(4);maxerr=0.;energies=[]
    def energy():
        return energy_pref*np.sum(weights[None]*(AA*(va*va+freq2*qa*qa)+2*AB*(va*vb+freq2*qa*qb)+BB*(vb*vb+freq2*qb*qb)),axis=(1,2,3))/V
    def save(partial=True):
        out={'config':cfg,'rows':rows,'history':history,'detectors':detectors,'solid_angle_weights':solid}
        if not partial:out.update(base_commit=cfg['base_commit'],source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),input_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest())
        args.output.write_text(json.dumps(out,indent=2)+'\n')
    count=int(round(end/dt));den=1+dt*dt*freq2/4
    for step in range(1,count+1):
        t=step*dt;coeff=source(t-dt/2);fa,fb=coeff[2]/2
        FA=force_pref*fa;FB=force_pref*fb
        na=((1-dt*dt*freq2/4)*qa+dt*va+dt*dt*FA/2)/den
        nb=((1-dt*dt*freq2/4)*qb+dt*vb+dt*dt*FB/2)/den
        da=na-qa;db=nb-qb
        work+=np.sum(weights[None]*(fa*(AA*da+AB*db)+fb*(AB*da+BB*db)),axis=(1,2,3))/(2*V)
        va+=dt*(FA-freq2*(qa+na)/2);vb+=dt*(FB-freq2*(qb+nb)/2);qa=na;qb=nb
        if step%cfg['observe_every']==0 or step==count:
            en=energy();errors=abs(en-work)/np.maximum(abs(work),1e-30);err=float(max(errors));maxerr=max(maxerr,err)
            emit('wave_energy',t=t,energy_channels=en.tolist(),source_work_channels=work.tolist(),
                 T1_total_energy=float(sum(en)),T2_TT_energy=float(en[0]),T2_total_with_homogeneous=float(en[0]+en[3]),
                 energy_work_relative_by_channel=errors.tolist(),energy_work_relative_error=err,periodic_net_boundary_flux=0.)
            fields=np.zeros((3,3,len(detectors)))
            for i in range(3):
                for j in range(i,3):
                    hk=SA[0,i,j]*qa[0]+SB[0,i,j]*qb[0]
                    grid=irfftn(hk,s=(N,N,N))*N**3/V
                    vals=map_coordinates(grid,coords.T,order=3,mode='grid-wrap');fields[i,j]=fields[j,i]=vals
            history.append({'t':t,'plus':np.einsum('dij,ijd->d',ep,fields).tolist(),'cross':np.einsum('dij,ijd->d',ec,fields).tolist()})
            energies.append((t,en.copy(),work.copy()));save()
            if not np.isfinite(en).all() or err>cfg['conservation_limit']:raise RuntimeError('Driven-PDE conservation stop after raw emission')
    # Exact spectral evaluation on the three unique periodic planes x,y,z=L/2.
    # Both signs are counted when forming a six-face one-cell-equivalent fraction.
    rev=(-np.arange(N))%N;phasex=np.exp(1j*ks[0]*L/2);phasez=np.exp(1j*ks[2]*L/2)
    def faces(hk):
        px=irfftn(np.sum(hk*phasex[:,None,None],axis=0),s=(N,N))*N*N/V
        py=irfftn(np.sum(hk*phasex[None,:,None],axis=1),s=(N,N))*N*N/V
        posz=np.sum(hk[:,:,1:]*phasez[None,None,1:],axis=2)
        zcoef=hk[:,:,0]+posz+posz[np.ix_(rev,rev)].conj()
        pz=ifft2(zcoef).real*N*N/V
        return np.array([px,py,pz])
    xx=np.broadcast_arrays(xyz1[:,None,None],xyz1[None,:,None],xyz1[None,None,:])
    radial2=sum(x*x for x in xx);outermask=np.logical_or.reduce([np.broadcast_to(abs(x)>=L/2-dx, (N,N,N)) for x in xx]);wavemask=radial2>=cfg['wave_zone_radius']**2
    boundary=[]
    for channel in range(4):
        edens=np.zeros((N,N,N));eface=np.zeros((3,N,N))
        for i in range(3):
            for j in range(i,3):
                mult=1 if i==j else 2
                hk=SA[channel,i,j]*qa[channel]+SB[channel,i,j]*qb[channel]
                vk=SA[channel,i,j]*va[channel]+SB[channel,i,j]*vb[channel]
                vg=irfftn(vk,s=(N,N,N))*N**3/V
                edens+=mult*vg*vg;eface+=mult*faces(vk)**2
                for dim in range(3):
                    dg=irfftn(1j*kk[dim]*hk,s=(N,N,N))*N**3/V
                    edens+=mult*speed[channel]**2*dg*dg
                    eface+=mult*speed[channel]**2*faces(1j*kk[dim]*hk)**2
        edens*=energy_pref;eface*=energy_pref;etot=float(np.sum(edens)*dx**3)
        plane_energy_per_length=(np.sum(eface,axis=(1,2))*dx**2).tolist()
        b={'channel':channel,'energy_real_grid':etot,'energy_spectral':float(energy()[channel]),
           'wave_zone_energy':float(np.sum(edens[wavemask])*dx**3),'wave_zone_radius':cfg['wave_zone_radius'],
           'outer_grid_layer_energy':float(np.sum(edens[outermask])*dx**3),
           'outer_grid_layer_fraction':float(np.sum(edens[outermask])*dx**3/max(etot,1e-30)),
           'face_energy_per_length_three_planes':plane_energy_per_length,
           'six_face_one_cell_equivalent_fraction':float(2*dx*sum(plane_energy_per_length)/max(etot,1e-30))}
        boundary.append(b);emit('boundary_and_wave_zone',t=end,**b,scope='Helicity-resolved positive energy is nonlocal in the original tensor coordinates. Outer-face fraction is surface integral times dx divided by channel energy, with both ± faces counted; not an outgoing-flux measurement. Wave-zone stored energy is a finite-window radiation proxy with reactive tails retained.')
    times=np.array([h['t'] for h in history]);hp=np.array([h['plus'] for h in history]);hx=np.array([h['cross'] for h in history]);fits=[]
    for j,(r,th,ph) in enumerate(detectors):
        keep=times>r/cg+fit_delay;tt=times[keep];mat=np.array([np.cos(om*tt),np.sin(om*tt),np.ones(len(tt))]).T
        fit={'r':r,'theta':th,'phi':ph,'fit_start':float(tt[0]),'fit_end':float(tt[-1]),'cycles':float((tt[-1]-tt[0])*om/(2*np.pi))}
        for key,field in [('plus',hp),('cross',hx)]:
            co=np.linalg.lstsq(mat,field[keep,j],rcond=None)[0]
            fit[key+'_coefficients']=co.tolist();fit[key+'_amplitude']=float(np.hypot(*co[:2]));fit[key+'_rms_residual']=float(np.sqrt(np.mean((mat@co-field[keep,j])**2)))
        fits.append(fit)
    emit('detector_fits',fits=fits,solid_angle_weights=solid)
    tarr=np.array([e[0] for e in energies]);works=np.array([e[2] for e in energies]);window=tarr>end-cfg['power_fit_cycles']*2*np.pi/om
    mat=np.array([tarr[window],np.ones(sum(window)),np.cos(2*om*tarr[window]),np.sin(2*om*tarr[window])]).T
    slopes=[]
    for ch in range(4):
        co=np.linalg.lstsq(mat,works[window,ch],rcond=None)[0];slopes.append(float(co[0]))
        emit('late_work_fit',channel=ch,slope=float(co[0]),window=tarr[window].tolist(),coefficients=co.tolist(),rms_residual=float(np.sqrt(np.mean((mat@co-works[window,ch])**2))))
    af=fits[len(cfg['radii']):];angular_power=cg**3*cfg['angular_radius']**2*om**2/(32*np.pi*G)*sum(w*(f['plus_amplitude']**2+f['cross_amplitude']**2) for w,f in zip(solid,af))
    Pquad=2*G*I0**2*om**6/(5*cg**5)*np.exp(-sig*sig*om*om/cg**2)
    # Independent on-shell angular projector integrals for the three T1 channels.
    directions=np.array([[np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)] for _,th,ph in detectors[len(cfg['radii']):]]).T
    angular_norm=np.zeros(3)
    for Q in [QA,QB]:
        sp=split_tensor(np.broadcast_to(Q[:,:,None],(3,3,len(solid))),directions)
        angular_norm+=np.sum(np.sum(sp*sp,axis=(1,2))*np.array(solid)[None],axis=1)
    Phels=G*I0**2*om**6/(16*np.pi*cg**2*speed[:3]**3)*angular_norm*np.exp(-sig*sig*om*om/speed[:3]**2)
    last=energy();emit('radiation_summary',ordinary_quadrupole_formula=Pquad,TT_late_work_power=slopes[0],TT_work_over_quad=slopes[0]/Pquad,
        TT_angular_detector_power=float(angular_power),TT_detector_over_quad=float(angular_power/Pquad),T1_late_work_powers=slopes[:3],
        T1_on_shell_angular_norms=angular_norm.tolist(),T1_on_shell_powers=Phels.tolist(),T1_work_over_on_shell=(np.array(slopes[:3])/Phels).tolist(),
        energy_channels=last.tolist(),T1_vector_over_TT=float(last[1]/last[0]),T1_scalar_over_TT=float(last[2]/last[0]),
        T1_vector_power_over_TT=slopes[1]/slopes[0],T1_scalar_power_over_TT=slopes[2]/slopes[0],
        wave_zone_energies=[b['wave_zone_energy'] for b in boundary],boundary_diagnostics=boundary,max_energy_work_error=maxerr,
        radius_amplitude_exponent=float(np.polyfit(np.log(cfg['radii']),np.log([f['plus_amplitude'] for f in fits[:len(cfg['radii'])]]),1)[0]),
        primary_min_fit_cycles=min(f['cycles'] for f in af),
        scope='Ordinary conserved mass-quadrupole perturbation, with supplied Gaussian form factor. T1 coupling normalization is declared, not derived from a substrate. Late work slopes isolate radiative steady power; stored and wave-zone energies remain distinct. k=0 homogeneous response is excluded from radiation ratios and retained in total energy.')
    save(False)


if __name__=='__main__':main()
