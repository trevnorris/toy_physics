"""Reduction of saved post-baseline single-mouth trajectories. No evolution."""
from pathlib import Path
import json,hashlib,math
import numpy as np
from scipy.special import dawsn
P=Path(__file__).resolve().parents[1]
cases=['primary-0','primary-0.3','primary-0.5','primary-0.7','primary-1','box-0','box-0.7','grid-0','grid-0.7','dt-0.7','dt-0.3','dt-0.5','dt-1']
results=[];inputs=[]
for name in cases:
 f=P/'calculations/single_mouth_runs'/(name+'.json');d=json.loads(f.read_text())
 inputs.append({'path':str(f.relative_to(P)),'sha256':hashlib.sha256(f.read_bytes()).hexdigest()})
 rows=d['rows'];c=d['config'];meta=d['preparation'];t=np.array([r['t'] for r in rows]);w=c['omega']
 # Common late window for controls at omega=.7 and plateau; other primary
 # frequencies use all complete cycles from t>=40 to the run endpoint.
 end=75 if w in (0,.7) else c['end']
 if w:cycles=int((end-40)*w/(2*np.pi));start=end-cycles*2*np.pi/w
 else:start=40;cycles=0
 mask=(t>=start)&(t<=end+1e-9)
 def a(key):return np.array([r[key] for r in rows])[mask]
 D2=float(np.mean(a('D')**2));M0=D2/(12*np.pi);Mb=meta['M_body'];r=dict(case=name,window=[start,end],cycles=cycles,
 M0_open=M0,Mbody=Mb,maximum_v_squared=max(row['v']**2 for row in rows),
 maximum_probe_drop_fraction=max(abs(row['U']*row['X'])/.02 for row in rows),
 max_constraint=max(abs(row['constraint']) for row in rows),
 max_velocity_constraint=max(abs(row['velocity_constraint']) for row in rows),
 max_energy_work_residual=max(abs(row.get('energy_work_residual',0)) for row in rows),
 max_energy_transfer=max(abs(row['energy']-rows[0]['energy']) for row in rows))
 r['energy_residual_over_transfer']=r['max_energy_work_residual']/r['max_energy_transfer']
 if not w:
  mf=a('Fext')/a('a')-Mb;op=a('D')**2/(12*np.pi);box=a('D')**2*meta['J_box']/3
  r.update(Mf_measured=float(mf.mean()),open_relative_error_max=float(np.max(abs(mf/op-1))),
   box_relative_error_max=float(np.max(abs(mf/box-1))),Mf_over_open=float(np.mean(mf/op)),
   inferred_total_mass=float(np.mean(mf+Mb)))
  # rho=R=cs=1 in the saved preparations. The initialized quadratic
  # background is centered on X(0)=0. Instantaneous D^2 is the leading
  # linear-response approximation to its D(t)*D(0) coefficient.
  fbg=a('D')**2*a('X')/(3*c['L']**3)
  accounted=(a('Fext')+fbg)/a('a')-Mb
  predicted_shift=-4*np.pi*a('X')/(c['L']**3*a('a'))
  r['background_accounted']={'Mf_measured':float(accounted.mean()),
   'Mf_over_open':float(np.mean(accounted/op)),
   'open_relative_error_max':float(np.max(abs(accounted/op-1))),
   'predicted_raw_fractional_shift_mean':float(np.mean(predicted_shift)),
   'rows':[{'t':float(ti),'F_background':float(fi),'raw_Mf_over_open':float(ri),
     'accounted_Mf_over_open':float(ci),'predicted_raw_fractional_shift':float(pi)}
     for ti,fi,ri,ci,pi in zip(t[mask],fbg,mf/op,accounted/op,predicted_shift)],
   'scope':'Leading uniform-background subtraction from saved periodic samples; no evolved open-domain trajectory, fitted coefficient, or rigorous remainder bound.'}
 else:
  tt=t[mask];design=np.column_stack([np.cos(w*tt),np.sin(w*tt),np.ones(len(tt)),tt-tt.mean()])
  def demod(key):
   coeff=np.linalg.lstsq(design,a(key),rcond=None)[0]
   residual=a(key)-design@coeff
   return complex(coeff[0],coeff[1]),float(np.sqrt(np.mean(residual**2)))
  force,fr=demod('Fext');velocity,vr=demod('v');Z=force/velocity
  z=w/np.sqrt(np.pi);real=M0*(1-2*z*dawsn(z));gamma=D2*w*w*np.exp(-z*z)/(12*np.pi)
  measured=-Z.imag/w-Mb
  r.update(omega=w,Re_Mf_measured=measured,Re_Mf_exact=real,Re_Mf_relative_error=measured/real-1,
   gamma_measured=Z.real,gamma_exact=gamma,gamma_relative_error=Z.real/gamma-1,
   force_phasor=[force.real,force.imag],velocity_phasor=[velocity.real,velocity.imag],
   velocity_fit_rms=vr,force_fit_rms=fr,Z=[Z.real,Z.imag])
  r['background_harmonic_shift_over_M0']=float(4*np.pi/(w*w*c['L']**3))
 results.append(r)
# Normalize each response by its own measured mean D^2 analytic reference.
# Richardson assumes a leading dt^2 term; two levels cannot establish the order
# independently of a residual floor. Report signed errors without acceptance targets.
bycase={r['case']:r for r in results};refinement=[]
for w in [.3,.5,.7,1.]:
 tag=format(w,'g');coarse=bycase['primary-'+tag];fine=bycase['dt-'+tag]
 item={'omega':w,'coarse_case':coarse['case'],'fine_case':fine['case'],'window':coarse['window']}
 if coarse['window']!=fine['window']:raise ValueError('Refinement windows differ')
 for observable,key in [('reactive_mass','Re_Mf'),('damping','gamma')]:
  ec=coarse[key+'_relative_error'];ef=fine[key+'_relative_error']
  item[observable]={'coarse_relative_error':ec,'fine_relative_error':ef,
   'signed_error_ratio':ec/ef,'richardson_relative_residual':(4*ef-ec)/3,
   'coarse_measured':coarse[key+'_measured'],'fine_measured':fine[key+'_measured'],
   'richardson_normalized_response':1+(4*ef-ec)/3}
 refinement.append(item)
llr={'direct_eta':-.2e-4,'direct_eta_sigma':1.1e-4,'earth_moon_ratio':-3e-14,
 'earth_moon_sigma':5e-14,'negative_self_energy_contrast':-4.45e-10}
llr['converted_eta']=llr['earth_moon_ratio']/llr['negative_self_energy_contrast']
llr['converted_eta_sigma']=llr['earth_moon_sigma']/abs(llr['negative_self_energy_contrast'])
for route in ['direct','converted']:
 llr[route+'_zeta_offset']=llr[route+'_eta']/2
 llr[route+'_zeta_sigma']=llr[route+'_eta_sigma']/2
 llr[route+'_absolute_one_sigma_envelope']=abs(llr[route+'_zeta_offset'])+llr[route+'_zeta_sigma']
# Independent small full-cube vs compressed sums for a nontrivial axial field.
n=3;idx=np.arange(-n,n+1);kx,ky,kz=np.meshgrid(idx,idx,idx,indexing='ij')
k2=kx*kx+ky*ky+kz*kz;g=np.exp(-.07*k2)
full=g*np.exp(-1j*.2*kx)*(1+.1j*np.sin(.3*kx))/(1+k2)
shell,mul=np.unique((idx[:,None]**2+idx[None,:]**2).ravel(),return_counts=True)
rx=np.arange(n+1)[:,None];r2=rx*rx+shell[None,:];wx=np.ones(n+1);wx[1:]=2
weight=wx[:,None]*mul[None,:];rg=np.exp(-.07*r2)*np.sqrt(weight)
reduced=rg*np.exp(-1j*.2*rx)*(1+.1j*np.sin(.3*rx))/(1+r2)
checks={'norm':float(abs(np.vdot(full,full)-np.vdot(reduced,reduced))),
 'drop':float(abs(np.vdot(g,full).real-np.vdot(rg,reduced).real)),
 'gradient':float(abs(np.sum((g*full).imag*kx)-np.sum((rg*reduced).imag*rx)))}
print(json.dumps({'compression_checks':checks}),flush=True)
if max(checks.values())>1e-12:raise ArithmeticError('Fourier compression control failed')
out={'scope':'Post-baseline fixed-width axial single-mouth PDE; no pair forcing. Analytic impedance comparison in linear response, before image return. Uniform periodic return remains imposed.',
 'refinement':refinement,'llr_convention_arithmetic':llr,'refinement_scope':'Signed relative errors; Richardson applied to response divided by each run analytic mean-D-squared reference. Two levels assume dt^2 dominance; a third step size is absent.','compression_checks':checks,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'inputs':inputs,'results':results,
 'energy_identity':'d(Tbody+Efield)/dt = D*dU/dt*X from the time-dependent constraint; trapezoid work integral at every step.',
 'demodulation':'Least squares cos,sin,constant,linear trend over complete-period windows; convention exp(-i omega t). No analytic response used to evolve or fit a parameter.',
 'analytic_curve':[{'omega':float(w),'real_normalized':float(1-2*w/np.sqrt(np.pi)*dawsn(w/np.sqrt(np.pi))),
 'gamma_over_M0':float(w*w*np.exp(-w*w/np.pi))} for w in np.linspace(0,1.05,151)]}
print(json.dumps(out,indent=2),flush=True)
if max(checks.values())>1e-12:raise ArithmeticError('Fourier compression control failed')
(P/'calculations/single_mouth_probe.json').write_text(json.dumps(out,indent=2)+'\n')
