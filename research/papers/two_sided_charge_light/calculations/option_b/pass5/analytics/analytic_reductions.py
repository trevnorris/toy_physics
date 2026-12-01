#!/usr/bin/env python3
"""New scalar targets and saved-output normalizations, under shared guard.

No PDE, eigenproblem, CAS, fit to desired targets or implicit output overwrite.
"""
import argparse,hashlib,json,re
from pathlib import Path
import mpmath as mp

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 if a.output.exists():raise SystemExit('Existing output: no implicit replay')
 cfg=json.loads(a.input.read_text());root=(a.input.resolve().parent/cfg['paper_root']).resolve();mp.mp.dps=cfg['decimal_digits']+20;inputs={};values={}
 def read(path):inputs[path]=sha(root/path);return json.loads((root/path).read_text(),parse_float=str)
 def N(x):return mp.mpf(str(x))
 def literal(x):return mp.nstr(x,cfg['decimal_digits'])
 def add(key,x,unit,formula,selectors,kind='conditional analytic conversion',limit=None):
  row={'full_precision_literal':literal(x),'units':unit,'formula':formula,'selectors':selectors,'kind':kind,'preparation':cfg['scope'],'statistic_window':'declared analytic evaluation or specified saved post-drive window','limitation':limit or cfg['scope']};values[key]=row;print(json.dumps({'id':key,**row}),flush=True)
 oldc=read(cfg['prior_config']);old=read(cfg['prior_analytics']);gc=read(cfg['guide_config']);C,rho,I,H=[N(gc[k]) for k in ['C','rho','I_b','H0']];lb=mp.sqrt(I/rho);x=H/(2*lb);eta=mp.mpf(1);v0=mp.sqrt(C/(rho+2*mp.sqrt(rho*I)/H));w0=mp.sqrt(C/I)
 constants=oldc['CODATA2022'];c=N(constants['c_m_per_s']);hb=N(constants['h_J_s'])/(2*mp.pi);e=N(constants['e_C']);Hcos=N(oldc['observational_inputs']['illustrative_H_cosm_per_second']);eqg=N(oldc['observational_inputs']['LHAASO_subluminal_EQG2_GeV']);E0=N(old['values']['LHAASO_reference_energy_lower_GeV']['full_precision_literal']);om0=E0*10**9*e/hb
 geomsel=[cfg['guide_config']+'#/C',cfg['guide_config']+'#/rho',cfg['guide_config']+'#/I_b',cfg['guide_config']+'#/H0'];obssel=[cfg['prior_config']+'#/CODATA2022',cfg['prior_config']+'#/observational_inputs',cfg['prior_analytics']+'#/values/LHAASO_reference_energy_lower_GeV']
 ag=lambda xx:(2*eta*xx**2+3*eta*xx+3*eta+3*xx)/(4*xx*(eta+xx))
 hphys=(H/2*w0/v0)*c/om0;g=eta/(eta+x)
 for key,val,unit,formula in [('base_H_over_lb',2*x,'1','H/sqrt(I/rho)'),('base_H_omega0_over_v0',H*w0/v0,'1','H omega0/v0'),('base_ag_exact',ag(x),'1','closed-form a_g'),('base_H_upper_m',2*hphys,'m','(H omega0/v0)c/omega0_min'),('base_lb_upper_m',hphys/x,'m','H_phys/(2x)'),('benchmark_E0_GeV',E0,'GeV','prior full-precision LHAASO lower benchmark'),('amplitude_to_energy_path_width_factor',2*c/(Hcos*N(cfg['amplitude_path_m'])),'1','ell_amplitude_path/ell_Hubble_energy')]:add(key,val,unit,formula,geomsel+obssel)
 table=[]
 for multiplier in cfg['thickness_factors']:
  xx=x*N(multiplier);A=1/eta+1/xx;aa=ag(xx);energy=eqg*mp.sqrt(aa/mp.mpf('1.5'));om=energy*10**9*e/hb;lphys=c*mp.sqrt(A)/om;alphaH=eta/(2*(eta+xx));row={}
  for key,val,unit,formula in [('H_over_lb',2*xx,'1','2x'),('ag',aa,'1','exact quadratic group coefficient'),('E0_min_GeV',energy,'GeV','EQG sqrt(a_g/(3/2))'),('lb_upper_m',lphys,'m','c sqrt(1/eta+1/x)/omega0_min'),('H_upper_m',2*xx*lphys,'m','2x ell_b'),('alphaH',alphaH,'1','eta/[2(eta+x)]'),('betaH',2/alphaH,'1','2/alpha_H'),('omega0_bound_ratio',energy/(eqg*mp.sqrt(ag(x)/mp.mpf('1.5'))),'1','new lower bound / base exact coefficient bound')]:
   kid='trade_'+multiplier+'_'+key;add(kid,val,unit,formula,geomsel+obssel);row[key]=kid
  table.append(row)
 add('large_H_maximum_frequency_relaxation',1-mp.sqrt((eta/2)/ag(x)),'1','1-sqrt((eta/2)/a_g(base))',geomsel)
 walls=[]
 for j,estr in enumerate(cfg['photon_energies_eV']):
  en=N(estr);r=en/(E0*10**9);kk=en*e/(hb*c)
  # Quintic endpoint distance is solved directly to avoid 1-r^2 cancellation.
  yy=mp.findroot(lambda y:10*y**3-15*y**4+6*y**5-r*r,(r*r/10)**(mp.mpf(1)/3));fps={'linear':mp.mpf(1),'quintic':30*yy*yy*(1-yy)**2,'tanh':2*r*r*(1-r*r)}
  for profile,Fp in fps.items():
   coefficient=mp.pi/2*kk**3*g*g*hphys/Fp;bound=Hcos/(2*c*coefficient);path=1/(coefficient*N(cfg['amplitude_path_m']));row={'profile':profile,'energy_eV':estr}
   for field,val,unit,formula in [('r',r,'1','E/(hbar omega0)'),('width_bound_m',bound,'m','Hcos/[2 c (alpha_abs/ell)]'),('amplitude_path_width_m',path,'m','1/[D (alpha_abs/ell)]'),('slope_dimensionless',Fp,'1','dF/ds at F=1-r^2'),('alpha_per_width',coefficient,'m^-2','pi k^3 [1-v0^2/cbare^2]^2 h/(2 Fprime)')]:
    key=f'wall_{profile}_{j}_{field}';add(key,val,unit,formula,geomsel+obssel+[str(a.input.resolve().relative_to(root))+'#/photon_energies_eV'],limit=cfg['scope']+' '+cfg['tanh_convention']+' Local mixture at exponentially small brane fraction may fail microscopically; not a universal bound on all interface laws.');row[field]=key
   walls.append(row)
 # A transparent post-drive scale; not an edge-velocity norm when potential
 # or corner inertia contributes to the transverse modal energy.
 att=read(cfg['attachment']);si,summary=next((i,r) for i,r in enumerate(att['rows']) if r['test']=='summary');ni,ns=next((i,r) for i,r in enumerate(att['rows']) if r['test']=='null_split_summary')
 text=(root/cfg['lattice_constants']).read_text();inputs[cfg['lattice_constants']]=sha(root/cfg['lattice_constants']);inertia=N(re.search(r'EDGE_INERTIA, CORNER_INERTIA, SPRING = ([0-9.]+)',text).group(1));vel=mp.sqrt(2*N(summary['post_E_transverse'])/inertia)
 selectors=[cfg['attachment']+f'#/rows/{si}/post_E_transverse',cfg['attachment']+f'#/rows/{ni}',cfg['lattice_constants']+':EDGE_INERTIA']
 for key,val,unit,formula in [('closed_loop_transverse_energy_speed_scale',vel,'lattice angular velocity','sqrt(2 <E_trans>/I_edge)'),('closed_loop_raw_divergence_normalized',N(ns['post_edge_velocity_divergence_l2'])/vel,'1','a_lat <norm(div edge_velocity)>/sqrt(2 <E_trans>/I_edge), a_lat=1'),('closed_loop_null_divergence_normalized',N(ns['post_bare_null_edge_velocity_divergence_l2'])/vel,'1','a_lat <norm(div bare-null velocity)>/sqrt(2 <E_trans>/I_edge), a_lat=1')]:add(key,val,unit,formula,selectors,'saved-data normalization','Trapezoidal means over the same 53 post-drive samples, actual window [22.879027214114156,45.43806803362532]. Energy-defined velocity scale, not a measured total edge norm; fixed lattice spacing is one.')
 ss=read(cfg['sharp_summary'])
 for shape in ['thin','thick']:
  d=ss['three_mesh'][shape]
  for field,ref in [('flux_mean_delay',d['packet_spectral_comparators']['refined']['midpoint']['energy_weighted_mean_delay']),('half_input_delay',d['carrier_comparators'][2])]:
   val=N(d[field]['richardson_estimate'])/N(ref)-1;add(shape+'_'+field+'_relative_residual',val,'1','Richardson/reference-1',[cfg['sharp_summary']+f'#/three_mesh/{shape}'],'saved-data ratio','Finest actual-packet midpoint reference for flux mean; carrier ray for half-input. Similar fractional signed deficits suggest, but do not prove, a multiplicative response error. A half-amplitude taper is an unperformed discriminator.')
 sigma=N(old['values']['MICROSCOPE_quadrature_uncertainty']['full_precision_literal']);anom=2*N(cfg['illustrative_internal_kinetic_fraction'])
 add('kinetic_G1_anomaly',-anom,'1','-2 DeltaK/(M c^2)',[str(a.input.resolve().relative_to(root))+'#/illustrative_internal_kinetic_fraction'],'illustrative conditional target')
 add('kinetic_G1_uncertainty_ratio',anom/sigma,'1','2 illustrative kinetic fraction / MICROSCOPE quadrature sigma',obssel,'illustrative conditional target')
 out={'status':'completed','schema':'paper2-pass5-analytic-result-v1','authorship':cfg['authorship'],'config':cfg,'source_sha256':sha(__file__),'config_sha256':sha(a.input),'input_sha256':inputs,'values':values,'width_rows':walls,'tradeoff_rows':table,'no_physics_replay':True}
 a.output.write_text(json.dumps(out,indent=2)+'\n')
 if not all(mp.isfinite(N(v['full_precision_literal'])) for v in values.values()):raise RuntimeError('Nonfinite arithmetic; raw outputs preserved')
if __name__=='__main__':main()
