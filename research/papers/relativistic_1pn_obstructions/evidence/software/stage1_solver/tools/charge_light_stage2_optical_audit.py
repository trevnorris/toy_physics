"""Saved-trajectory optical diagnostic audit; no evolution or mechanism repair."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();cfg=json.loads(a.input.read_text());rows=[];hashes={}
 for name,path in cfg['runs'].items():
  if not name.startswith('guided_'):continue
  f=Path(path);hashes[path]=hashlib.sha256(f.read_bytes()).hexdigest();d=json.loads(f.read_text());ss=[r for r in d['rows'] if r['test']=='sample'];setup=next(r for r in d['rows'] if r['test']=='setup');t=np.array([r['t'] for r in ss]);x=np.array([r['centroid'] for r in ss]);ref=np.array([r['integrated_flux'][1]/ss[0]['total_energy'] for r in ss]);E0=ss[0]['total_energy'];v=np.diff(x)/np.diff(t);ii=int(np.argmax(abs(v)))
  row=dict(test='periodic_centroid_flux_audit',name=name,L=setup['L'],coordinate_interval=[-setup['L']/2,setup['L']/2],largest_centroid_secant=float(v[ii]),secant_time_interval=[float(t[ii]),float(t[ii+1])],centroid_endpoints=[float(x[ii]),float(x[ii+1])],reference_cumulative_max=float(ref.max()),reference_cumulative_final=float(ref[-1]),reference_return_flux_over_E0=float(ref.max()-ref[-1]),detector_net_flux_over_E0=ss[-1]['integrated_flux'][0]/E0,final_spatial_right_fraction=ss[-1]['energy_right'],final_spatial_left_fraction=ss[-1]['energy_left'],scope='ordinary wrapped centroid and final half-space labels cannot distinguish an outgoing packet from periodic re-entry; return flux is a finite-window diagnostic, not an asymptotic scattering coefficient')
  rows.append(row);print(json.dumps(row),flush=True)
 row=dict(test='interface_discretization_obligation',energy='C/2 [(1-f)|grad U|^2+f|grad U-theta|^2] + I_b f |theta_dot|^2/2',dynamic_edge_modulus='C [(1-f)-(omega/omega0)^2]/[1-(omega/omega0)^2]',note='A fractional interface edge retains a parallel ordered elastic contribution and an independent reference oscillator. This is not automatically an interface-fitted sharp slab. No causal attribution of the observed reflection to this term has been established; do not silently repair it.')
 rows.append(row);print(json.dumps(row),flush=True)
 a.output.write_text(json.dumps({'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'inputs_sha256':hashes,'rows':rows},indent=2)+'\n')
if __name__=='__main__':main()
