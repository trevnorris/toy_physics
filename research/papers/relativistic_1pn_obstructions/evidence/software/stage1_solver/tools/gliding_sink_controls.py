"""Additional velocity extrapolation and fixed physical box controls."""
import argparse,json
from pathlib import Path
import numpy as np
from gliding_sink_0pn import sphere,spectral
ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();rows=[]
def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
for R in (1.,2.,4.,8.):
    samples=[]
    for mach in (.001,.0005,.00025):
        r=sphere(32.,128,mach,1.,.02,R);samples.append(r);emit(test='velocity_control',mach=mach,**r)
    fit=np.polyfit([r['u']**2 for r in samples],[r['M_energy'] for r in samples],1)
    emit(test='zero_velocity_extrapolation',R=R,M_energy_extrapolated=float(fit[1]),M_boundary_plus_acoustic=samples[0]['M0_boundary_impulse']+samples[0]['M_field_benchmark'],finite_u_squared_coefficient=float(fit[0]))
# Fixed physical box, compared with scale-following boxes in primary run.
# Fourier integrals are evaluated once per distinct box/R, then physical units restored.
for R,n in ((1.,128),(2.,128),(4.,128),(8.,128)):
    box=128/R;s=spectral(n,box);z=s['zero'];D=z['Q']*.02*R;E=z['E']*.02**2*R;M=z['P_over_u']*.02**2*R
    emit(test='fixed_physical_box',R=R,physical_box=128.,n=n,dx=128/n,D=D,E_flow=E,M=M,D_over_M=D/M,dx_over_kernel_width=(box/n)*np.sqrt(np.pi),quadrature_resolution_note='R=1 kernel underresolved; retained as a deliberately coarse mesh control, not a converged amplitude',spectral=s)
args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'rows':rows},indent=2)+'\n')
