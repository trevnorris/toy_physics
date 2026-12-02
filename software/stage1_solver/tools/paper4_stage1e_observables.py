#!/usr/bin/env python3
"""Connect computed source tensor coefficients to static potentials and asymptotics."""
import argparse,json
from pathlib import Path
import sympy as s
from scipy.integrate import quad
from paper4_stage1e_foundations import enc

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ar=ap.parse_args();cfg=json.loads(ar.input.read_text());b=json.loads(Path(cfg['brane']).read_text());out={'base_commit':cfg['base_commit']}
    def emit(k,v):
        out[k]=enc(v);ar.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,sort_keys=True),flush=True)
    A4,A5,k,p,r,M,c,G4,G5,rc,F=s.symbols('A4 A5 k_w p r M c G4 G5 r_c F',positive=True)
    trace=s.sympify(b['bulk_parent_tensor_structure']['trace_weight_from_inverse']);dgp=-1/A4
    Phi=s.simplify(dgp*(1+trace)*M*c**2*F/(8*s.pi*r));Psi=s.simplify(dgp*(-trace)*M*c**2*F/(8*s.pi*r))
    Phi_phys=s.simplify(Phi.subs(A4,c**4/(16*s.pi*G4)));ratio=s.simplify(Psi/Phi)
    u,v,x=s.symbols('u v x',positive=True);laplace=2/s.pi*s.exp(-x*u)/(1+u*u);small=s.integrate(laplace.subs(x,0),(u,0,s.oo));large=s.integrate(s.limit((laplace/x).subs(u,v/x)*x,x,s.oo),(v,0,s.oo))
    rows=[]
    for row in b['DGP_response']['quadratures']:
        xv=row['r_over_rc'];val,err=quad(lambda z:2/s.pi.evalf()*__import__('math').exp(-xv*z)/(1+z*z),0,float('inf'),epsabs=1e-11,epsrel=1e-11)
        rows.append({'x':xv,'positive_Laplace_transform':val,'sine_transform':row['F_quadrature'],'difference':val-row['F_quadrature'],'absolute_error_estimate':err})
    emit('DGP_source_to_observable',{'computed_bulk_trace_weight':trace,'Phi_from_source_contraction':Phi,'Psi_from_source_contraction':Psi,'Phi_in_Newton_units':Phi_phys,'Psi_over_Phi':ratio,'F_positive_Laplace_integrand':laplace,'small_x_F':small,'large_x_xF':large,'far_Phi':s.simplify(Phi_phys.subs(F,large*rc/r).subs(rc,G5/(2*G4))),'independent_transform_rows':rows})
    z=s.symbols('z',positive=True);sidx=s.symbols('s_index');ratio_series=s.series(s.besselk(0,z)/s.besselk(1,z),z,0,2).removeO();logcoef=s.expand(ratio_series).coeff(s.log(z)).coeff(z)
    mellin=s.gamma(sidx+1)*s.sin(s.pi*(sidx+1)/2)/r**(sidx+1);Ilead=s.simplify(logcoef/k*s.diff(mellin,sidx).subs(sidx,1))
    zerok=s.sympify(b['RS_response']['zero_mode_kernel'],locals={'A5':A5,'k_w':k,'p':p})*p*p
    zerotr=s.sympify(b['RS_response']['combined_zero_mode_etaT_coefficient'],locals={'A5':A5,'k_w':k,'p':p})*p*p
    zero00=(zerok+zerotr)/(4*s.pi*r);zeroxx=-zerotr/(4*s.pi*r)
    kk00=-(1+trace)*Ilead/(4*A5*s.pi**2*r);kkxx=trace*Ilead/(4*A5*s.pi**2*r)
    emit('RS_KK_asymptotics_from_kernel',{'small_z_K0_over_K1':ratio_series,'coefficient_z_logz':logcoef,'Mellin_sine_transform':mellin,'leading_sine_transform':Ilead,'zero_00_kernel':zero00,'zero_xx_kernel':zeroxx,'leading_relative_Phi':s.simplify(kk00/zero00),'leading_relative_Psi':s.simplify(kkxx/zeroxx),'spatial_lapse_ratio_at_this_order':s.simplify((1+kkxx/zeroxx)/(1+kk00/zero00)),'qualification':'Mellin continuation supplies the large-r noncontact term; local/contact terms are not used to alter the raw finite-r Bessel transform.'})
    # Direct density/energy dimension targets already live in the preflight registry.
    # Source trace has dimension energy density, and potentials here are dimensionless.
    emit('scope',{'source':'Pressureless resting point mass T00=M c^2 delta^3(x), Tii=0','definitions':'g00=1+2Phi, gij=-(1-2Psi)deltaij; p is Euclidean four-momentum modulus; no nonlinear screened branch inserted.'})
if __name__=='__main__':main()
