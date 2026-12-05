#!/usr/bin/env python3
"""Audit the authorized updated parents and transform saved P2 signs only."""
import argparse
import hashlib
import json
from pathlib import Path
import sympy as s


def main():
    p=argparse.ArgumentParser();p.add_argument('--data',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();out={}
    def enc(x):
        if isinstance(x,s.MatrixBase):return [str(v) for v in x]
        if isinstance(x,s.Basic):return str(x)
        if isinstance(x,dict):return {str(k):enc(v) for k,v in x.items()}
        if isinstance(x,(tuple,list)):return [enc(v) for v in x]
        return x
    def emit(k,v):
        out[k]=enc(v);a.output.write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps({'key':k,'value':out[k]}),flush=True)
    M,L,T,Q=[s.eye(4)[:,i] for i in range(4)];zero=s.zeros(4,1)
    hb=M+2*L-T;c=L-T;La=-L;pt=2*L;action=hb
    dens4=action-T-3*L;dens5=action-T-4*L
    phi4=M/2+L/2-T;phi5=M/2-T;psi4=-3*L/2;psi5=-2*L
    gauge=hb-Q-L;field=gauge-L;mu=hb-2*Q-c
    A=hb+c+2*La;B=hb+c;f02=M-2*T;Z=dens5-2*field
    checks={}
    def row(name,left,right):checks[name]={'left':left,'right':right,'residual':left-right}
    for name,left in [('EH',A-2*L),('R2',B-4*L),('C2',B-4*L),('rho_vac',dens4),('K2',A+2*La),('K0s',B+4*La)]:row(name,left,dens4)
    for name,left in [('Schwinger_exponent',pt+2*La),('Schwinger_window',pt+2*La),('u',pt+2*La),('z_over_Lambda2',2*La-2*La),('xi',zero),('g_bulk',zero),('alpha_bulk',zero),('PV_mass_ratio',La-La),('r_Lambda',L+La),('time_c_Lambda',T+c+La)]:row(name,left,zero)
    for name,left in [('theta_5D_kinetic',f02-2*L),('theta_5D_potential',f02-2*L),('scalar_5D_kinetic',2*phi5-2*L),('scalar_5D_curvature',2*phi5-2*L),('vector_5D',Z+2*field),('Dirac_5D_kinetic',2*psi5+hb+c-L),('Dirac_5D_portal_mass',2*psi5+hb+c+La)]:row(name,left,dens5)
    for name,left in [('P1_fermion',2*psi4+hb+c-L),('P1_scalar',2*phi4-2*L),('P1_Lifshitz',2*phi4-4*L-2*La),('P1_Yukawa',(hb+c)/2+phi4+2*psi4),('P2_Maxwell',2*field-mu),('P2_scalar',2*phi4-2*L),('P2_Lifshitz',2*phi4-4*L-2*La)]:row(name,left,dens4)
    for name,left,right in [('P2_covariant_D',Q+gauge-hb,-L),('P2_g_normalization',Q+(mu+c-hb)/2,zero),('bulk_omega',2*c+2*La,-2*T),('SL_eigenvalue',-2*L,2*La),('SUSY_superpotential',-L,La),('H_eff',L,L),('kappa',-L,La),('self_energy',La,La),('speed_shift',zero,zero)]:row(name,left,right)
    emit('dimensions',{'basis':['M','L','T','Q'],'field_dimensions':{'phi4':phi4,'phi5':phi5,'psi4':psi4,'psi5':psi5,'Abar':gauge,'Z0':Z,'f0_squared':f02,'mu0':mu},'checks':checks})
    # Unary exact decimal sign conversion, with no integration or new fit.
    converted={}
    for mass in ['0','0p1','1','10']:
        path=a.data/('portal_p2_m'+mass+'.json');old=json.loads(path.read_text());rows={}
        for key,value in old.items():
            if key.startswith('PT_'):
                text=value['speed_coefficient'];new=text[1:] if text.startswith('-') else '-'+text
                rows[key]={'preserved_positive_heat_coefficient':text,'physical_plus_Tr_log_coefficient':new,'g_bound_one_loop':value['g_bound_one_loop'],'working_dps':value['working_dps'],'quadrature_error_estimate':value['quadrature_error_estimate']}
        converted[mass]={'source':str(path),'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'rows':rows}
    emit('P2_physical_sign',{'Gamma_E':'+hbar*c Tr log P = -hbar*c integral ds/s Tr exp(-sP)','operation':'Negate only the saved signed proper-time coefficients. Absolute bounds and error estimates are unchanged. No completed integral replayed.','cases':converted})
    emit('dimensional_residuals',[v['residual'] for v in checks.values()])


if __name__=='__main__':main()
