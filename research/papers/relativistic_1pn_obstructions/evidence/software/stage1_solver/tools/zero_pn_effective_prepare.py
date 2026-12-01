"""M2 Kepler diagnostic and strictly separated M3 declaration/evaluation stages."""
import argparse,hashlib,json,datetime
from pathlib import Path
import numpy as np
from scipy.integrate import quad


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def dump(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(obj,indent=2)+'\n')
def calibrate(R0,z,cfg,mode_fraction):
    rho=cfg['rho_3'];drop=cfg['delta_phi'];cs=cfg['c_s'];cg=cfg['c_gamma'];cw=cfg['c_w']
    a=2*np.pi*rho*drop**2;S=z*a;B=(a+S)*R0**2
    # Direct Gaussian self-energy integral, no E/c^2 mass prescription.
    Jco=quad(lambda k:np.exp(-k*k/np.pi),0,np.inf,epsabs=1e-13)[0]/(2*np.pi**2)
    af=.5*rho*drop**2/Jco;R=np.sqrt(B/(af+S));J=Jco/R;q=drop/J;D=rho*q
    Ef=.5*drop*D;Er=S*R;Ei=B/R
    angular=quad(lambda mu:mu*mu,-1,1,epsabs=1e-13)[0]
    Mf=rho*q*q/(4*np.pi**2*cs*cs)*angular*quad(lambda k:np.exp(-R*R*k*k/np.pi),0,np.inf,epsabs=1e-13)[0]
    Mr=Er/cw**2*quad(lambda mu:1-mu*mu,-1,1)[0]/2
    Mi=Ei/cg**2*(1+mode_fraction);M=Mf+Mr+Mi
    C=D*quad(lambda mu:1.,-1,1)[0]/2
    return dict(R_input=R0,R=R,B=B,D=D,C=C,M=M,M_flow=Mf,M_rim=Mr,M_int=Mi,M_body=Mr+Mi,E_flow=Ef,E_rim=Er,E_int=Ei,C_over_D=C/D,D_over_M=D/M,C_over_M=C/M,G_eff=(C/M)*(D/M)/(4*np.pi*rho))


def main():
    p=argparse.ArgumentParser();p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);p.add_argument('--mode',required=True,choices=['declare','evaluate']);args=p.parse_args();cfg=json.loads(args.input.read_text());rows=[]
    def emit(**r):rows.append(r);print(json.dumps(r),flush=True)
    previous=json.loads(Path(cfg['predecessor_manifest']).read_text());m1=previous['runs'][0]['result']['rows'];m2=previous['runs'][1]['result']['rows'];frac=next(r['x_gradient_fraction'] for r in m1 if r['test']=='neutral_mode' and r['order']==6)
    if args.mode=='declare':
        if args.output.exists():raise FileExistsError('Do not overwrite a predeclaration')
        groups=[]
        for z in cfg['rim_ratios']:
            isolated=[calibrate(R,z,cfg,frac) for R in cfg['calibration_radii']]
            for r in isolated:emit(test='isolated_calibration',rim_ratio=z,**r)
            slope={key:(isolated[1][key]-isolated[0][key])/(isolated[1]['R_input']-isolated[0]['R_input']) for key in ('R','D','C','M')}
            G=isolated[0]['G_eff'];masses=np.array([r['M'] for r in isolated]);mu=float(masses.prod()/masses.sum());pred=[]
            for R in cfg['reserved_radii']:
                val={k:v*R for k,v in slope.items()};val.update(R_input=R,C_over_D=isolated[0]['C_over_D'],C_over_M=isolated[0]['C_over_M'],D_over_M=isolated[0]['D_over_M']);pred.append(val);emit(test='reserved_predeclaration',rim_ratio=z,**val)
            pairpred=[]
            for d in cfg['pair_separations']:
                coeff=G*float(masses.prod());rec=dict(d=d,a1=G*masses[1]/d**2,a2=-G*masses[0]/d**2,G_eff=G,inverse_square_ratio_d_to_2d=4.,oriented_swap_normalizations=[G,-G],potential_coefficient=coeff,potential_formula='-potential_coefficient/r',energy_transfer_formula='potential_coefficient*(1/r_final-1/d)',energy_endpoint=cfg['comparison_energy_endpoint_fraction']*d,energy_at_endpoint=coeff*(1/(cfg['comparison_energy_endpoint_fraction']*d)-1/d));pairpred.append(rec);emit(test='pair_predeclaration',rim_ratio=z,**rec)
            for d in cfg['kepler_separations']:
                old=next(r for r in m2 if r['test']=='live_radial_intake' and r['rim_ratio']==z and r['d']==d)
                omega=np.sqrt(G*masses.sum()/d**3);gamma=old['gamma_monopole_zero_frequency'];v=omega*d
                # Exact zero-rim monopole cancellation is recorded alongside its raw roundoff residual.
                leading=4*z*z*np.prod(cfg['calibration_radii'])/sum(cfg['calibration_radii'])**2
                emit(test='kepler_drag',rim_ratio=z,d=d,omega_K=omega,mu_reduced=mu,raw_gamma=gamma,raw_gamma_over_mu_omega=gamma/(mu*omega),v_over_c=v/cfg['c'],leading_ratio_coefficient_of_v_over_c_power5=leading,leading_ratio=leading*(v/cfg['c'])**5,scope='Leading 2.5PN scaling; fixed-ratio unequal pair, quasi-equilibrium radii. Not a full relativistic radiation calculation.')
            groups.append(dict(rim_ratio=z,isolated=isolated,reserved_predictions=pred,pair_predictions=pairpred))
        result=dict(stage='predictions_written_before_reserved_evaluation',timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),config=cfg,source_hashes={str(Path(__file__)):sha(__file__),str(args.input):sha(args.input),cfg['predecessor_manifest']:sha(cfg['predecessor_manifest'])},neutral_mode_fraction_from_m1=frac,groups=groups,rows=rows)
        dump(args.output,result)
    else:
        pin=Path(cfg['prediction_manifest']);declaration=json.loads(pin.read_text());pin_hash=sha(pin)
        emit(test='declaration_loaded_before_evaluation',path=str(pin),sha256=pin_hash,timestamp=declaration['timestamp_utc'])
        for group in declaration['groups']:
            for pred in group['reserved_predictions']:
                measured=calibrate(pred['R_input'],group['rim_ratio'],cfg,frac)
                residual={key:measured[key]/pred[key]-1 for key in ('R','D','C','M','C_over_M','D_over_M')}
                emit(test='reserved_evaluation',rim_ratio=group['rim_ratio'],prediction=pred,measured=measured,fractional_residuals=residual)
        dump(args.output,dict(config=cfg,predeclaration_sha256=pin_hash,rows=rows,source_sha256=sha(__file__)))
if __name__=='__main__':main()
