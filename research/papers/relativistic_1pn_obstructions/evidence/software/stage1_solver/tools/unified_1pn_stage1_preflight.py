"""Structural discriminators before choosing missing nonlinear/source completions.
No trajectories, production states, or physics target assertions.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sympy as s
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    cfg = json.loads(args.input.read_text())
    rows = []

    def emit(name, **values):
        row = {'test': name, **values}
        rows.append(row)
        print(json.dumps(row), flush=True)

    # Independent constitutive slopes; fixed q_e and hbar, substrate t throughout.
    a, ep, mu, nm, nl, nr = s.symbols('alpha_H n_epsilon n_mu n_mass n_length n_radius', real=True)
    speed = -(ep+mu)/2
    impedance = (mu-ep)/2
    fine = -ep-speed
    bohr = nm-2*ep  # m_e q_e^4/(epsilon^2 hbar^3), all factors live
    cavity = speed-nl
    throat = speed-nr
    solution = s.solve([speed-a, impedance, cavity-a/2, throat-a/2, bohr-a/2], [ep, mu, nl, nr, nm], dict=True)
    emit('clock_coscaling', convention='n_X=d ln X/d ln H_slab; q_e,hbar fixed; target clock slope alpha_H/2',
         speed_slope=str(speed), impedance_slope=str(impedance), alpha_em_slope=str(fine),
         bohr_slope=str(bohr), cavity_slope=str(cavity), throat_slope=str(throat),
         full_solution=[{str(k):str(v) for k,v in sol.items()} for sol in solution],
         unmatched_fixed_mass_clock_slopes={'atomic':'0','fixed_length_cavity':str(a),'fixed_radius_throat':str(a)},
         matched_impedance_but_fixed_mass_atomic_slope=str(bohr.subs({ep:-a,nm:0})))

    # Tensor model supplied in directive, orthonormal Frobenius basis, k along z.
    Q = [s.diag(1,-1,0)/s.sqrt(2), s.Matrix([[0,1,0],[1,0,0],[0,0,0]])/s.sqrt(2),
         s.Matrix([[0,0,1],[0,0,0],[1,0,0]])/s.sqrt(2),
         s.Matrix([[0,0,0],[0,0,1],[0,1,0]])/s.sqrt(2),s.diag(-1,-1,2)/s.sqrt(6)]
    gram = s.Matrix(5,5,lambda i,j:s.trace(Q[i].T*Q[j]))
    div = s.Matrix(5,5,lambda i,j:(Q[i][:,2].T*Q[j][:,2])[0])
    K, Kd, rho = s.symbols('K_Q K_div rho_Q', positive=True)
    speeds = [(K+Kd*div[i,i])/rho for i in range(5)]
    emit('T1_quadratic_spectrum', gram=str(gram), divergence_gram=str(div),
         speed_squared=[str(v) for v in speeds], real_basis_helicity_blocks=['abs2','abs2','abs1','abs1','0'],
         kinetic_eigenvalues=[str(rho)]*5,
         rest_dust_Tij_couplings=[str(s.trace(q*s.zeros(3))) for q in Q],
         qualification='Positive rho_Q and K_Q,K_div>=0 give positive kinetic/gradient energy, but all five branches remain gapless. T_ij-only coupling supplies no Newton force between static pressureless sources.')

    # Isotropic static PPN metric: expose unfixed U^2 information, not supply EIH.
    z, U, vv, beta, gamma = s.symbols('z U v_squared beta_PPN gamma_PPN', real=True)
    # z=1/c^2; omit rest energy; L/m=-sqrt(-g00-gij vi vj/c^2)/z.
    radicand=1-2*U*z+2*beta*U**2*z**2-(1+2*gamma*U*z)*vv*z
    lag=s.expand(-(s.series(s.sqrt(radicand),z,0,3).removeO()-1)/z)
    apsidal=(2+2*gamma-beta)/3 # external PPN comparison formula, cited config
    emit('T2_missing_nonlinear_coefficient', test_particle_L_over_m=str(lag),
         PPN_perihelion_ratio=str(apsidal), gamma_one_examples=[{'beta':b,'ratio':str(apsidal.subs({gamma:1,beta:b}))} for b in cfg['beta_examples']],
         qualification='Kinematic PPN coefficient-sensitivity examples, not three constructed consistent tensor theories. Quadratic spin-2 plus linear source does not determine nonlinear beta or full EIH.')
    emit('S1_named_Nordstrom_II_comparison', conformal_factor='Omega=1-U/c^2 for exterior static solution',
         beta='1/2',gamma='-1',ratio=str(apsidal.subs({gamma:-1,beta:s.Rational(1,2)})),
         qualification='Conditional on full universal Nordstrom-II matter/field action and isolated conserved support stress; trace/Laue statement alone is not the action. PPN ratio is an external comparator, not a live orbit measurement.')

    # A source expansion alone cannot fix a general reciprocal two-body Lagrangian.
    kappa,bv,cv,w2,nw2=s.symbols('kappa_sub b_velocity c_anisotropic w_squared n_dot_w_squared')
    delta=(kappa+bv)*w2+cv*nw2
    emit('S2_missing_response', illustrative_pair_term='V_N/c^2 [kappa_sub/2*(v1^2+v2^2)+b_velocity*v1.v2+c_anisotropic*(n.v1)*(n.v2)]',
         common_boost_at_rest_coefficient=str(delta),
         controls=[{'kappa_sub':v,'b0_c0_w2_coefficient':v,'b_minus_kappa_c0_w2_coefficient':0} for v in cfg['kappa_scan']],
         ram_pressure_potential_conversion='delta_Delta_phi=t_conv*delta_p/rho_3; kappa_sub=-1+t_conv*c^2/Delta_phi for this illustrative linear conversion law',
         qualification='b_velocity,c_anisotropic,nonlinear potential and response inertia not fixed by D_mass(v). This is an underdetermination witness, not an alpha1/alpha2 calculation. t_conv has units time, since Delta_phi is a velocity potential.')

    # Reuse the low-frequency guide law as input. Do not rerun Paper 2 proof.
    u,b1,b2,A=s.symbols('u beta1 beta2 A_cubic', real=True)
    h=1-b1*u+b2*u*u
    # c(H)^2/c(H0)^2=h/( (1-2a)*h+2a )
    index=s.series(s.sqrt(((1-2*a)*h+2*a)/h),u,0,3).removeO().expand()
    linear=s.expand(index).coeff(u,1)
    quadratic=s.expand(index).coeff(u,2)
    b1sol=s.solve(linear-2,b1)[0]
    b2sol=s.solve(quadratic.subs(b1,b1sol)-s.Rational(7,4),b2)[0]
    aval=s.Rational(cfg['alpha_H_decimal'])
    emit('optical_local_2PN', input_law='c(H)^2/c0^2=h/[(1-2 alpha_H)h+2 alpha_H]', index_series=str(index),
         matched_beta1=str(b1sol),linear_thinning_quadratic=str(s.simplify(quadratic.subs({b1:b1sol,b2:0}))),
         matched_beta2=str(s.factor(b2sol)),quadratic_H_discriminant=str(s.factor(b1sol**2-4*b2sol)),
         numeric={'alpha_H':float(aval),'beta1':float(b1sol.subs(a,aval)),'beta2':float(b2sol.subs(a,aval)),
                  'linear_index_u2':float(quadratic.subs({b1:b1sol,b2:0}).subs(a,aval))},
         strong_field_counterexample='H/H0=1-beta1*u+beta2*u^2-A_cubic*u^3 has the same 2PN series and tends negative for A_cubic>0; a positive quadratic truncation alone is not a strong-field guarantee.')

    # Independent knobs in the metric completion and screened hybrid.
    f,x=s.symbols('f_sc x', positive=True)
    force_fraction=f*(1+x)*s.exp(-x)/(1-f+f*(1+x)*s.exp(-x))
    emit('hybrid_normalization', point_source_Yukawa_force_fraction=str(force_fraction),
         convention='f_sc is the unscreened coupling fraction at r/ell_drain -> 0, x=r/ell_drain',
         qualification='WEP requires composition charges; corrected universal-trace S1 and original no-EM-intake scalar have different WEP. Finite-source experiments require density/geometry form factors. No joint observational exclusion computed.')

    out={'base_commit':cfg['base_commit'],'status':'Partial structural preflight; live comparisons blocked by unspecified action/response completions',
         'config':cfg,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'input_sha256':hashlib.sha256(args.input.read_bytes()).hexdigest(),
         'evidence_sha256':{p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in cfg['evidence']},'rows':rows}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
    cases=['Unmatched,\nfixed mass/rulers','Matched impedance,\nfixed mass','Full clock\nco-scaling']
    # Slopes in units of alpha_H: derived from expressions above.
    vals=[0,2,s.Rational(1,2)]
    ax[0].bar([0,1,2],[float(v) for v in vals],label='atomic slope / alpha_H')
    ax[0].axhline(.5,color='black',linestyle='--',label='specified redshift target')
    ax[0].set_xticks([0,1,2],cases);ax[0].set_ylabel('d ln omega / d ln H, divided by alpha_H');ax[0].legend(fontsize=8)
    ax[1].bar(['|helicity| 2','|helicity| 1','helicity 0'],[float(v.subs({K:1,Kd:1,rho:1})) for v in [speeds[0],speeds[2],speeds[4]]])
    ax[1].set_ylabel('T1 speed squared');ax[1].set_title('K_Q=K_div=rho_Q=1; all gapless')
    fig.suptitle('Partial structural preflight — no orbit or wave evolution')
    path=Path(cfg['figure_output']);path.parent.mkdir(parents=True,exist_ok=True);fig.savefig(path,dpi=160);plt.close(fig)

if __name__=='__main__':
    main()
