"""Read-only equation-family audit and symbol registry; never imports old solvers.

Dimensions certify the encoded expressions, not their coefficients, physical
identifications, or arbitrary LaTeX. A hashed display inventory makes that
coverage boundary inspectable. Deliberately invalid old checklist controls stay
visible and are not counted as successful physical equations.
"""
import argparse
import hashlib
import json
import re
from pathlib import Path
import sympy as s


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();cfg=json.loads(args.input.read_text());rows=[]
    sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
    def emit(test,**kw):
        row={'test':test,**kw};rows.append(row);print(json.dumps(row),flush=True)
    old=json.loads(Path(cfg['prior_audit']).read_text());dims={}
    for row in old['rows']:
        if row['test']=='symbol':
            dims[row['symbol']]=s.Matrix([s.Rational(x) for x in row['exponents']])
        elif row['test']=='dimension_check':
            residual=s.Matrix([s.Rational(x) for x in row['lhs']])-s.Matrix([s.Rational(x) for x in row['rhs']])
            emit('inherited_check',name=row['name'],lhs=row['lhs'],rhs=row['rhs'],residual=list(map(str,residual)),compatible=all(x==0 for x in residual),scope=row.get('scope',''),origin=cfg['prior_audit'])
    M,L,T,Q,Th=[s.eye(5)[:,i] for i in range(5)];Z=s.zeros(5,1);E=M+2*L-2*T
    def reg(names,dim,meaning):
        for name in names.split():
            dims[name]=dim;emit('new_symbol',symbol=name,exponents=list(map(str,dim)),meaning=meaning)
    # Reconcile overloaded inherited symbols without changing the old record.
    dims['phi_flow']=dims.pop('phi');dims['Delta_phi_flow']=dims.pop('Delta_phi');dims.pop('beta_H')
    reg('phi Phi phi_grav',2*L-2*T,'gravitational potential, not the carrier velocity potential')
    reg('varphi_E h_slab h_munu Q_ij Omega_conformal metric_A metric_B',Z,'distinct dimensionless scalar, slab ratio, metric, nematic tensor, conformal factor and metric lapse/spatial factors')
    reg('t_conv',T,'material conversion response time')
    reg('lambda_H',2*L-2*T,'coefficient of rho_matter log(H/H0)')
    reg('ell_H ell_drain L_med r a_orbit b_impact sigma_source',L,'physical lengths, with distinct roles')
    reg('rho_matter',M-3*L,'3D mass source density')
    reg('rho_Q',M-L,'inertia density for dimensionless nematic Q, not physical mass density')
    reg('K_Q K_div',E-L,'gradient moduli for dimensionless Q')
    reg('T_munu',E-3*L,'all stress-energy components in x0=c t coordinates')
    reg('I_ij',M+2*L,'STF mass quadrupole; not nematic Q or volume discharge')
    reg('j_matter',M-2*L-T,'mass current: T0i=c j_i')
    reg('P_quad P_mon P_dip power',E-T,'power')
    reg('Omega_LT Omega_orbit m_phi_frequency',-T,'frequencies; scalar mass threshold is a frequency here')
    reg('m_FP_invlength m_phi_invlength',-L,'inverse Compton lengths, not masses in kilograms')
    reg('G_N G_aether G_scalar',3*L-M-2*T,'independent coupling normalizations')
    reg('c_gw c_gamma0',L-T,'tensor and bare optical speeds; not the bulk-loaded optical speed')
    reg('hbar action',E+T,'action, with radians dimensionless in frequency conventions')
    reg('mu_red body_mass',M,'reduced and body masses')
    reg('p_canonical J_orbit',M+L-T,'p_canonical is momentum; J_orbit replaced below by angular momentum')
    reg('J_orbit spin_J',M+2*L-T,'angular momentum')
    reg('Q_scalar_mass',M,'radiative scalar monopole in mass units; independent of Q_d')
    reg('D_scalar_mass',M+L,'scalar dipole moment')
    reg('beta_ev',-L,'Paper 2 spatial evanescence beta')
    reg('Z_EM',M+2*L-T-2*Q,'wave impedance sqrt(mu_EM/epsilon_EM)')
    reg('alpha_H alpha_em alpha_1 alpha_2 alpha_hat1 alpha_hat2 alpha_Y alpha_0 beta_PPN beta_1 beta_2 beta_H_optical beta_tension beta_0 f_b f_sc f_eff Delta_f_EM Delta_e_EM Delta_s_EM Delta_s kappa_sub kappa_EM kappa_neut b_mon n_epsilon n_mu n_L n_R n_m epsilon_TDiff a_1 a_2 a_3 a_4 c_1 c_2 c_3 c_4 c13 c14 c123 nu eccentricity A_Ham B_Ham C_Ham D_Ham u_potential',Z,'dimensionless but physically distinct; equal units never identify their values')
    # Parser checks every additive term, not just the dimension of the final sum.
    symbols={name:s.Symbol(name) for name in dims};checks=[];bad=[]
    def dimension(expr):
        if expr.is_Number or expr==s.pi:return Z
        if expr.is_Symbol:return dims[str(expr)]
        if expr.is_Mul:return sum((dimension(x) for x in expr.args),Z)
        if expr.is_Pow:
            if expr.exp.free_symbols:raise ValueError('Nonconstant exponent in dimensional expression')
            return dimension(expr.base)*expr.exp
        if expr.is_Add:
            dd=[dimension(x) for x in expr.args]
            if any(d!=dd[0] for d in dd):raise ValueError('Incompatible additive terms: '+str(expr))
            return dd[0]
        raise ValueError('Unencoded expression '+str(expr))
    def ck(name,expr,target,sector):
        parsed=s.sympify(expr,locals=symbols,evaluate=False);actual=dimension(parsed);expected=dims[target] if isinstance(target,str) else target
        residue=actual-expected;compatible=all(x==0 for x in residue)
        item={'name':name,'expression':expr,'lhs':list(map(str,actual)),'rhs':list(map(str,expected)),'residual':list(map(str,residue)),'compatible':compatible,'sector':sector}
        checks.append(item);emit('new_dimension_check',**item)
        if not compatible:bad.append(name)
    # The previous 101 checks cover carrier, EM, angular lattice, bulk, CV and return.
    # These complete the P3 load-bearing families and new P1/P2 cross-sector joins.
    formulas=[
      ('ram pressure conversion','t_conv*P3/rho_3','phi_flow','join'),
      ('S2 scalar time kinetic density','(phi/t)**2/c_s**2/G_N',E-3*L,'scalar'),
      ('S2 scalar gradient density','(phi/r)**2/G_N',E-3*L,'scalar'),
      ('S2 point coupling','body_mass*phi','energy','scalar'),
      ('trace source wave equation','G_N*T_munu/c**2',-2*T,'scalar-PDE'),
      ('potential Poisson source','G_N*rho_matter',-2*T,'scalar'),
      ('scalar Laplacian','phi/r**2',-2*T,'scalar'),
      ('S1 conformal perturbation','phi/c**2',Z,'scalar'),
      ('covariant scalar action with x0=ct','c**3/G_N*(Omega_conformal/r)**2*r**4','action','scalar'),
      ('S2 velocity weight','kappa_sub*velocity**2/c**2',Z,'scalar'),
      ('Fokker Newton term','G_N*body_mass**2/r','energy','orbit'),
      ('Fokker Darwin retardation','G_N*body_mass**2/r*velocity**2/c_s**2','energy','orbit'),
      ('Fokker boost term','G_N*body_mass**2/r*velocity**2/c**2','energy','orbit'),
      ('Hamiltonian kinetic','p_canonical**2/mu_red','energy','orbit'),
      ('Hamiltonian quartic','A_Ham*p_canonical**4/mu_red**3/c**2','energy','orbit'),
      ('Hamiltonian p2 potential','B_Ham*G_N*body_mass/r*p_canonical**2/mu_red/c**2','energy','orbit'),
      ('Hamiltonian radial p2','C_Ham*G_N*body_mass/r*p_canonical**2/mu_red/c**2','energy','orbit'),
      ('Hamiltonian G2','D_Ham*(G_N*body_mass)**2*mu_red/r**2/c**2','energy','orbit'),
      ('Delaunay action','mu_red*(G_N*body_mass*a_orbit)**(1/2)','J_orbit','orbit'),
      ('Delaunay apsidal frequency','energy/J_orbit','Omega_orbit','orbit'),
      ('GR apsidal angle','G_N*body_mass/(a_orbit*c**2)',Z,'orbit'),
      ('stored ringing mass','energy/c_w**2','body_mass','elastic'),
      ('slab gradient density','T_H*(H_slab/r)**2',E-3*L,'slab'),
      ('slab restoring density','K_ord*H_slab**2',E-3*L,'slab'),
      ('slab log coupling density','lambda_H*rho_matter',E-3*L,'slab'),
      ('slab EL gradient','T_H*H_slab/r**2',E-4*L,'slab'),
      ('slab EL source','lambda_H*rho_matter/H_slab',E-4*L,'slab'),
      ('lambda corrected','8*pi*G_N*T_H*H0**2/(alpha_H*c**2)','lambda_H','slab'),
      ('slab source amplitude','lambda_H*body_mass/(4*pi*T_H*H0)',2*L,'slab'),
      ('slab pair attraction','lambda_H**2*body_mass**2/(4*pi*T_H*H0**2*r**2)','force','slab'),
      ('ell screening','(T_H/K_ord)**(1/2)','ell_H','slab'),
      ('tension ratio','4*pi*G_N*T_H*H0**2/c**4','beta_tension','slab'),
      ('force ratio','4*beta_tension/alpha_H**2',Z,'slab'),
      ('density floor','c**2/(4*pi*G_N*r**2)','rho_3','slab'),
      ('medium length','c/(4*pi*G_N*rho_3)**(1/2)','L_med','slab'),
      ('optical drag','(G_N*body_mass/(r*c**2))**2*(L_med/r)**2',Z,'slab'),
      ('height ratio','H_slab/H0','h_slab','optics'),
      ('optical exponent1','2/alpha_H','beta_1','optics'),
      ('optical exponent2','4/alpha_H**2-15/(4*alpha_H)','beta_2','optics'),
      ('slab Yukawa argument','r/ell_H',Z,'slab'),
      ('impedance','(mu_EM/epsilon_EM)**(1/2)','Z_EM','clocks'),
      ('fine structure','q_e**2/(4*pi*epsilon_EM*hbar*c_gamma)','alpha_em','clocks'),
      ('Bohr length','epsilon_EM*hbar**2/(body_mass*q_e**2)','R_e','clocks'),
      ('Bohr frequency','body_mass*q_e**4/(epsilon_EM**2*hbar**3)','omega_clock','clocks'),
      ('cavity frequency','c_gamma/R_e','omega_clock','clocks'),
      ('throat frequency','c_gamma/R_g','omega_clock','clocks'),
      ('metric coordinate mass','body_mass*metric_B**2/metric_A','body_mass','clocks'),
      ('ray Hamiltonian','c_gamma*p_canonical','energy','rays'),
      ('light deflection','G_N*body_mass/(b_impact*c**2)',Z,'rays'),
      ('Shapiro time','G_N*body_mass/c**3','t','rays'),
      ('T1 kinetic density','rho_Q*(Q_ij/t)**2',E-3*L,'tensor'),
      ('T1 gradient density','K_Q*(Q_ij/r)**2',E-3*L,'tensor'),
      ('T1 divergence density','K_div*(Q_ij/r)**2',E-3*L,'tensor'),
      ('T1 stress coupling','Q_ij*T_munu',E-3*L,'tensor'),
      ('T1 dispersion','K_Q/rho_Q*k**2',-2*T,'tensor'),
      ('FP time kinetic density','c_gw**2/G_N*(h_munu/t)**2',E-3*L,'tensor'),
      ('FP spatial density','c_gw**4/G_N*(h_munu/r)**2',E-3*L,'tensor'),
      ('FP mass density','c_gw**4/G_N*m_FP_invlength**2*h_munu**2',E-3*L,'tensor'),
      ('FP source coupling','h_munu*T_munu',E-3*L,'tensor'),
      ('FP wave RHS','G_N*T_munu/c_gw**2',-2*T,'tensor'),
      ('massive dispersion','c_gw**2*(k**2+m_FP_invlength**2)',-2*T,'tensor'),
      ('Einstein-Hilbert action','c**3/G_N/r**2*r**4','action','tensor'),
      ('Lense-Thirring','G_N*spin_J/(c**2*r**3)','Omega_LT','tensor'),
      ('quadrupole','rho_matter*r**5','I_ij','waves'),
      ('conserved density source','I_ij*f_R/r**2','rho_matter','waves'),
      ('conserved current source','I_ij/t*f_R/r','j_matter','waves'),
      ('conserved stress source','I_ij/t**2*f_R','T_munu','waves'),
      ('T00 convention','rho_matter*c**2','T_munu','waves'),
      ('T0i convention','c*j_matter','T_munu','waves'),
      ('mass continuity','j_matter/r',dims['rho_matter']-T,'waves'),
      ('momentum continuity','T_munu/r',dims['j_matter']-T,'waves'),
      ('TT amplitude','G_N*I_ij*omega**2/(c_gw**4*r)','h_munu','waves'),
      ('TT energy','c_gw**2/G_N*(h_munu/t)**2*r**3','energy','waves'),
      ('TT work','T_munu*h_munu*r**3','energy','waves'),
      ('TT flux','c_gw**3/G_N*(h_munu/t)**2*r**2','power','waves'),
      ('quadrupole power','2*G_N*I_ij**2*omega**6/(5*c_gw**5)','P_quad','waves'),
      ('Gaussian exponent','sigma_source**2*omega**2/c_gw**2',Z,'waves'),
      ('Helmholtz Green','1/r',-L,'waves'),
      ('inverse Laplace of Green','1/(r*k**2)',L,'waves'),
      ('inverse bi-Laplace of Green','1/(r*k**4)',3*L,'waves'),
      ('midpoint dispersion argument','omega*t',Z,'waves'),
      ('midpoint spatial k','1/(t*c_gw)','k','waves'),
      ('Kepler frequency','(G_N*body_mass/a_orbit**3)**(1/2)','Omega_orbit','binary'),
      ('Peters Mathews','G_N**4*mu_red**2*body_mass**3/(c**5*a_orbit**5)','P_quad','binary'),
      ('scalar monopole moment','b_mon*G_N*body_mass**2/(c**2*r)','Q_scalar_mass','binary'),
      ('scalar monopole power','G_scalar/c*(Q_scalar_mass/t)**2','P_mon','binary'),
      ('scalar dipole moment','mu_red*Delta_s*r','D_scalar_mass','binary'),
      ('scalar dipole power','G_scalar/c**3*(D_scalar_mass/t**2)**2','P_dip','binary'),
      ('scalar quadrupole power','G_scalar/c**5*(I_ij/t**3)**2','P_quad','binary'),
      ('mass screening frequency','c/ell_drain','m_phi_frequency','binary'),
      ('mass threshold','m_phi_frequency**2/Omega_orbit**2',Z,'binary'),
      ('dipole enhancement','c**2*a_orbit/(G_N*body_mass)',Z,'binary'),
      ('scalar force fraction','f_sc/(1-f_sc)',Z,'binary'),
      ('aether spin2 ratio','1/(1-c13)',Z,'aether'),
      ('aether alpha1','-8*(c_3**2+c_1*c_4)/(2*c_1-c_1**2+c_3**2)',Z,'aether'),
      ('aether alpha2 correction','(c_1+2*c_3-c_4)*(2*c_1+3*c_2+c_3+c_4)/(c123*(2-c14))',Z,'aether'),
      ('aether GN normalization','G_aether/(1-c14/2)','G_N','aether'),
      ('speed-lock diagnostic','c_gw/c_gamma-1',Z,'aether'),
      ('two-sided projected mass','rho_4*H0','rho_3','join'),
      ('two-sided projected angular stiffness','C_curl4*H0','C_curl3','join'),
      ('projected bulk reference inertia','I_b4*H0','I_b3','join'),
      ('bulk damping coefficient','I_b4*omega0','gamma_b4','join'),
      ('bulk optical loss per wavelength','gamma_b4/(I_b4*omega)',Z,'join'),
      ('evanescent tail exponent','beta_ev*H0',Z,'join'),
      ('finite-core EM inertia','q_e**2/(epsilon_EM*R_e*c_gamma**2)','body_mass','join'),
      ('electric-to-gravity ratio','q_e**2/(epsilon_EM*G_N*body_mass**2)',Z,'join'),
      ('Peierls spring offset','F_plaquette/Theta_unit',Z,'join'),
      ('normal thrust','rho_4*Q_4**2/r**3','force','join'),
      ('normal ambient-pressure thrust','P4*r**3','force','join'),
      ('surface-tension normal load','T_z*z0/r**2','load_w','join')]
    for formula in formulas:ck(*formula)
    registry={
      'C':['C_push','C_curl3','C_curl4','compactness'],
      'H':['H_slab','H_EM','Hamiltonian','I_b4'],
      'D':['D_mass','D_EM','gamma_b4','D_scalar_mass','D_Ham'],
      'Q':['Q_d','Q_4','q_e','Q_ij','Q_scalar_mass','I_ij'],
      'mu':['mu_EM','mu_el3','mu_el4','mu_red'],
      'phi':['phi_flow','Delta_phi_flow','phi_grav','Phi','varphi_E'],
      'h':['h_slab','h_munu'],
      'alpha':['alpha_H','alpha_em','alpha_1','alpha_2','alpha_hat1','alpha_hat2','alpha_Y','alpha_0'],
      'beta':['beta_PPN','beta_1','beta_2','beta_H_optical','beta_tension','beta_0','beta_ev'],
      'f':['f_R','f_b','f_sc','f_eff','Delta_f_EM','Delta_e_EM','Delta_s_EM'],
      'kappa':['kappa_sub','kappa_EM','kappa_neut'],
      'speeds':['c_s','c_gamma','c_gamma0','c_w','c_gw','c'],
      'tensor_mass':['m_FP_invlength','m_phi_invlength','m_phi_frequency','body_mass'],
      'a':['a','a_orbit','a_lat','a_1','a_2','a_3','a_4'],
      'rho':['rho_3','rho_4','rho_U3','rho_U4','rho_Q','rho_e'],
      'time':['t','tau','t_conv']}
    notes={
      'beta':'Locked Paper 2 beta_H=-d ln H/d u equals beta_1 at u=0; old audit beta_H was the DIFFERENT tension ratio. Canonical beta_tension repairs the registry only; locked artifacts are not edited. beta_ev has inverse-length units.',
      'f':'Delta_f_EM (Paper 2) and Delta_e_EM (Stage 1) denote the same illustrative EM energy-fraction contrast. Delta_s_EM is the scalar charge-to-mass contrast and requires a coupling assumption; never identify these solely by dimensions.',
      'kappa':'All velocity weights use D(v)/D0=1+kappa v^2/(2c^2). Matching this definition does not derive the nonmetric S2 law from a drain.',
      'tensor_mass':'Stage 2 spin-2 matrices set c_gw=1 and use m1sq,m2sq as inverse-length squared; restore omega/c_gw before comparing SI masses.',
      'time':'t evolves all fields; tau is operational time. Identical dimensions cannot justify a tau rescaling of substrate equations.',
      'rho':'Angular inertia, nematic inertia and physical mass density are distinct even where some numerical coefficients equal 4.'}
    emit('trilogy_registry',families={k:[{'symbol':x,'exponents':list(map(str,dims[x]))} for x in v] for k,v in registry.items()},semantic_reconciliations=notes,aliases={'gamma_b':'gamma_b4 in a 4D bulk density','mathcal_C':'2 G_eff M/(R c^2) in Paper 1; some notes use G M/(R c^2): factor 2 must be stated','phi_E':'varphi_E','H_0':'H0'})
    H,rho,b,dot=s.symbols('H0 rho4 b_face Udot',positive=True);w=s.symbols('w',real=True)
    emit('two_face_and_projection_algebra',equal_opposite_face_kinetic=str(s.expand(b*dot**2/2+b*(-dot)**2/2)),uniform_density_projection=str(s.integrate(rho,(w,-H/2,H/2))),warning='Two faces add once; the full-thickness integral already counts both halves. Dimensions cannot detect a mistaken factor 2 or 4 pi.')
    unit=next(r for r in old['rows'] if r['test']=='unit_registry')
    emit('four_box_unit_registry',inherited=unit,corrections={'observational_beta_H':'Use beta_tension for the tension ratio, beta_1 for optical thickness response.'},speed_ratios={'loaded_over_bare':0.484346/(.5**.5),'time_unit_when_loaded_optics_equals_physical_c':'T_*=0.484346 L_*/c_physical'},physical_conversion={n:' * '.join(str(b)+'^('+str(v)+')' for b,v in zip(['M_*','L_*','T_*','Q_*','Theta_*'],d)) for n,d in dims.items()},obligation='Independent boxes require independent calibrated units. The tensor/reference c=1 is not automatically the loaded optical speed in a shared physical box.')
    inventory=[]
    pattern=re.compile(r'\\begin\{(equation\*?|align\*?|gather\*?)\}[\s\S]*?\\end\{\1\}|\\\[[\s\S]*?\\\]')
    for path in cfg['equation_sources']:
        text=Path(path).read_text();displays=[]
        for match in pattern.finditer(text):displays.append({'line':text[:match.start()].count('\n')+1,'sha256':hashlib.sha256(match.group().encode()).hexdigest(),'text':match.group()})
        inventory.append({'path':path,'sha256':sha(path),'displays':displays})
    emit('equation_inventory',sources=inventory,coverage='Encoded equation families plus inherited 101 checks; display inventory is for completeness review, not an automatic LaTeX semantic proof. Inline equations, signs, coefficients, contractions and physical identifications require human review.')
    compatible_old=sum(r['test']=='inherited_check' and r['compatible'] for r in rows)
    emit('audit_totals',inherited_compatible=compatible_old,inherited_deliberate_invalid=sum(r['test']=='inherited_check' and not r['compatible'] for r in rows),new_checks=len(checks),new_compatible=sum(r['compatible'] for r in checks),symbols=len(dims),new_mismatches=bad,qualification='Every encoded expression is evaluated; no claim of automated proof of every unparsed manuscript expression.')
    deps=[cfg['prior_audit'],cfg['checklist']]+cfg['equation_sources']
    args.output.write_text(json.dumps({'base_commit':cfg['base_commit'],'paper_checkpoints':cfg['paper_checkpoints'],'source_sha256':sha(__file__),'input_sha256':sha(args.input),'dependency_sha256':{p:sha(p) for p in deps},'rows':rows},indent=2)+'\n')
    # No physics outcome assertion; mismatches are reported for review.


if __name__=='__main__':main()
