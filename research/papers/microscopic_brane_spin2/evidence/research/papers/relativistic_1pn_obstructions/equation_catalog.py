#!/usr/bin/env python3
"""Author-maintained display inventory and explicit verification links."""
import argparse,json,hashlib,re
from pathlib import Path
ROWS=[]
def eq(key,tex,cas,dims,status='derived within declared action'):
 ROWS.append(dict(id=key,tex=tex,cas_prefixes=cas.split(),dimension_families=dims.split(),status=status))
eq('conventions',r'u=-\Phi/c^2,\quad M=m_1+m_2,\quad \mu=m_1m_2/M,\quad\nu=\mu/M,\quad\delta_{\rm mass}=(m_2-m_1)/M,', 's1.A display.metric_B', 'conventions','definitions; not dynamical predictions')
eq('scalarparent',r'S_\phi=\int dt\,d^3x\,\frac{\dot\phi^2/c_s^2-|\nabla\phi|^2}{8\pi G},\qquad S_{\rm pp}=-\sum_A m_Ac^2\int dt\,(1+\phi/c^2)\sqrt{1-v_A^2/c^2}.','s1.parent display.scalar_field_cubic','scalar_action','declared S1 parent, with c_s=c; varied/expanded, not derived from medium')
eq('sourceweight',r'q_A=m_A\left(1-\frac{v_A^2}{2c^2}\right)+O(c^{-4}),\qquad L_{{\rm free},A}=-m_Ac^2+\frac{m_Av_A^2}{2}+\frac{m_Av_A^4}{8c^2}+O(c^{-4}).','s1.charge s1.free4 s1.quadratic','scalar_action pair')
eq('scalarpair',r'L^{\rm S2}_{12}=\frac{Gm_1m_2}{r}\left[1+\frac{\kappa_{\rm sub}}{2c^2}(v_1^2+v_2^2)+\frac{\mathbf v_1\cdot\mathbf v_2-(\mathbf n\cdot\mathbf v_1)(\mathbf n\cdot\mathbf v_2)}{2c_s^2}\right].','s2.pair s1.s2_difference kernel.inverse kernel.exchange kernel.mixed_time kernel.mixed_hessian_residual kernel.control_ kernel.bih_laplacian','kernel pair')
eq('relative',r'L=\frac{\mu v^2}{2}+\frac{GM\mu}{r}+\frac{\mu}{c^2}\left[Av^4+\frac{GM}{r}(Bv^2+C\dot r^2)+D\frac{(GM)^2}{r^2}\right].','delaunay.H s1.A s1.B s1.C s1.D','relative','declared general conservative 1PN form; averaged below')
eq('delaunay',r'\frac{\Delta\varpi}{\Delta\varpi_{\rm GR}}=\frac{4A+2B+C+D}{3},\qquad\Delta\varpi_{\rm GR}=\frac{6\pi GM}{a(1-e^2)c^2}.','delaunay.ratio delaunay.average','delaunay')
eq('s1coeff',r'A=\frac{1-3\nu}{8},\quad B_{\rm S1}=-\frac{1-\nu}{2},\quad C_{\rm S1}=\frac{\nu}{2},\quad D_{\rm S1}=0,\quad\frac{\Delta\varpi_{\rm S1}}{\Delta\varpi_{\rm GR}}=-\frac16.','s1.A s1.B s1.C s1.D s1.ratio s1.s2_difference','relative delaunay')
eq('s2ratio',r'\mathcal R_{\rm S2}=\frac{1}{3}\left[\frac{1-3\nu}{2}+\kappa_{\rm sub}(1-2\nu)-\frac{\chi\nu}{2}\right],\qquad \chi=c^2/c_s^2.','s2.ratio s2.B s2.C s2.nu_independent_chi s2.testmass_fit','delaunay boost')
eq('s2ppn',r'\begin{gathered}\gamma_{\rm eff}=(\kappa_{\rm sub}-1)/2,\quad\alpha_1=-2(\kappa_{\rm sub}+1),\quad\alpha_2=\chi-1,\quad\beta_{\rm PPN}=1/2,\\ \mathcal R_{\rm S2}={2+2\gamma_{\rm eff}-\beta_{\rm PPN}\over3}+{(2\alpha_1-\alpha_2)\nu\over6}.\end{gathered}','s2.ppn_','path1_ppn','coefficient matching to the declared semi-conservative weak-body reference; no photon metric inferred')
eq('boost',r'\begin{split}\Delta L_{\mathbf w}={Gm_1m_2\over rc^2}\bigg\{&(\kappa_{\rm sub}+1)(w^2+\delta_{\rm mass}\mathbf w\cdot\mathbf v)\\&+{\chi-1\over2}\left[w^2-(\mathbf n\cdot\mathbf w)^2+\delta_{\rm mass}\{\mathbf w\cdot\mathbf v-(\mathbf n\cdot\mathbf w)(\mathbf n\cdot\mathbf v)\}\right]\bigg\}.\end{split}','s2.boost s2.boost_residual','boost')
eq('laue',r'\partial_k(x^iT^{kj})=T^{ij}+x^i\partial_kT^{kj},\qquad\int T^{ij}\,d^3x=0,\qquad M_{\rm closed}=E_{\rm closed}/c^2.','display.laue_product laue.','laue','product rule plus stationary closed-stress boundary assumption; mass identification conditional')
eq('clocks',r'c_\gamma=(\varepsilon\mu_{\rm EM})^{-1/2},\quad Z=(\mu_{\rm EM}/\varepsilon)^{1/2},\quad\alpha_{\rm em}={q_e^2\over4\pi\varepsilon\hbar c_\gamma},\quad\omega_{\rm at}\propto {m_{\rm coord}q_e^4\over\varepsilon^2\hbar^3},','clock. display.ray_speed2','clocks','declared Maxwell and matter laws; logarithmic consequences checked')
eq('clockexponents',r'n_\varepsilon=n_\mu=-\alpha_H,\qquad n_L=n_R=\alpha_H/2,\qquad n_m=-3\alpha_H/2.','clock.ne clock.nm clock.nmass clock.nlen clock.nrad','clock_exponents')
eq('coordmass',r'{m_{\rm coord}\over m}={(1+u)^2\over1-u}=1+3u+O(u^2),\qquad {d\tau\over dt}={\omega_{\rm clock}\over\omega_{\rm clock,0}}=1-u+O(u^2).','display.coord_mass display.clock_tau clock.rest','metric conventions','first-order metric expansion and declared clock normalization only')
eq('slabfunctional',r'F[H]=\int d^3x\left[\frac{T_H}{2}|\nabla H|^2+V(H)+\lambda_H\rho_3\ln(H/H_0)\right],\qquad h_{\rm slab}=H/H_0.','slab.variation','slab_functional','declared local functional, symbolically varied')
eq('slabEL',r'-T_H\nabla^2H+V^{\prime}(H)+\frac{\lambda_H\rho_3}{H}=0,\qquad\eta=-\frac{\lambda_H M}{4\pi T_HH_0r},\qquad\ell_H^2=T_H/V^{\prime\prime}(H_0).','slab.variation slab.flux slab.amplitude display.slab_linear display.screening_length2','slab_el slab_matching','far from screening scale; point-source linearization')
eq('slabmatch',r'\lambda_H={8\pi GT_HH_0^2\over\alpha_Hc^2},\qquad U_{12}=-{\lambda_H^2m_1m_2\over4\pi T_HH_0^2r},\qquad {F_H\over F_N}={4\beta_{\rm tension}\over\alpha_H^2},\quad \beta_{\rm tension}={4\pi GT_HH_0^2\over c^4}.','slab.lambda slab.pair slab.force slab.fraction','slab_matching')
eq('slabscale',r'(T_H,V,\lambda_H)\mapsto\epsilon(T_H,V,\lambda_H):\quad\eta\mapsto\eta,\quad\ell_H^2\mapsto\ell_H^2,\quad F_H/F_N\mapsto\epsilon F_H/F_N.','slab.scale_','path1_slab','overall positive static-functional scaling; no dynamical stability conclusion')
eq('optics',r'n_{\rm opt}^2=1-2\alpha_H+{2\alpha_H\over h_{\rm slab}},\quad h_{\rm slab}=1-\beta_1u+\beta_2u^2+O(u^3),\quad \beta_1={2\over\alpha_H},\quad\beta_2={4\over\alpha_H^2}-{15\over4\alpha_H}.','optics.index optics.beta1 optics.beta2','optics','constitutive optical index imposed; coefficients matched to isotropic GR')
eq('opticaldeflection',r'\widehat\alpha=4g+{15\pi\over4}g^2+O(g^3),\qquad g={GM\over bc^2},\qquad n_{\rm opt}=1+2u+{7\over4}u^2+O(u^3).','display.optics_','path1_optics optics','central isotropic optical ray; fixed asymptotic impact parameter, coordinate identification stipulated')
eq('nonlinear',r'h_{\rm global}=(1+c_1^{(H)}u)^{-p_H},\quad c_1^{(H)}={2\beta_2\over\beta_1}-\beta_1,\quad p_H={\beta_1^2\over2\beta_2-\beta_1^2},\quad \Delta h_{12}=2\beta_2u_1u_2+O(u^3).','optics.p optics.cglobal optics.superposition_cross','optics','one smooth nonlinear completion; not unique or independently predicted')
eq('densityfloor',r'\begin{gathered}L_{\rm med}={c\over\sqrt{4\pi G\rho_3}},\qquad (v_{\rm flow}/c)^2=u^2(L_{\rm med}/L)^2<q_{\rm tol}u^2,\\ L_{\rm med}\lesssim\sqrt{q_{\rm tol}}L,\qquad\rho_3\gtrsim{c^2\over4\pi G L^2q_{\rm tol}}.\end{gathered}','density. display.density_','density_floor path1_density','conditional drain-to-mass normalization; radial comparison radius L and u=GM/(Lc^2)')
eq('t1',r'\mathcal L_{T1}={\rho_Q\over2}\dot Q_{ij}\dot Q_{ij}-{K_Q\over2}(\partial_kQ_{ij})^2-{K_{\rm div}\over2}(\partial_iQ_{ij})^2+g_QQ_{ij}T^{ij}_{\rm STF},\quad c_a^2={K_Q+\lambda_aK_{\rm div}\over\rho_Q},\quad\lambda_a=(0,0,\tfrac12,\tfrac12,\tfrac23).','t1.divergence t1.moving_dust t1.dust','t1','declared STF material action; g_Q is dimensionless')
eq('fpaction',r'\begin{split}\mathcal L_{\rm FP}={a_1\over4}p^2h_{\mu\nu}h^{\mu\nu}&-{a_2\over2}(p_\mu h^{\mu\nu})(p^\rho h_{\rho\nu})+{a_3\over2}h_{\rm tr}p_\mu p_\nu h^{\mu\nu}\\&-{a_4\over4}p^2h_{\rm tr}^2-{m_{h,1}^2\over4}h_{\mu\nu}h^{\mu\nu}+{m_{h,2}^2\over4}h_{\rm tr}^2,\quad h_{\rm tr}=h^\mu{}_{\mu}.\end{split}','fp.hessian fp.determinant','fp_action','declared unreduced quadratic action; overall dimensional prefactor suppressed')
eq('fppoles',r'\omega^2=k^2+m_{h,1}^2\quad(\text{five modes}),\qquad\omega_{\rm extra}^2=k^2+{m_{h,1}^2(4m_{h,2}^2-m_{h,1}^2)\over2(m_{h,1}^2-m_{h,2}^2)}.','fp.determinant fp.pole_ fp.multiplicity_ fp.residue_','fp_poles fp_determinants','tensor units c_gw=1; restore omega/c_gw')
eq('fpdetunings',r'\operatorname{Res}_{\rm trace}=-2/\epsilon_{\rm det},\qquad\operatorname{eig}K_{\rm vector}=(-1,+1),\qquad w_{\rm trace}^{(0,m)}=(-\tfrac12,-\tfrac13),\qquad\gamma_{\rm PPN}^{m\to0}=\tfrac12.','fp.massless_residue fp.vector_kinetic fp.exchange_ fp.gamma fp.light_ratio','fp_poles','specified trace/vector ablations and conserved-source normalization')
eq('metriccoeff',r'A={1-3\nu\over8},\quad B=\gamma_{\rm PPN}+\tfrac12+\tfrac\nu2,\quad C=\tfrac\nu2,\quad D=\tfrac12-\beta_{\rm PPN},\quad \mathcal R={2+2\gamma_{\rm PPN}-\beta_{\rm PPN}\over3}.','ppn.ratio ppn.eh ppn.linear display.metric_B_residual display.metric_C_residual','eh delaunay','declared metric action coefficients; EIH/GR reference by construction')
eq('t3b',r'A_E(\phi_E)=1+\alpha_0\phi_E,\quad f_{\rm sc}={\alpha_0^2\over1+\alpha_0^2},\quad\gamma_{\rm PPN}=1-2f_{\rm sc},\quad\beta_{\rm PPN}=1-\tfrac12f_{\rm sc}^2,\quad\mathcal R=1-\tfrac43f_{\rm sc}+\tfrac16f_{\rm sc}^2.','t3b.','t3b','declared linear Einstein-frame conformal matter law, not generic scalar tensor theory')
eq('quadsource',r'\rho={1\over2}I_{ij}\partial_i\partial_jg_\sigma,\qquad j_i=-{1\over2}\dot I_{ij}\partial_jg_\sigma,\qquad T_{ij}={1\over2}\ddot I_{ij}g_\sigma,\qquad \dot\rho+\partial_i j_i=0,\quad\dot j_i+\partial_jT_{ij}=0.','source.','quadrupole_source','prescribed conserved signed perturbation, not positive binary matter')
eq('wave',r'\ddot h^{\rm TT}_{ij}-c_{\rm gw}^2\nabla^2h^{\rm TT}_{ij}={16\pi G\over c_{\rm gw}^2}T^{\rm TT}_{ij},\qquad P_{\rm GR}={G\over5c_{\rm gw}^5}\left\langle\dddot I_{ij}\dddot I_{ij}\right\rangle.','kepler.quad_norm kepler.pm','wave quadrupole_power','imposed TT wave equation and reference radiation normalization')
eq('ttkernels',r'\begin{gathered}\mathcal A_G={\operatorname{erf}(r/\sqrt2\sigma)\over4\pi r},\quad \mathcal C={(r+\sigma^2/r)\operatorname{erf}(r/\sqrt2\sigma)+\sqrt{2/\pi}\sigma e^{-r^2/(2\sigma^2)}\over8\pi},\\ F=G_{\rm out}*g_\sigma,\quad F_2=(\mathcal A_G-F)/k^2,\quad F_4=\mathcal C/k^2-F_2/k^2.\end{gathered}','tt.','tt_kernel')
eq('ttpolar',r'\mathcal K_{\rm polar}=F-{2F_2^{\prime}\over r}+{F_4^{\prime\prime}\over r^2}-{F_4^{\prime}\over r^3}.','display.tt_polar tt.','tt_kernel')
eq('t1power',r'P_a\propto {\mathcal N_a\over c_a^3}\exp[-\sigma^2\omega^2/c_a^2],\qquad(\mathcal N_{\rm TT},\mathcal N_{\rm V},\mathcal N_{\rm S})\propto(1,1,\tfrac12).','t1.angular display.phase_space display.gaussian_power','t1_power','on-shell radial phase space and Gaussian form factor; source normalization fixed')
eq('aether',r'\begin{gathered}s_2^2={1\over1-c_{13}},\qquad \alpha_1=-{8(c_3^2+c_1c_4)\over2c_1-c_1^2+c_3^2},\\ \alpha_2={\alpha_1\over2}-{(c_1+2c_3-c_4)(2c_1+3c_2+c_3+c_4)\over c_{123}(2-c_{14})}.\end{gathered}','aether. display.aether_form_difference','aether','published Einstein-aether comparator, universal metric matter coupling assumed')
eq('aetherzero',r'c_4=-c_3^2/c_1,\qquad c_2={-2c_1^2-c_1c_3+c_3^2\over3c_1},\qquad c_{13}=1-(1+\Delta_c)^{-2},\quad\Delta_c=c_{\rm gw}/c_\gamma-1.','aether.zero aether.speed_inverse','aether','nondegenerate zero-PPN surfaces and exact speed inversion')
eq('aetherlimit',r'\begin{gathered}c_4=-c_1+2q-q^2/c_1,\quad c_2=-q+q^2/(3c_1),\quad c_{14}=2q-q^2/c_1,\quad c_{123}=q^2/(3c_1),\\ s_{\rm V}^2\sim {c_1\over2q},\qquad s_{\rm S}^2={q\over3(2c_1-q)(1-q)}\longrightarrow0.\end{gathered}','display.aether_path_ display.aether_endpoint_ display.aether_vector_path display.aether_vector_pole_coefficient display.aether_scalar_','aether','path q=c13 to zero on exact zero-PPN surface at fixed nonzero c1; raw scalar endpoint is indeterminate')
eq('yukawa',r'\begin{gathered}\mathcal A_Y={3(x\cosh x-\sinh x)\over x^3}(1+y)e^{-y},\quad x=R/\ell_{\rm drain},\ y=r/\ell_{\rm drain},\\ f_{\rm eff}={f_{\rm sc}\mathcal A_Y\over1-f_{\rm sc}+f_{\rm sc}\mathcal A_Y},\quad\alpha_Y={f_{\rm sc}\over1-f_{\rm sc}}.\end{gathered}','bounds.sphere bounds.effective bounds.alphaY','yukawa','uniform spherical source and attractive residual scalar')
eq('bounds',r'|\mathcal E_{\rm WEP}|\simeq f_{\rm eff}|\Delta f_{\rm EM}|\quad(\mathrm{T3a}),\qquad \gamma_{\rm apparent}-1=-2f_{\rm eff}\quad(\mathrm{T3a},\mathrm{T3b}).','bounds.gamma display.wep_inversion display.cassini_inversion','bounds','declared missing-binding charge and one-radius solar calibration template; not a likelihood')
eq('kepler',r'\begin{gathered}(1/r)_{n_{\rm h}}=J_{n_{\rm h}}(n_{\rm h}e)/a,\quad (v^2)_{n_{\rm h}}=2G_NMJ_{n_{\rm h}}(n_{\rm h}e)/a,\\ x_{n_{\rm h}}={a\over2n_{\rm h}}[J_{n_{\rm h}-1}(n_{\rm h}e)-J_{n_{\rm h}+1}(n_{\rm h}e)],\quad y_{n_{\rm h}}=-{ia\sqrt{1-e^2}\over2n_{\rm h}}[J_{n_{\rm h}-1}(n_{\rm h}e)+J_{n_{\rm h}+1}(n_{\rm h}e)].\end{gathered}','kepler.','kepler')
eq('moments',r'Q_{\rm mon}=b_{\rm mon}{G_Nm_1m_2\over c^2r},\quad \mathbf D_{\rm sc}=\mu\delta_{\rm charge}\mathbf r,\quad \alpha_A={d\ln m_A\over d\phi_E},\quad {\alpha_A\over\alpha_0}=1-2s_A,\quad\delta_{\rm charge}=-2\Delta s.','t3b.beta0 display.charge_difference','scalar_moments','declared radiative moments and sensitivity convention; no neutron-star solution')
eq('powers',r'P_{\rm mon}={G_{\rm scalar}\over c}\langle\dot Q_{\rm mon}^2\rangle,\quad P_{\rm dip}={G_{\rm scalar}\over3c^3}\langle\ddot{\mathbf D}_{\rm sc}^{\,2}\rangle,\quad {P_{\rm scalar\ quad}\over P_{\rm GR}}={f_{\rm sc}\over6},\quad G_{\rm scalar}=f_{\rm sc}G_N.','kepler.scalar_quad kepler.pm','scalar_power','fixed-orbit weak-field radiation diagnostic; separately normalized channels')
eq('threshold',r'\mathcal S_{\ell n_{\rm h}}=\left[1-{\mu_\omega^2\over n_{\rm h}^2\Omega^2}\right]^{\ell+1/2}\!\mathbf1_{n_{\rm h}\Omega>\mu_\omega},\quad \mu_\omega=c/\ell_{\rm drain},\qquad\ell=0,1,2.','kepler.threshold radiation.phase','threshold','massive multipole phase space, prescribed source charges')
eq('trilogyunits',r'\rho_3=\int_{-H_0/2}^{H_0/2}\rho_4\,dw=\rho_4H_0,\qquad E_{\rm faces}=\tfrac12 B_{\rm face}\dot q_{\rm face}^2+\tfrac12 B_{\rm face}(-\dot q_{\rm face})^2=B_{\rm face}\dot q_{\rm face}^2.','trilogy. display.face_energy','trilogy_units faces','uniform projection and equal opposite-face inertias are separate premises')

def modern_fractions(tex):
 # Convert old braced infix fractions to amsmath syntax without changing the expression.
 def group(i):
  parts=[]
  while i<len(tex) and tex[i]!='}':
   if tex[i]=='{':
    inner,i=group(i+1);parts.append(inner)
   else:parts.append(tex[i]);i+=1
  content=''.join(parts)
  # Nested groups are already converted; find an infix at this level.
  depth=0;cut=None
  for j,ch in enumerate(content):
   if ch=='{':depth+=1
   elif ch=='}':depth-=1
   elif depth==0 and content.startswith(r'\over',j):cut=j;break
  if cut is not None:return r'\frac{'+content[:cut]+'}{'+content[cut+5:]+'}',i+1
  return '{'+content+'}',i+1
 out=[];i=0
 while i<len(tex):
  if tex[i]=='{':v,i=group(i+1);out.append(v)
  else:out.append(tex[i]);i+=1
 return ''.join(out)

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.input);out=Path(a.output);(out/'equations').mkdir(exist_ok=True)
 for row in ROWS:
  row['tex']=modern_fractions(row['tex'])
  (out/'equations'/f"{row['id']}.tex").write_text('\\begin{equation}\\label{eq:'+row['id']+'}\n'+row['tex']+'\n\\end{equation}\n')
 (out/'EQUATIONS.json').write_text(json.dumps({'qualification':'Explicit author-maintained mapping. A paired consistency check of a declared law is not a derivation of that law; dimensions do not check coefficients. Prefix expansion is recorded by validate_package.py.','equations':ROWS,'presentation_aliases':{'n_opt':'nindex','n_h':'n','A_G':'Aker','D_sc':'Ddip','dot_q_face':'v'},'alias_scope':'Presentation names disambiguated in Round 1; registry aliases denote the same dimension operands, not a physical identification.'},indent=2)+'\n')
 source=root/'evidence/software/stage1_solver/reports/unified_1pn_stage2_methods.md';text=source.read_text();displays=re.findall(r'\\\[(.*?)\\\]',text,re.S)
 links=[['fpaction'],['fppoles'],['fppoles'],['ttkernels'],['aether'],['kepler'],['kepler'],['powers']]
 if len(displays)!=len(links):raise ValueError(('Unexpected frozen display count',len(displays)))
 inventory=[{'ordinal':i+1,'literal':v,'sha256':hashlib.sha256(v.encode()).hexdigest(),'paper3_equations':links[i]} for i,v in enumerate(displays)]
 (out/'STAGE2_DISPLAY_INVENTORY.json').write_text(json.dumps({'source':str(source.relative_to(root)),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'displays':inventory},indent=2)+'\n')
 print(json.dumps({'displays':len(ROWS),'stage2_methods_displays':len(displays)}))
if __name__=='__main__':main()
