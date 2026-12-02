#!/usr/bin/env python3
from common import *

def longtable(cols,header,body,caption,label):
 cols=cols.replace('p{',r'>{\raggedright\arraybackslash}p{')
 return r'\begingroup\small\setlength{\tabcolsep}{4pt}'+ '\n'+r'\begin{longtable}{'+cols+'}\n'+r'\caption{'+caption+r'}\label{'+label+r'}\\'+ '\n'+r'\toprule '+header+r'\\\midrule\endfirsthead'+ '\n'+r'\toprule '+header+r'\\\midrule\endhead'+ '\n'+r'\midrule\multicolumn{'+str(header.count('&')+1)+r'}{r}{Continued on next page}\endfoot\bottomrule\endlastfoot'+'\n'+body+'\n'+r'\end{longtable}\endgroup'+'\n'
def notation_meaning(row):
 return {
  'x0':r'$ct$',
  'Phi,Psi':r'Dimensionless potentials; $g_{00}=1+2\Phi$, $g_{ij}=-(1-2\Psi)\delta_{ij}$',
  'U':r'Positive $GM/(c^2r)$; $\Phi=\Psi=-U$ in GR',
  'N_i':r'ADM shift, with $\mathrm dx^i+N^i\mathrm dt$',
  'Lambda':r'Inverse-length ultraviolet scale; low energy means $E/(\hbar c)\ll\Lambda$',
  'Q':r'Dimensionless loop cutoff in $\Lambda$ or $\Lambda_Q$ units; not electric charge',
  'A,B,C':r'Lorentzian coefficients of $R$, $R^2$, Weyl squared',
  'A5':r'$c^4/(16\pi G_5)$',
  'H':r'Hubble rate with derivative in $x^0=ct$; $H_{\rm time}=cH$',
  'q_loop':r'Locally written $q$ in loop formulas; momentum divided by $\Lambda$ (B) or $\Lambda_Q$ (D), distinct from vacuum $q$ and cavity exponent $q$',
  'alpha_v':r'Inverse-radius flow: $v_r^2=2\alpha_v/r$; $A_v=2\alpha_v$ for $m=1$',
  'kappa':r'$\kappa_Q\Lambda_Q^2/c_{s,0}^2$ in D loop units',
  'alpha_HL,lambda_HL':r'ADM couplings; distinct from PPN $\alpha_1$, $\alpha_2$',
  'b':r'$(8\beta_1+3\beta_2)/\Lambda_{\rm HL}^2$',
  'ell':r'$\ln(\Lambda^2/\mu^2)$, a matching logarithm'
 }.get(row[0],escape(row[1]))
def coverage_scope(row):
 s=row['scope'].replace('Saved ','').replace('saved ','')
 s=s.replace('; no new full inversion claimed','; constrained transverse source')
 s=s.replace('; no new complete warped junction derivation','; finite tension shift')
 s=s.replace('; axial Hessian used as data','; supplied axial Hessian')
 s=s.replace('from fs minus ft','for the radial difference').replace('B-PV-UV checks only the leading large-q asymptote','the ultraviolet limit tests only the leading asymptote')
 return scientific_text(s[0].upper()+s[1:])
def coverage_dimension(s):
 return {
  'A: ML/T^2; B,C: ML^3/T^2':r'$A:ML/T^2$; $B,C:ML^3/T^2$',
  'F: ML per T squared; Z: M per L T squared':r'$F:ML/T^2$; $Z:M/(LT^2)$',
  'G: L cubed per M T squared':r'$G:L^3/(MT^2)$',
  'Green function L; continuity density per T':r'Green function $L$; continuity density/$T$',
  'I0:L^-4; I1:L^-2; I2:1':r'$I_0:L^{-4}$; $I_1:L^{-2}$; $I_2:1$',
  'M per L cubed T':r'$M/(L^3T)$',
  'a0:1; a1:L^-2; a2:L^-4':r'$a_0:1$; $a_1:L^{-2}$; $a_2:L^{-4}$',
  'action ML^2/T':r'action $ML^2/T$',
  'shift L per T':r'shift $L/T$',
  'vacuum density ML^-1T^-2':r'vacuum density $ML^{-1}T^{-2}$',
  'unit vector in x0 coordinates':r'unit vector in $x^0$ coordinates'
 }.get(s,escape(s))
def scientific_text(s):
 # Typeset the display only: never rewrite the inherited JSON strings.
 formulas={'E_rest/c_local squared':r'E_{\rm rest}/c_{\rm local}^{2}', 's=(1-p)/2':r's=(1-p)/2', 'q=1':r'q=1','div Pi=0':r'\nabla\!\cdot\!\boldsymbol\Pi=0', 's_cov':r's_{\rm cov}', 'kappa_sub':r'\kappa_{\rm sub}', 'mu_q':r'\mu_q', 'rho_q':r'\rho_q', 'alpha1':r'\alpha_1', 'alpha2':r'\alpha_2', 'hbar':r'\hbar', 'zeta':r'\zeta', 'q':r'q'}
 placeholders={}
 for j,(key,tex) in enumerate(formulas.items()):
  token='ZZMATH'+chr(65+j)+'ZZ';new=re.sub(r'(?<!\w)'+re.escape(key)+r'(?!\w)',lambda m:token,s)
  if new!=s:placeholders[token]='$'+tex+'$';s=new
 s=escape(s)
 for token,tex in placeholders.items():s=s.replace(token,tex)
 return s
def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True)
 gates=[('A1','F','F','O','C','O','O','O','Embedding scalar'),('A2','F','F','O','F','O','O','F','Generic photoelasticity'),('B','O','O','O','F','O','O','F','UV spatial dispersion'),('C1','F','F','O','O','O','F','O','Scalar-charge symmetry'),('C2','C','C','O','F','O','F','F','Tuned linear locus only'),('D1','F','F','O','F','O','P','F','Canonical optical sector'),('E1a','F','F','O','H','O','F','H','Unscreened linear DGP'),('E1b','L','L','H','H','O','F','H','Imported bulk gravity'),('E1c','F','O','H','H','O','F','H','Unstabilized radion'),('E2','C','C','L','H','O','F','H','Below matching scale'),('E-probe','--','C','--','C','O','--','--','Stipulated inertia')]
 body='\n'.join(' & '.join(r)+r'\\' for r in gates)
 cap='Unified gate comparison. F: fails the specified requirement; C: conditional or tuned agreement; L: checked linear or finite-order consequence; H: protection or structure imported with the relativistic parent; O: not established; P: partial background decoupling without universal excitation gravity; --: not a gravitational parent. C2 M7 denotes absent protection, not a calculated loop beta function. E2 M1 is restricted to the low-energy Einstein regime. E1a M3 is not established by the principal ghost diagnostic; E1c M2 remains open with its unstabilized radion; cavity compatibility alone does not establish E-probe M5.'
 (out/'gates.tex').write_text(r'\begin{table}[!htbp]\centering\small\caption{'+cap+r'}\label{tab:gates}'+ '\n'+r'\begin{tabular}{lcccccccl}\toprule Parent & M1 & M2 & M3 & M4 & M5 & M6 & M7 & Scope\\\midrule'+ '\n'+body+'\n'+r'\bottomrule\end{tabular}\end{table}'+'\n')
 notation=read(root/'NOTATION.json')['symbols'];symbols=[r't',r'\tau',r'x^0',r'\Phi,\Psi',r'U',r'N_i',r'\Lambda',r'Q',r'q',r'p,q,s',r'A,B,C',r'A_5',r'H_5,k_w',r'H',r'W_i',r'\Pi_i',r'\rho_0',r'D',r'\alpha_v',r'\kappa_Q',r'\alpha_{\rm HL},\lambda_{\rm HL}',r'b',r'b_{\rm imp}',r'\alpha_{\rm QED}',r'\alpha_\Phi,\alpha_s',r'\ell',r'q_{\rm loop}',r'E,e',r'E_{\rm rest}',r'a',r'\kappa'];symbol_map=dict(zip([r[0] for r in notation],symbols));body='\n'.join('$'+symbol_map[r[0]]+'$ & $'+r[2].replace('; ', '$; $').replace(';1/', '$; $1/')+'$ & '+notation_meaning(r)+r'\\' for r in notation)
 (out/'notation.tex').write_text(longtable('p{.19\\linewidth}p{.22\\linewidth}p{.52\\linewidth}','Symbol & Dimensions & Meaning',body,'Notation and unit conventions. Reused symbols are local to the stated parent.','tab:notation'))
 eqs=read(root/'EQUATIONS.json')['equations'];body='\n'.join(r'\eqref{'+r['id']+'} & '+coverage_scope(r)+' & '+coverage_dimension(r['dimensions'])+r'\\' for r in eqs)
 (out/'coverage.tex').write_text(longtable('p{.07\\linewidth}p{.60\\linewidth}p{.26\\linewidth}','Eq. & Coverage and domain & Dimensions',body,'Algebraic and dimensional coverage of the numbered equations. Result types, assumptions and domains are distinguished explicitly.','tab:coverage'))
 ledger=read(root/'PARAMETER_LEDGER.json')['rows'];classes={'stipulated':'Input','conditional_deduction':'Deduction','exclusion':'Exclusion','p4_obligation':'Open'}
 body='\n'.join(escape(r['id']).replace('-','-\\allowbreak ')+' & '+classes[r['class']]+' & '+scientific_text(r['premise'])+' & '+scientific_text(r['consequence'])+r'\\' for r in ledger)
 (out/'ledger.tex').write_text(longtable('p{.13\\linewidth}p{.13\\linewidth}p{.31\\linewidth}p{.36\\linewidth}','Ledger ID & Class & Premise & Consequence',body,'Extended Papers I--IV ledger. Class labels denote input, conditional deduction, exclusion or open obligation. Each inherited row retains its original classification; independent tests, calibration and held-out obligations are recorded separately in the complete ledger.','tab:ledger'))
 print(json.dumps({'gate_rows':len(gates),'ledger_rows':len(ledger),'equations':len(eqs)}))
if __name__=='__main__':main()
