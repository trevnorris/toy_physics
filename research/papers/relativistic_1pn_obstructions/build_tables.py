#!/usr/bin/env python3
"""Readable table views of the keyed constitutive ledger and explicit TeX notation."""
import argparse,json,re
from pathlib import Path

def esc(text):
 for a,b in [('&',r'\&'),('%',r'\%'),('_',r'\_'),('#',r'\#')]:text=text.replace(a,b)
 return text

def prose(text):
 # Deliberate presentation aliases, with authoritative unabridged strings retained in JSON.
 for plain,tex in [('kappa_sub',r'$\kappa_{\rm sub}$'),('Nordstrom',r'Nordstr\"om'),('hbar',r'$\hbar$'),('zeta',r'$\zeta$')]:text=text.replace(plain,tex)
 # Escape only outside math; backslash accents are already TeX.
 return '$'.join(esc(part) if i%2==0 else part for i,part in enumerate(text.split('$')))

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();r=Path(a.input);o=Path(a.output);o.mkdir(exist_ok=True)
 ledger=json.loads((r/'PARAMETER_LEDGER.json').read_text())['rows'];notation=json.loads((r/'NOTATION.json').read_text())['rows']
 labels={'stipulated':'Stipulated','conditional_deduction':'Conditional deduction','exclusion':'Exclusion','p4_obligation':'Paper 4 obligation'}
 head=r'ID & Class & Declared premise and consequence & Calibrated to & Out-of-sample test / open obligation\\\midrule'
 top=r'\begingroup\small\setlength{\tabcolsep}{3pt}\begin{longtable}{@{}P{.075\linewidth}P{.12\linewidth}P{.315\linewidth}P{.19\linewidth}P{.25\linewidth}@{}}'+'\n'+r'\caption{Parameter versus observable ledger. The class labels the primary statement; each premise remains stipulated. Calibration, held-out consequences and unperformed obligations are separated explicitly. The JSON companion retains full independent-determination notes.}\label{tab:ledger}\\\toprule '+head+r'\endfirsthead\toprule '+head+r'\endhead'
 body=[]
 for i,row in enumerate(ledger):
  cells=[esc(row['id']),labels[row['class']],prose(row['premise'])+r'\par\smallskip\emph{Result:} '+prose(row['consequence']),prose(row['calibrated_to']),prose(row['out_of_sample'])]
  # Keep adjacent pairs together, so neither continuation nor final page has one row.
  body.append(' & '.join(cells)+(r'\\*[5pt]' if i%2==0 else r'\\[5pt]'))
 (o/'ledger.tex').write_text(top+'\n'+'\n'.join(body)+r'\bottomrule\end{longtable}\endgroup'+'\n')
 head=r'Symbol & Dimension & Meaning\\\midrule'
 top=r'\begin{longtable}{@{}P{.24\linewidth}P{.20\linewidth}P{.51\linewidth}@{}}'+'\n'+r'\caption{Notation for Papers 1--3 and dimensions in the basis $[M,L,T,Q,\Theta]$.}\label{tab:notation}\\\toprule '+head+r'\endfirsthead\toprule '+head+r'\endhead'
 body=['$'+row[0]+'$ & $'+row[1].replace(',',r',\allowbreak{}')+'$ & '+row[2]+r'\\[3pt]' for row in notation]
 (o/'notation.tex').write_text(top+'\n'+'\n'.join(body)+r'\bottomrule\end{longtable}'+'\n')
 print(json.dumps({'ledger_rows':len(ledger),'notation_rows':len(notation)}))
if __name__=='__main__':main()
