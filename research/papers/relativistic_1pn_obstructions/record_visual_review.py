#!/usr/bin/env python3
"""Record the author's completed visual inspection; does not automate judgment."""
import argparse,hashlib,json
from pathlib import Path

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();build=Path(a.input);pages=sorted((build/'pages').glob('page-*.png'));reviewed=list(range(1,26))
 if hashlib.sha256((build/'manuscript.pdf').read_bytes()).hexdigest()!='8c643d4670aa63f1add841e711d805da4fb6c7a64b33ec8ce9e0a248173be556':raise ValueError('This declaration applies only to the visually inspected PDF')
 if len(pages)!=len(reviewed):raise ValueError('Manual review list must be updated after inspecting any changed page count')
 observations={4:'Standard-PPN solar bound and factor-of-two explanation are legible with resolved citations.',7:'Density ratios read about 6 times 10^29 and 6 times 10^31; surrounding figures and text are clear.',10:'Aether paragraph uses corrected solar bound and explicit normalization.',15:'Appendix A has a concise reproduction/source pointer and no review endorsement or internal status.',16:'Verification limitations and subsequent appendices have clean pagination.',22:'Final held-out-test wording removes the internal R3 label; table, reproduction section and first reference fit cleanly.',23:'Freire and Wex reference has resolved author, journal, DOI and URL text.'}
 report={'role':'Author visual inspection, not scientific peer review','pdf_sha256':hashlib.sha256((build/'manuscript.pdf').read_bytes()).hexdigest(),
 'method':'Inspected all 25 rendered pages in page-scale contact sheets after the three requested corrections. After the final ledger-label cleanup, compared all page-render bytes: only page 22 changed, and inspected that final page separately. All six figure PDFs are byte-identical to the previously inspected Path 1 figures and their placement was inspected again in the manuscript.',
 'findings_resolved':['AI-review endorsements, commit IDs, internal review verdicts and paused/blind-run status removed from manuscript appendices and generated ledger','Standard-PPN solar bound and factor-of-two conversion visible in both affected paragraphs','Density-ratio precision reduced while retaining clear mathematical typography','New Freire-Wex bibliography entry and shifted citation numbers resolved','All six figures, both tables and equation tags remain legible with no clipping or overlap'],
 'remaining_visual_findings':[],
 'pages':[{'page':i,'reviewed':True,'rendered_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'observation':observations.get(i,'Text, equations, tables, captions and figures legible; no clipping or overlapping typeset content observed.')} for i,path in zip(reviewed,pages)]}
 Path(a.output).write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({'pages_reviewed':len(pages),'pdf_sha256':report['pdf_sha256']}))
if __name__=='__main__':main()
