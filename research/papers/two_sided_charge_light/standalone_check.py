#!/usr/bin/env python3
"""Reproduce in a separate paper-local copy, with no Git/worktree dependency.

Invoke this parent under s11c_guarded_run.py. Children inherit containment.
Only the explicitly listed packaging scripts run; archival physics never runs.
"""
import argparse,hashlib,json,os,shutil,subprocess,sys
from pathlib import Path

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();src=a.input.resolve();dst=a.output.resolve();dst.relative_to(src);dst.mkdir(parents=True,exist_ok=False)
 for name in ['evidence','figures','scripts','calculations']:shutil.copytree(src/name,dst/name,ignore=shutil.ignore_patterns('mpl-cache','__pycache__'))
 names=['manuscript.tex','references.bib','numbers.tex','SOURCE_MANIFEST.json','SOURCE_SELECTION.json','number_selection.json','static_number_notes.json','NUMBER_PROVENANCE.json','CLAIM_EVIDENCE.json','CLAIM_EVIDENCE.md','REVIEW_STATUS.md','requirements.txt','build.sh','render_figures.py','prepare_numbers.py','validate_package.py']
 for n in names:shutil.copy2(src/n,dst/n)
 commands=[[sys.executable,'calculations/b1_saved_data.py','--input','calculations/b1_config.json','--output','calculations/b1_results.json'],[sys.executable,'render_figures.py','--input','.','--output','figures'],[sys.executable,'prepare_numbers.py','--input','number_selection.json','--output','NUMBER_PROVENANCE.json','--tex-output','numbers.tex'],['bash','build.sh'],[sys.executable,'validate_package.py','--input','.','--output','validation']]
 for i,cmd in enumerate(commands):
  with (dst/f'command-{i+1}.log').open('w') as log:subprocess.run(cmd,cwd=dst,stdout=log,stderr=subprocess.STDOUT,check=True)
 def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
 fm=json.loads((src/'figures/FIGURE_MANIFEST.json').read_text());comparisons={f['path']:sha(src/'figures'/f['path'])==sha(dst/'figures'/f['path']) for f in fm['outputs']}
 comparisons['B1_saved_data']=sha(src/'calculations/b1_results.json')==sha(dst/'calculations/b1_results.json')
 comparisons['number_registry']=sha(src/'NUMBER_PROVENANCE.json')==sha(dst/'NUMBER_PROVENANCE.json')
 result={'copied_input':str(src),'copy':str(dst),'commands':commands,'same_saved_data_outputs':comparisons,'git_required':False,'archived_solver_executed':False,'note':'PDF metadata timestamps may differ; the typesetting and local validation are rerun. No result is a scientific review.'}
 (dst/'STANDALONE_RESULT.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
 if not all(comparisons.values()):raise RuntimeError('Saved-data reproduction differs; raw comparison emitted')
if __name__=='__main__':main()
