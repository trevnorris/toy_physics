#!/usr/bin/env python3
"""Extract only immutable compact Git evidence; never execute historical code."""
from common import *
import subprocess
B1_NAMES='foundations package_summary seed neutral_down neutral_up charged_core charged_up charged_arc partial secondary_down secondary_up secondary_charged_core secondary_charged_up secondary_charged_arc spectrum_final spectrum_convergence spectrum_return_boxes pde_neutral_refined pde_charged_refined pde_unstable_small'.split()
def main():
 repo,out=cli();guarded()
 def git(*a):return subprocess.check_output(['git','-C',str(repo),*a])
 selected={'scripts/s11c_guarded_run.py'}
 for stage,label in [(1,'b1'),(2,'b2'),(3,'b3')]:
  selected.add(f'research/pde_ledger_v3/_measurements/path_b_stage{stage}_{label}.json')
  for suffix in ['','_methods']+(['_opus_review_r1','_opus_review_r2','_opus_review_r3'] if stage==2 else ['_opus_review']):selected.add(f'software/stage1_solver/reports/path_b_stage{stage}_{label}{suffix}.md')
 for name in ['PARAMETER_LEDGER.json','manuscript.tex','appendices.tex','references.bib','LITERATURE.md','LITERATURE_VERIFICATION.json','OBSERVATIONAL_INPUTS.json','NOTATION.json']:selected.add('research/papers/microscopic_brane_spin2/'+name)
 tree={}
 for item in git('ls-tree','-r','-z',BASE).split(b'\0'):
  if item:
   meta,p=item.split(b'\t',1);mode,kind,oid=meta.decode().split();tree[p.decode()]=(mode,oid)
 for p in tree:
  if p.startswith('research/pde_ledger_v3/_measurements/path_b_stage1_b1_data/') and Path(p).name in {n+'.json.gz' for n in B1_NAMES}:selected.add(p)
  if p.startswith('research/pde_ledger_v3/_measurements/path_b_stage2_b2_data/') and p.endswith('.json.gz') and '.fields.' not in p and '/fields/' not in p and '/round1/' not in p and '/round2/' not in p:selected.add(p)
  if p.startswith('research/pde_ledger_v3/_measurements/path_b_stage3_b3_data/raw/') and p.endswith('.json.gz'):selected.add(p)
 entries=[]
 for p in sorted(selected):
  if 'preregistration' in p or '/path_b_stage3_b3_data/fields/' in p:raise RuntimeError('forbidden snapshot selection')
  mode,oid=tree[p]
  if mode not in ['100644','100755']:raise RuntimeError('Nonregular snapshot source '+p)
  blob=git('cat-file','blob',oid);target=out/'evidence'/p;target.parent.mkdir(parents=True,exist_ok=True)
  if target.exists() and target.read_bytes()!=blob:raise RuntimeError('evidence mutation refused')
  if not target.exists():target.write_bytes(blob);target.chmod(0o444)
  entries.append({'path':p,'git_blob':oid,'sha256':hashlib.sha256(blob).hexdigest(),'bytes':len(blob),'role':'read-only saved evidence; no producer replay'})
 b3=out/'evidence/research/pde_ledger_v3/_measurements/path_b_stage3_b3.json'
 result={'baseline_commit':BASE,'stage_checkpoints':{'B1':'645cfd8639bcbb47b545465717b967dee47261d7','B2':'9c444d7ab8e9e00d77bad2e566de4ddaafd8f70c','B3':BASE},'files':entries,'annex_field_pointer':{'commit':BASE,'manifest_path':'research/pde_ledger_v3/_measurements/path_b_stage3_b3.json','manifest_sha256':sha(b3),'field_prefix':'research/pde_ledger_v3/_measurements/path_b_stage3_b3_data/fields/','policy':'Full field chunks are annexed at the baseline, excluded from this snapshot and release. Their exact SHA-256 identities remain in the pinned manifest.'},'policy':'Only saved compact measurements/reports/reviews and inherited metadata. No B1/B2/B3 producer scripts, annex field chunks, preregistration, held-out files, or mutable production state.'}
 for name in ['SOURCE_MANIFEST.json','SOURCE_SELECTION.json']:
  p=out/name;data=(json.dumps(result,indent=2)+'\n').encode()
  if p.exists() and p.read_bytes()!=data:raise RuntimeError('immutable selection changed')
  if not p.exists():p.write_bytes(data);p.chmod(0o444)
 print(json.dumps({'baseline':BASE,'files':len(entries),'bytes':sum(x['bytes'] for x in entries),'annex_field_chunks_copied':0,'historical_producer_runs':0}))
if __name__=='__main__':main()
