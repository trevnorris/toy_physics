#!/usr/bin/env python3
"""Mechanical immutable-Git export. Never reads working-tree scientific files.

First use --inventory to enumerate the selection; then --export to copy it.
No archived solver is imported or executed.
"""
import argparse, ast, hashlib, json, pathlib, re, subprocess

BASE = '3b9e18415017f3dcdee0f21771ab17ce8290fef8'
FOUNDATIONS = ['mouth_torsional_light','optical_matter_and_bulk','mouth_free_flux',
 'moving_mirror_mouths','force_live_band_cleanup','force_response_experiments',
 'force_response_followup']

def main():
 p=argparse.ArgumentParser();p.add_argument('--repository',required=True);p.add_argument('--output',required=True)
 p.add_argument('--inventory',action='store_true');p.add_argument('--export',action='store_true');a=p.parse_args()
 root=pathlib.Path(a.output).resolve();root.mkdir(parents=True,exist_ok=True)
 def git(*args):return subprocess.check_output(['git','-C',a.repository,*args])
 tree={}
 for line in git('ls-tree','-r',BASE).decode().splitlines():
  meta,path=line.split('\t');mode,kind,oid=meta.split();tree[path]=(mode,oid)
 def blob(path):return git('cat-file','blob',tree[path][1])
 selected={'AGENTS.md','CLAUDE.md','scripts/s11c_guarded_run.py',
 'docs/notes/cross_sector_units_and_notation_todo_2026-11-29.md'}
 for path in tree:
  if path.startswith(('software/stage1_solver/tools/charge_light_stage','software/stage1_solver/reports/charge_light_stage',
   'research/pde_ledger_v3/_measurements/charge_light_stage','software/stage1_solver/tools/cross_sector_dimensional_audit',
   'research/pde_ledger_v3/_measurements/cross_sector_dimensional_audit')) and not '/figures/' in path:selected.add(path)
 for name in FOUNDATIONS:
  selected.add('software/stage1_solver/reports/'+name+'.md')
  selected.add('research/pde_ledger_v3/_measurements/'+name+'.json')
 for n in ['force_experiments_review_a.md','force_experiments_review_b.md']:
  selected.add('software/stage1_solver/reports/'+n)
 # Companion text/conventions only: no Paper 1 calculations or trajectories.
 for n in ['manuscript.tex','README.md','CLAIM_EVIDENCE.md','NUMBER_PROVENANCE.json','SOURCE_MANIFEST.json',
           'REPRODUCIBILITY.md','AUTHOR_DECISIONS.md','AUTHOR_REPORT.md','build.sh','validate_package.py',
           'render_figures.py','snapshot_baseline.py','requirements.txt']:
  selected.add('research/papers/gliding_mouth_0pn/'+n)
 selected &= tree.keys()
 reasons={x:'explicit primary selection' for x in selected}
 pending=list(selected)
 while pending:
  path=pending.pop()
  if path.startswith('research/papers/'):continue
  data=blob(path).decode('utf-8')
  # Only analysis sources/configs and saved measurements; never production states.
  refs=set(re.findall(r'(?:software/stage1_solver/tools|research/pde_ledger_v3/_measurements)/[A-Za-z0-9_./-]+\.(?:py|wl|json)',data))
  if path.endswith('.md'):
   for link in re.findall(r'\]\(([^)#]+)',data):
    if link.startswith('../tools/'):
     refs.add(str(pathlib.PurePosixPath('software/stage1_solver/tools')/link.split('../tools/',1)[1]))
  if path.endswith('.py'):
   try:
    for node in ast.walk(ast.parse(data)):
     names=[node.module] if isinstance(node,ast.ImportFrom) else [x.name for x in node.names] if isinstance(node,ast.Import) else []
     for name in names:
      if name:refs.add(str(pathlib.PurePosixPath(path).parent/(name.split('.')[0]+'.py')))
   except SyntaxError:pass
  for ref in refs & tree.keys():
   # Explicitly prevent a dependency walk from expanding into production work.
   if not ref.startswith(('software/stage1_solver/tools/','research/pde_ledger_v3/_measurements/')):continue
   if any(x in ref for x in ['mouth_r4','mouth_r3','production','state_']):continue
   if ref not in selected:selected.add(ref);pending.append(ref);reasons[ref]='dependency referenced by '+path
 entries=[]
 for path in sorted(selected):
  mode,oid=tree[path]
  if mode=='120000':raise RuntimeError('External/annex content requires explicit resolution: '+path)
  data=blob(path)
  entries.append(dict(path=path,git_blob=oid,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),selection=reasons[path]))
 manifest=dict(baseline_commit=BASE,selection='Enumerated immutable Git blobs; no production states; companion text only',files=entries)
 target=root/'SOURCE_MANIFEST.json'
 if a.export:
  if target.exists() and json.loads(target.read_text())!=manifest:raise RuntimeError('Existing snapshot differs; refusing refresh')
  for row in entries:
   dest=root/'evidence'/row['path'];dest.parent.mkdir(parents=True,exist_ok=True)
   data=blob(row['path'])
   if dest.exists() and dest.read_bytes()!=data:raise RuntimeError('Refusing overwrite '+str(dest))
   dest.write_bytes(data)
  target.write_text(json.dumps(manifest,indent=2)+'\n')
 if a.inventory:(root/'SOURCE_SELECTION.json').write_text(json.dumps(manifest,indent=2)+'\n')
 print(json.dumps({'files':len(entries),'bytes':sum(x['bytes'] for x in entries),'exported':a.export}))
if __name__=='__main__':main()
