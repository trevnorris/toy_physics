#!/usr/bin/env python3
"""Read-only hashes through annex symlinks; never open preregistration or run producers."""
from common import *
import subprocess
def references(value):
 if isinstance(value,dict):
  if isinstance(value.get('path'),str) and isinstance(value.get('sha256'),str):yield value
  for child in value.values():yield from references(child)
 elif isinstance(value,list):
  for child in value:yield from references(child)
def main():
 root,out=cli();guarded()
 # Per-command read-only settings bound mapping of large repacked repositories.
 # They do not change repository/global configuration or resource caps.
 git=['git','--no-optional-locks','-c','core.packedGitWindowSize=16m','-c','core.packedGitLimit=64m','-c','gc.auto=0','-c','maintenance.auto=false']
 head=subprocess.check_output(git+['rev-parse','HEAD'],cwd=root,text=True).strip();result={'expected_HEAD':BASE,'HEAD':head,'stages':{},'no_preregistration_access':True,'no_push':True,'git_command_prefix':git,'status':'in_progress'}
 write(out,result)
 result['initial_tracked_status']=subprocess.check_output(git+['status','--porcelain','--untracked-files=no'],cwd=root,text=True);write(out,result)
 cache={}
 def mismatch(path,expected):
  if 'preregistration' in str(path):raise RuntimeError('Forbidden artifact path')
  if path not in cache:cache[path]=sha(path) if path.is_file() else None
  return cache[path]!=expected
 for stage in ['path_b_stage1_b1','path_b_stage2_b2','path_b_stage3_b3']:
  manifest=root/'research/pde_ledger_v3/_measurements'/(stage+'.json');d=read(manifest);bad=[];count=0
  rows=list(references(d)) if stage=='path_b_stage1_b1' else d['artifacts']
  for r in rows:
   if mismatch(root/r['path'],r['sha256']):bad.append(r['path'])
   count+=1
  result['stages'][stage]={'manifest_sha256':sha(manifest),'checked':count,'mismatches':bad}
  if stage=='path_b_stage2_b2':
   hist=d['preservation']['historical_path_resolutions'];result['B2_historical']={'checked':len(hist),'mismatches':[r['preserved_path'] for r in hist if mismatch(root/r['preserved_path'],r['sha256'])]}
  write(out,result)
 result['tracked_status']=subprocess.check_output(git+['status','--porcelain','--untracked-files=no'],cwd=root,text=True)
 result['final_HEAD']=subprocess.check_output(git+['rev-parse','HEAD'],cwd=root,text=True).strip();result['status']='complete'
 write(out,result)
 if head!=BASE or result['final_HEAD']!=BASE or result['initial_tracked_status'] or result['tracked_status'] or result['B2_historical']['mismatches'] or any(r['mismatches'] for r in result['stages'].values()) or [r['checked'] for r in result['stages'].values()]!=[880,774,12559] or result['B2_historical']['checked']!=9:raise SystemExit(1)
if __name__=='__main__':main()
