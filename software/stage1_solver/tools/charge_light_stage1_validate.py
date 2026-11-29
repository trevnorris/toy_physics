"""Read-only package/provenance validation; no physics reruns or target tests."""
import argparse,ast,hashlib,json,re,subprocess,sys
from pathlib import Path

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();cfg=json.loads(a.input.read_text());base=cfg['base_commit'];result={'base_commit':base,'checks':[]}
 def emit(**r):result['checks'].append(r);print(json.dumps(r),flush=True)
 sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
 manifest=json.loads(Path(cfg['manifest']).read_text())
 for p,h in manifest['source_sha256'].items():emit(kind='source_hash',path=p,expected=h,actual=sha(p),same=sha(p)==h)
 for p,h in manifest['baseline_hashes'].items():emit(kind='baseline_hash',path=p,same=sha(p)==h)
 for info in manifest['inputs'].values():emit(kind='input_hash',path=info['path'],same=sha(info['path'])==info['sha256'])
 for p in cfg['scripts']:
  ast.parse(Path(p).read_text());emit(kind='syntax',path=p,parsed=True)
 for doc in cfg['reports']:
  text=Path(doc).read_text()
  for link in re.findall(r'\]\(([^)]+)\)',text):
   if '://' not in link and not link.startswith('#'):
    target=(Path(doc).parent/link.split('#')[0]);emit(kind='local_link',document=doc,target=link,exists=target.exists())
 # Compare protected paths against the exact starting commit without writing there.
 diff=subprocess.run(['git','diff','--name-only',base,'--',cfg['protected']],capture_output=True,text=True,check=True).stdout
 extra=subprocess.run(['git','ls-files','--others','--exclude-standard','--',cfg['protected']],capture_output=True,text=True,check=True).stdout
 emit(kind='paper_protection',tracked_changes=diff.splitlines(),untracked_files=extra.splitlines())
 emit(kind='base',actual_head=subprocess.run(['git','rev-parse','HEAD'],capture_output=True,text=True,check=True).stdout.strip(),specified=base)
 fig=manifest['figure'];emit(kind='figure_hash',path=fig['path'],same=sha(fig['path'])==fig['sha256'])
 log=Path(cfg['reduction_log']);inv=json.loads((log/'invocation.json').read_text());outcome=json.loads((log/'outcome.json').read_text());limits=json.loads((log/'effective-limits.json').read_text())
 result['final_reduction']={'manifest_path':cfg['manifest'],'manifest_sha256':sha(cfg['manifest']),'command':['python3','scripts/s11c_guarded_run.py','--pool',inv['pool'],'--memory-gib',str(inv['memoryMax']//2**30),'--log-directory',str(log),'--']+inv['command'],'literal_stdout':(log/'stdout').read_text(),'literal_stderr':(log/'stderr').read_text(),'exit_code':outcome['exitCode'],'memory_max':limits['memory.max'],'swap_max':limits['memory.swap.max'],'wall_deadline':inv['wallDeadlineSeconds'],'inactivity_deadline':inv['inactivityDeadlineSeconds']}
 result['artifacts']={p:sha(p) for p in cfg['scripts']+cfg['reports']};result['validator_source_sha256']=sha(__file__)
 a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
