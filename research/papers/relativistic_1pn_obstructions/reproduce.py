#!/usr/bin/env python3
"""Allowlisted standalone data-to-paper build, entirely inside an outer guard."""
import argparse,subprocess,sys,json,os
from pathlib import Path

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);p.add_argument('--render',action='store_true');a=p.parse_args();root=Path(a.input).resolve();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True)
 env=os.environ.copy();env.update(PYTHONDONTWRITEBYTECODE='1',MPLCONFIGDIR=str(root/'_scratch/mpl'),GIT_CEILING_DIRECTORIES=str(root.parent))
 jobs=[('prepare_numbers.py',root),('equation_catalog.py',root),('build_tables.py',root/'tables'),('build_claims.py',root),('render_figures.py',root/'figures'),('build_paper.py',out)]
 for script,dest in jobs:
  cmd=[sys.executable,str(root/script),'--input',str(root),'--output',str(dest)]+(['--render'] if script=='build_paper.py' and a.render else [])
  with (out/(script+'.log')).open('w') as log:subprocess.run(cmd,cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
 subprocess.run([sys.executable,str(root/'validate_package.py'),'--input',str(root),'--output',str(root/'validation')],cwd=root,env=env,check=True)
 print(json.dumps({'build':'complete','historical_jobs_executed':0,'network_required':False}))
if __name__=='__main__':main()
