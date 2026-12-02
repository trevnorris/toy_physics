#!/usr/bin/env python3
"""Allowlisted deterministic generators; fresh CAS is a separate explicit command."""
from common import *
import subprocess,sys

def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True)
 env=os.environ.copy();env.update(PYTHONDONTWRITEBYTECODE='1',MPLCONFIGDIR=str(root/'_scratch/mpl'))
 steps=[('build_metadata.py',root),('prepare_numbers.py',root),('equation_catalog.py',root),('build_tables.py',root/'tables'),('build_claims.py',root),('render_figures.py',root/'figures'),('build_paper.py',out)]
 for name,target in steps:
  with (out/(name+'.stdout')).open('w') as log,(out/(name+'.stderr')).open('w') as err:subprocess.run([sys.executable,str(root/name),'--input',str(root),'--output',str(target)],cwd=root,env=env,stdout=log,stderr=err,check=True)
 print('Paper 4 regenerated from the snapshot and saved new verification results.')
if __name__=='__main__':main()
