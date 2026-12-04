#!/usr/bin/env python3
"""Rebuild publication artifacts from immutable saved evidence, with no simulation replay."""
from common import *
import subprocess,sys
def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True);env=os.environ.copy();env.update(PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',TZ='UTC',SOURCE_DATE_EPOCH=EPOCH)
 tasks=[('prepare_numbers.py',root),('build_metadata.py',root),('equation_catalog.py',root/'EQUATIONS.json'),('build_claims.py',root),('render_figures.py',root/'figures'),('build_paper.py',root/'build')]
 for name,target in tasks:
  with (out/(name+'.log')).open('w') as f:subprocess.run([sys.executable,str(root/name),'--input',str(root),'--output',str(target)],cwd=root,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
 write(out/'REPRODUCE_RESULT.json',{'baseline':BASE,'completed':[n for n,t in tasks],'scope':'Only new publication extraction/plotting/LaTeX scripts executed; no network, Git or historical producer called.'})
if __name__=='__main__':main()
