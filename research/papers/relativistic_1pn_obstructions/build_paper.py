#!/usr/bin/env python3
"""Compile locally. Invoke this driver through scripts/s11c_guarded_run.py."""
import argparse,hashlib,json,os,subprocess,shutil
from pathlib import Path

def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);p.add_argument('--render',action='store_true');a=p.parse_args();root=Path(a.input).resolve();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=True)
 env=os.environ.copy();env.update(SOURCE_DATE_EPOCH='1796083200',FORCE_SOURCE_DATE='1',TZ='UTC',PYTHONDONTWRITEBYTECODE='1',TEXMFOUTPUT=str(out))
 commands=[['pdflatex','-interaction=nonstopmode','-halt-on-error','-file-line-error','-output-directory='+str(out),'manuscript.tex'],['bibtex',str(out/'manuscript')]]
 commands+= [commands[0],commands[0]]
 for i,cmd in enumerate(commands):
  with (out/('command-'+str(i)+'.log')).open('w') as log:subprocess.run(cmd,cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
 pdf=out/'manuscript.pdf';shutil.copyfile(pdf,root/'manuscript.pdf');info=subprocess.check_output(['pdfinfo',str(pdf)],text=True);(out/'pdfinfo.txt').write_text(info)
 subprocess.run(['pdftotext','-layout',str(pdf),str(out/'manuscript-extracted.txt')],check=True)
 if a.render:
  (out/'pages').mkdir(exist_ok=True)
  for oldpage in (out/'pages').glob('page-*.png'):oldpage.unlink()
  subprocess.run(['pdftoppm','-r','95','-png',str(pdf),str(out/'pages'/'page')],check=True)
 result={'commands':commands,'pdf_sha256':hashlib.sha256(pdf.read_bytes()).hexdigest(),'pdfinfo':info,'build_script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()};(out/'BUILD_RESULT.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'pdf_sha256':result['pdf_sha256']}))
if __name__=='__main__':main()
