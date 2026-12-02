#!/usr/bin/env python3
"""Deterministic local LaTeX build; no historical producers or network calls."""
from common import *
import subprocess,shutil,re

def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True)
 env=os.environ.copy();env.update(SOURCE_DATE_EPOCH='1796169600',FORCE_SOURCE_DATE='1',TZ='UTC',PYTHONDONTWRITEBYTECODE='1',TEXMFOUTPUT=str(out))
 latex=['pdflatex','-interaction=nonstopmode','-halt-on-error','-file-line-error','-output-directory='+str(out),'manuscript.tex']
 for i,cmd in enumerate([latex,['bibtex',str(out/'manuscript')],latex,latex]):
  with (out/('command-'+str(i)+'.log')).open('w') as log:subprocess.run(cmd,cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
 shutil.copyfile(out/'manuscript.pdf',root/'manuscript.pdf');info=subprocess.check_output(['pdfinfo',str(root/'manuscript.pdf')],text=True);(out/'pdfinfo.txt').write_text(info)
 subprocess.run(['pdftotext','-layout',str(root/'manuscript.pdf'),str(out/'manuscript-extracted.txt')],check=True)
 warnings=[s for s in (out/'manuscript.log').read_text().splitlines() if re.search(r'Warning|Overfull|Underfull|Missing character',s)]
 write(out/'BUILD_RESULT.json',{'pdf_sha256':sha(root/'manuscript.pdf'),'pages':int(re.search(r'Pages:\s*(\d+)',info).group(1)),'source_date_epoch':'1796169600','build_script_sha256':sha(Path(__file__)),'warnings':warnings,'commands':['pdflatex','bibtex','pdflatex','pdflatex'],'scope':'Final LaTeX log checked; initial cross-reference warnings are resolved by subsequent passes.'})
 print(json.dumps({'pdf_sha256':sha(root/'manuscript.pdf'),'warnings':warnings}))
if __name__=='__main__':main()
