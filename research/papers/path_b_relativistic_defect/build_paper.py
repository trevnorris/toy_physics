#!/usr/bin/env python3
"""Deterministic pdfLaTeX/BibTeX build inside the caller's required resource guard."""
from common import *
import subprocess,shutil
def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True);env=os.environ.copy();env.update(SOURCE_DATE_EPOCH=EPOCH,FORCE_SOURCE_DATE='1',TZ='UTC',PYTHONDONTWRITEBYTECODE='1',TEXMFOUTPUT=str(out))
 latex=['pdflatex','-interaction=nonstopmode','-halt-on-error','-file-line-error','-output-directory='+str(out),'manuscript.tex']
 for i,cmd in enumerate([latex,['bibtex',str(out/'manuscript')],latex,latex]):
  with (out/f'command-{i}.log').open('w') as f:subprocess.run(cmd,cwd=root,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
 shutil.copyfile(out/'manuscript.pdf',root/'manuscript.pdf');info=subprocess.check_output(['pdfinfo',str(root/'manuscript.pdf')],text=True);(out/'pdfinfo.txt').write_text(info)
 subprocess.run(['pdftotext','-layout',str(root/'manuscript.pdf'),str(out/'manuscript-extracted.txt')],check=True)
 warnings=[line for line in (out/'manuscript.log').read_text().splitlines() if re.search(r'Warning|Overfull|Underfull|Missing character',line)]
 bibwarnings=[line for line in (out/'manuscript.blg').read_text().splitlines() if 'Warning' in line or 'error message' in line]
 write(out/'BUILD_RESULT.json',{'pdf_sha256':sha(root/'manuscript.pdf'),'pages':int(re.search(r'Pages:\s*(\d+)',info).group(1)),'source_date_epoch':EPOCH,'build_script_sha256':sha(Path(__file__)),'warnings':warnings,'bibtex_warnings':bibwarnings,'commands':['pdflatex','bibtex','pdflatex','pdflatex'],'scope':'Final-pass log; transient reference warnings resolved by subsequent passes.'})
if __name__=='__main__':main()
