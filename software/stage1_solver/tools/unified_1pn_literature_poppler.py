"""Read-only primary PDF extraction using installed Poppler, preserving failed fitz attempt."""
import argparse, json, hashlib, subprocess
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();c=json.loads(a.input.read_text())
page=str(c['page']+1);prefix=str(Path(c['png']).with_suffix(''))
subprocess.run(['pdftoppm','-f',page,'-l',page,'-singlefile','-r','160','-png',c['pdf'],prefix],check=True)
r=subprocess.run(['pdftotext','-f',page,'-l',page,'-layout',c['pdf'],'-'],check=True,text=True,capture_output=True)
out={'pdf_sha256':hashlib.sha256(Path(c['pdf']).read_bytes()).hexdigest(),'page':c['page'],'text':r.stdout,'png':c['png']};a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
