"""Primary PDF figure extraction; no physical calculation."""
import argparse,json,hashlib
from pathlib import Path
import fitz
p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();c=json.loads(a.input.read_text());doc=fitz.open(c['pdf']);page=doc[c['page']];page.get_pixmap(matrix=fitz.Matrix(2,2)).save(c['png'])
rows=[]
for j,d in enumerate(page.get_drawings()):
 rows.append({'index':j,'color':d['color'],'fill':d['fill'],'width':d['width'],'rect':list(d['rect']),'items':[[item[0]]+[list(x) if hasattr(x,'__len__') or isinstance(x,(fitz.Point,fitz.Rect)) else x for x in item[1:]] for item in d['items']]})
out={'pdf_sha256':hashlib.sha256(Path(c['pdf']).read_bytes()).hexdigest(),'page':c['page'],'text':page.get_text('dict'),'drawings':rows};a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'test':'pdf_extraction','page':c['page'],'drawings':len(rows),'png':c['png'],'pdf_sha256':out['pdf_sha256']}),flush=True)
