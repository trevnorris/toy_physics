#!/usr/bin/env python3
"""Render every final page/figure for inspection; creates no review verdict."""
from common import *
import subprocess
from PIL import Image,ImageOps,ImageDraw

def main():
 root,out=cli();guarded();pages=out/'pages';figures=out/'figures';sheets=out/'sheets'
 for d in [pages,figures,sheets]:
  d.mkdir(parents=True,exist_ok=True)
  for f in d.glob("*.png"):f.unlink()
 subprocess.run(['pdftoppm','-r','120','-png',str(root/'manuscript.pdf'),str(pages/'page')],check=True)
 for r in read(root/'figures/FIGURE_MANIFEST.json')['figures']:
  subprocess.run(['pdftoppm','-r','160','-singlefile','-png',str(root/'figures'/(r['name']+'.pdf')),str(figures/r['name'])],check=True)
 allpages=sorted(pages.glob('page-*.png'))
 for j in range(0,len(allpages),2):
  ims=[Image.open(f).convert('RGB') for f in allpages[j:j+2]];w,h=ims[0].size;canvas=Image.new('RGB',(2*w+12,h+28),'#D8DEE5');draw=ImageDraw.Draw(canvas)
  for k,im in enumerate(ims):canvas.paste(im,(k*(w+12),28));draw.text((k*(w+12)+10,8),allpages[j+k].stem,fill='black')
  canvas.save(sheets/('pages-'+str(j+1).zfill(2)+'-'+str(min(j+2,len(allpages))).zfill(2)+'.png'))
 print(json.dumps({'rendered_pages':len(allpages),'figures':6}))
if __name__=='__main__':main()
