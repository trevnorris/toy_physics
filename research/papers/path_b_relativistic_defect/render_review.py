#!/usr/bin/env python3
"""Render every page and vector figure for actual visual review."""
from common import *
import subprocess
def main():
 root,out=cli();guarded();out.mkdir(parents=True,exist_ok=True)
 subprocess.run(['pdftoppm','-scale-to','1500','-png',str(root/'manuscript.pdf'),str(out/'page')],check=True)
 for item in read(root/'figures/FIGURE_MANIFEST.json')['figures']:subprocess.run(['pdftoppm','-scale-to','1800','-singlefile','-png',str(root/'figures'/(item['name']+'.pdf')),str(out/item['name'])],check=True)
 write(out/'RENDER_MANIFEST.json',{'pdf_sha256':sha(root/'manuscript.pdf'),'images':[{'file':p.name,'sha256':sha(p)} for p in sorted(out.glob('*.png'))]})
if __name__=='__main__':main()
