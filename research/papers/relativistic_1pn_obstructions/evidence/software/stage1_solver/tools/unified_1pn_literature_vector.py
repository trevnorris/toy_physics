"""Extract source plot vector paths without fitting a physical exclusion model."""
import argparse,json,subprocess,hashlib,xml.etree.ElementTree as ET
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();c=json.loads(a.input.read_text());page=str(c['page']+1)
subprocess.run(['pdftocairo','-f',page,'-l',page,'-svg',c['pdf'],c['svg']],check=True)
root=ET.parse(c['svg']);rows=[]
for e in root.iter():
 if e.tag.endswith('path') and 'stroke:rgb(0%,0%,100%)' in e.attrib.get('style',''):
  rows.append(dict(e.attrib))
out={'pdf_sha256':hashlib.sha256(Path(c['pdf']).read_bytes()).hexdigest(),'svg_sha256':hashlib.sha256(Path(c['svg']).read_bytes()).hexdigest(),'blue_paths':rows};a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
