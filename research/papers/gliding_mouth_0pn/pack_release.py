"""Deterministic offline release candidate; no publication, Git or physics execution."""
from pathlib import Path
import hashlib,json,zipfile
P=Path(__file__).resolve().parent
ROOT_FILES=['manuscript.tex','manuscript.pdf','references.bib','README.md','REPRODUCIBILITY.md',
 'CLAIM_EVIDENCE.md','AUTHOR_DECISIONS.md','AUTHOR_REPORT.md','LITERATURE.md','VALIDATION.md','VALIDATION.json',
 'NUMBER_PROVENANCE.json','SOURCE_MANIFEST.json','requirements.txt','build.sh','reproduce.py',
 'render_figures.py','snapshot_baseline.py','validate_package.py','pack_release.py','check_release.py']
def main():
 paths=[P/n for n in ROOT_FILES]
 for folder in ('evidence','calculations','scripts'):
  paths += [p for p in (P/folder).rglob('*') if p.is_file() and '__pycache__' not in p.parts]
 paths += [P/'figures'/n for n in ('family.pdf','causal.pdf','boxes.pdf','momentum.pdf','impedance.pdf','provenance.json')]
 paths=sorted(set(paths));records=[]
 for p in paths:
  if not p.is_file() or p.is_symlink():raise RuntimeError('Missing/nonregular release file: '+str(p))
  records.append({'path':str(p.relative_to(P)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
 manifest={'baseline':'a635c83c9f8394daf071c9c007cc9ce8d3977428','status':'Author inspection / Zenodo release candidate; no license or DOI assigned','files':records}
 data=(json.dumps(manifest,indent=2)+'\n').encode();out=P/'release';out.mkdir(exist_ok=True)
 archive=out/'gliding_mouth_0pn.zip'
 with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
  def add(name,content):
   info=zipfile.ZipInfo('gliding_mouth_0pn/'+name,date_time=(2026,11,28,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;info.external_attr=(0o100644<<16);z.writestr(info,content)
  for p in paths:add(str(p.relative_to(P)),p.read_bytes())
  add('RELEASE_MANIFEST.json',data)
 (out/'RELEASE_MANIFEST.json').write_bytes(data)
 (out/'SHA256SUMS').write_text(hashlib.sha256(archive.read_bytes()).hexdigest()+'  '+archive.name+'\n')
 print(json.dumps({'archive':str(archive.relative_to(P)),'files':len(records),'bytes':archive.stat().st_size}))
if __name__=='__main__':main()
