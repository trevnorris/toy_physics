"""Preserve the legacy checksum and synchronize both manifest sidecar names.

Bookkeeping only. Scientific artifacts, reports and guard records are unchanged.
"""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json
ROOT=Path('/var/projects/toy_physics');BASE=ROOT/'research/pde_ledger_v3/_measurements/path_a_stage1_a1.json'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1048576),b''):h.update(block)
 return h.hexdigest()
manifest=json.loads(BASE.read_text());archive=ROOT/'_scratch/path_a_stage1_a1/final_sidecar_reconciliation';archive.mkdir(exist_ok=False)
sidecars=[BASE.with_suffix('.sha256'),Path(str(BASE)+'.sha256')]
for p in [BASE,*sidecars]:
 if p.exists():(archive/p.name).write_bytes(p.read_bytes())
record={'purpose':'Preserve legacy checksum history and synchronize both manifest checksum filenames.','previous_manifest_sha256':sha(BASE),'previous_sidecars':{str(p.relative_to(ROOT)):p.read_text() for p in sidecars if p.exists()},'scientific_artifacts_changed':False,'canonical_sidecar_paths':[str(p.relative_to(ROOT)) for p in sidecars]}
(archive/'operation.json').write_text(json.dumps(record,indent=2)+'\n')
additions=[Path(__file__).resolve(),*sorted(archive.iterdir())]
for p in additions:manifest['artifacts'].append({'path':str(p.relative_to(ROOT)),'sha256':sha(p),'bytes':p.stat().st_size})
manifest['artifacts'].sort(key=lambda row:row['path']);manifest['artifact_count']=len(manifest['artifacts']);manifest['sealed_utc']=datetime.now(timezone.utc).isoformat();manifest['checksum_sidecars']=[str(p.relative_to(ROOT)) for p in sidecars];manifest['hash_policy']='All enumerated Stage A1 scripts, data, reports, figures, scratch/history and guard records are hashed. This manifest is hashed only in its two synchronized checksum sidecars; no self-referential digest.';manifest['sidecar_reconciliation']={'record':str((archive/'operation.json').relative_to(ROOT)),'prior_final_manifest_sha256':record['previous_manifest_sha256']}
BASE.write_text(json.dumps(manifest,indent=2)+'\n');digest=sha(BASE)
for p in sidecars:p.write_text(digest+'  '+BASE.name+'\n')
print(json.dumps({'manifest_sha256':digest,'artifact_count':manifest['artifact_count'],'sidecars':manifest['checksum_sidecars']}))
