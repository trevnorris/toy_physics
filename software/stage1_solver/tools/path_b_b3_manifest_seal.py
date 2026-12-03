#!/usr/bin/env python3
"""Pure bookkeeping after the guarded manifest assembler exits.
Copies the completed guard record into the manifest and rehashes artifacts;
no CAS, numerical analysis, plotting, field evolution or physics-value test.
"""
import argparse,json
from pathlib import Path
from path_b_b3_manifest import BASE,read,write,digest,build_record,preservation
ap=argparse.ArgumentParser();ap.add_argument('--input',required=True);ap.add_argument('--output',required=True);a=ap.parse_args();cfg=read(a.input);m=read(cfg['assembled']);folder=Path('_scratch/s11c')/cfg['assembly_run_name'];record=build_record(folder,m['historical_B3_source_resolutions'])
if record['exit_code']!=0:raise RuntimeError('assembler did not complete successfully')
m['run_history'].append(record);m['assembly_metadata']['guard_record_pending_until_seal']=None;m['assembly_metadata']['mechanical_seal_command']=['python3',__file__,'--input',a.input,'--output',a.output]
checks=[]
for x in m['artifacts']:
 current=digest(x['path']);checks.append({'path':x['path'],'expected':x['sha256'],'actual':current['sha256'],'matches':x['sha256']==current['sha256']})
m['artifact_hash_validation']={'checked':len(checks),'mismatches':[x for x in checks if not x['matches']]};m['preservation']=preservation();p=m['preservation'];write(a.output,m)
if m['artifact_hash_validation']['mismatches'] or p['HEAD']!=BASE or p['tracked_status'] or p['staged_names'] or p['B1_hash_mismatches'] or p['B2_current_artifact_mismatches'] or p['B2_historical_mismatches']:raise RuntimeError('final preservation failure; raw manifest retained')
receipt={'manifest':digest(a.output),'artifacts_checked':len(checks),'B1_hashes':p['B1_hash_entries_checked'],'B2_current_hashes':p['B2_current_artifacts_checked'],'B2_historical_hashes':p['B2_historical_preserved_paths_checked'],'run_records':len(m['run_history']),'base_commit':BASE,'tracked_status':p['tracked_status'],'push_performed':False,'B3_commit_performed':False};write('_scratch/path_b_b3/final_verification.json',receipt);print(json.dumps(receipt),flush=True)
