"""Incremental provenance/resource inventory; explicitly not a Stage A1 seal."""
import hashlib,json,subprocess
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path('/var/projects/toy_physics');BASE='73289231ef96283fe8917db301374f5c97aece05'
D=ROOT/'research/pde_ledger_v3/_measurements/path_a_stage1_a1_data';OUT=D/'progress_accounting_1730.json';raw=(D/'progress_accounting_1730.raw.jsonl').open('x');objects={}
FORBIDDEN={ROOT/'docs/notes/path_a_gravity_vacuum_preregistration_2026-12-03.md',ROOT/'docs/notes/path_b_defect_preregistration_2026-12-02.md',ROOT/'docs/notes/paper4_stage1_preregistration_2026-12-01.md'}
def allowed(p):
    r=p.resolve();r.relative_to(ROOT)
    if r in FORBIDDEN:raise ValueError('Blindness exclusion')
    return r
def sha(p):
    p=allowed(p);h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()
def load(p):return json.loads(allowed(p).read_text())
def emit(k,v):objects[k]=v;raw.write(json.dumps({'key':k,'value':v})+'\n');raw.flush();print(json.dumps({'key':k,'value':v}),flush=True)
def checkpoint():OUT.write_text(json.dumps(objects,indent=2)+'\n')
initial=load(ROOT/'_scratch/path_a_stage1_a1/prelaunch_pins.json');head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
emit('baseline_raw',{'baseline':BASE,'current_HEAD':head,'initial_pins':initial,'initial_pins_sha256':sha(ROOT/'_scratch/path_a_stage1_a1/prelaunch_pins.json')})
emit('baseline_assessment',{'current_HEAD_matches_locked_baseline':head==BASE,'scope':'No preregistration contents were opened by this inventory. Initial immutable pin records are retained verbatim.'})
attempts=[];peak=0;hwm=0;swapmax=0
for folder in sorted((ROOT/'_scratch/s11c').glob('path_a_stage1_a1_*')):
    if not folder.is_dir():continue
    done=folder/'outcome.json'
    if not done.exists():attempts.append({'name':folder.name,'status':'no_completed_outcome_at_snapshot','guard_directory':str(folder.relative_to(ROOT))});continue
    outcome=load(done);inv=load(folder/'invocation.json') if (folder/'invocation.json').exists() else None;eff=load(folder/'effective-limits.json') if (folder/'effective-limits.json').exists() else None;duration=load(folder/'duration-validation.json') if (folder/'duration-validation.json').exists() else None
    current=[];high=[];swaps=[];unparsed=[];sample=folder/'resource-samples.jsonl'
    if sample.exists():
        with sample.open() as f:
            for j,line in enumerate(f,1):
                try:r=json.loads(line)
                except json.JSONDecodeError:unparsed.append(j);continue
                for key,target in [('memory.current',current),('memory.peak',high),('memory.swap.current',swaps)]:
                    if str(r.get(key,'')).isdigit():target.append(int(r[key]))
    row={'name':folder.name,'outcome':outcome,'invocation':inv,'effective_limits':eff,'duration_validation':duration,'sample_count':len(current),'sampled_peak_bytes':max(current,default=None),'kernel_memory_peak_HWM_bytes':max(high,default=None),'sampled_swap_max_bytes':max(swaps,default=None),'unparsed_resource_sample_lines':unparsed,'limitsVerified':outcome.get('limitsVerified'),'record_hashes':{p.name:sha(p) for p in sorted(folder.iterdir()) if p.is_file()}}
    emit(folder.name+'_raw',row)
    row['accounting']={'observed_swap_zero':bool(swaps) and max(swaps)==0,'hard_swap_cap_zero':eff is not None and str(eff.get('memory.swap.max'))=='0','no_requested_wall_or_inactivity_deadline':inv is not None and inv.get('wallDeadlineSeconds') is None and inv.get('inactivityDeadlineSeconds') is None,'effective_runtime_infinite':duration is not None and duration.get('actual',{}).get('RuntimeMaxUSec')=='infinity','CPU_limit_qualification':'No CPU deadline was requested by the Stage A1 scripts. Guard records do not individually attest inherited RLIMIT_CPU.'}
    emit(folder.name+'_accounting',row['accounting']);attempts.append(row);peak=max(peak,max(current,default=0));hwm=max(hwm,max(high,default=0));swapmax=max(swapmax,max(swaps,default=0))
    if len(attempts)%25==0:checkpoint()
emit('run_inventory',attempts)
pins=[]
for p in sorted((ROOT/'_scratch/path_a_stage1_a1/runs').glob('*/prelaunch.json')):
    data=load(p);record={'path':str(p.relative_to(ROOT)),'source_pin_record_sha256':sha(p),'baseline_HEAD':data.get('baseline_HEAD'),'deadlines':data.get('deadlines'),'inputs':[]}
    for name,expected in data.get('input_sha256',{}).items():
        path=ROOT/name
        try:actual=sha(path);status='current_hash_recorded'
        except (FileNotFoundError,ValueError):actual=None;status='not_read_missing_or_scope_excluded'
        rawrow={'path':name,'prelaunch_sha256':expected,'current_sha256':actual,'status':status};emit('pin_'+p.parent.name+'_'+name,rawrow);record['inputs'].append({**rawrow,'matches':actual==expected if actual is not None else None})
    pins.append(record)
emit('prelaunch_pins',pins);checkpoint()
paths=set((ROOT/'software/stage1_solver/tools').glob('path_a_stage1_a1_*'))
paths.update(D.glob('*'));paths.update((ROOT/'software/stage1_solver/reports').glob('path_a_stage1_a1*'));paths.update((ROOT/'software/stage1_solver/reports/figures').glob('path_a_stage1_a1*'))
files=[]
for p in sorted(paths):
    if p.is_dir():files.extend(q for q in p.rglob('*') if q.is_file())
    elif p.is_file():files.append(p)
inventory=[]
for p in sorted(set(files)):
    if p in [OUT,D/'progress_accounting_1730.raw.jsonl']:continue
    before=p.stat();digest=sha(p);after=p.stat();row={'path':str(p.relative_to(ROOT)),'sha256_at_snapshot':digest,'bytes':after.st_size,'unchanged_during_hash':before.st_size==after.st_size and before.st_mtime_ns==after.st_mtime_ns,'mtime_ns':after.st_mtime_ns};emit('artifact_'+row['path'],row);inventory.append(row)
emit('artifact_inventory',inventory)
emit('summary',{'timestamp_utc':datetime.now(timezone.utc).isoformat(),'guard_directories_observed':len(attempts),'completed_guard_outcomes':sum('outcome' in r for r in attempts),'artifact_records':len(inventory),'maximum_sampled_memory_bytes':peak,'maximum_kernel_memory_peak_HWM_bytes':hwm,'maximum_observed_swap_bytes':swapmax,'snapshot_only':True,'Stage_A1_complete':False,'sealed_complete_manifest':False,'qualification':'Active jobs and artifacts can change after this inventory. Failed attempts are retained as history. This file is not the requested complete-stage seal.'});checkpoint();raw.close()
