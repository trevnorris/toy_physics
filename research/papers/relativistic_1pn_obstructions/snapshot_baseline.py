#!/usr/bin/env python3
"""Export an allowlisted immutable evidence closure; never execute old producers."""
import argparse, ast, hashlib, json, pathlib, re, subprocess

BASE = 'e3c81cde406460a86b25678e42a64454a8d12e36'

def main():
    p=argparse.ArgumentParser(); p.add_argument('--input',required=True); p.add_argument('--output',required=True)
    a=p.parse_args(); root=pathlib.Path(a.output).resolve()
    def git(*args): return subprocess.check_output(['git','-C',a.input,*args])
    tree={}
    for line in git('ls-tree','-r',BASE).decode().splitlines():
        meta,path=line.split('\t'); mode,kind,oid=meta.split(); tree[path]=(mode,oid)
    def blob(path): return git('cat-file','blob',tree[path][1])
    selected={'scripts/s11c_guarded_run.py',
      'docs/notes/cross_sector_units_and_notation_todo_2026-11-29.md',
      'docs/notes/paper4_microscopic_emergent_spin2_notes_2026-11-30.md'}
    for path in tree:
        if path.startswith(('software/stage1_solver/tools/unified_1pn_',
          'software/stage1_solver/reports/unified_1pn_',
          'research/pde_ledger_v3/_measurements/unified_1pn_',
          'software/stage1_solver/tools/cross_sector_trilogy_dimensional_audit',
          'research/pde_ledger_v3/_measurements/cross_sector_trilogy_dimensional_audit')):
            selected.add(path)
    for paper in ['gliding_mouth_0pn','two_sided_charge_light']:
        for name in ['manuscript.tex','appendices.tex','numbers.tex','NUMBER_PROVENANCE.json',
                     'CLAIM_EVIDENCE.json','CLAIM_EVIDENCE.md','LITERATURE.md','references.bib']:
            path=f'research/papers/{paper}/{name}'
            if path in tree: selected.add(path)
    allowed=('software/stage1_solver/tools/','research/pde_ledger_v3/_measurements/')
    reasons={x:'primary selection' for x in selected}; pending=list(selected)
    while pending:
        path=pending.pop()
        if path.startswith('research/papers/'): continue
        data=blob(path).decode('utf-8')
        refs=set(re.findall(r'(?:software/stage1_solver/tools|research/pde_ledger_v3/_measurements)/[A-Za-z0-9_./-]+\.(?:py|wl|json)',data))
        if path.endswith('.py'):
            for node in ast.walk(ast.parse(data)):
                names=[node.module] if isinstance(node,ast.ImportFrom) else [n.name for n in node.names] if isinstance(node,ast.Import) else []
                for name in names:
                    if name: refs.add(str(pathlib.PurePosixPath(path).parent/(name.split('.')[0]+'.py')))
        for ref in refs & tree.keys():
            if not ref.startswith(allowed) or any(x in ref.lower() for x in ['mouth_r4','mouth_r3','production','state_']): continue
            if ref not in selected: selected.add(ref); pending.append(ref); reasons[ref]='dependency of '+path
    entries=[]
    for path in sorted(selected):
        mode,oid=tree[path]
        if mode!='100644' and mode!='100755': raise RuntimeError('Non-regular evidence: '+path)
        data=blob(path); entries.append(dict(path=path,git_blob=oid,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),selection=reasons[path]))
    manifest=dict(baseline_commit=BASE,paper_checkpoints={'Paper1':'356445e1','Paper2':'ba1431e7'},
      policy='Immutable Git blobs; old producers are provenance only. No production states, radius-three data or run replay.',files=entries)
    root.mkdir(parents=True,exist_ok=True)
    for name in ['SOURCE_SELECTION.json','SOURCE_MANIFEST.json']:
        dest=root/name
        if dest.exists() and json.loads(dest.read_text())!=manifest: raise RuntimeError('Refusing changed snapshot '+name)
        dest.write_text(json.dumps(manifest,indent=2)+'\n')
    for row in entries:
        dest=root/'evidence'/row['path']; dest.parent.mkdir(parents=True,exist_ok=True); data=blob(row['path'])
        if dest.exists() and dest.read_bytes()!=data: raise RuntimeError('Refusing changed evidence '+str(dest))
        dest.write_bytes(data)
    print(json.dumps({'baseline':BASE,'files':len(entries),'bytes':sum(e['bytes'] for e in entries)}))

if __name__=='__main__': main()
