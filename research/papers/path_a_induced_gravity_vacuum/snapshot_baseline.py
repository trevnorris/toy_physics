"""One-time export from pinned git trees. Offline rebuilds use the shipped evidence."""
import hashlib
import re
import subprocess
from common import BASE, ROOT, STAGES, guard, item, require, write

repo = ROOT.parents[2]
def git(*args, data=None):
    return subprocess.check_output(["git", *args], input=data, cwd=repo)
def main():
    guard()
    require(git("rev-parse","HEAD").decode().strip()==BASE,"checkpoint")
    digests = {"A1":"2675e186","A2":"685b6def","A3a":"a70a5b9d","A3b":"0b3f30fa"}
    inventory = []
    def copy(stage, src, dest):
        rev=STAGES[stage]
        mode,_,oid=git("ls-tree",rev,"--",src).split(b"\t")[0].decode().split()
        require(git("rev-parse",BASE+":"+src).decode().strip()==oid,src)
        data=git("cat-file","blob",oid)
        pointer=None
        if mode=="120000":
            pointer=data.decode()
            key=pointer.split("/")[-1]
            match=re.fullmatch(r"MD5E-s(\d+)--([a-f0-9]{32})\..+",key)
            require(match is not None,key)
            data=(repo/src).read_bytes()
            require(len(data)==int(match[1]) and hashlib.md5(data).hexdigest()==match[2],key)
        out=ROOT/dest
        out.parent.mkdir(parents=True,exist_ok=True)
        out.write_bytes(data)
        record=dict(**item(out),source=src,commit=rev,blob=oid)
        if pointer:
            record["annex_pointer"]=pointer
        inventory.append(record)
        return record
    copy("P5","research/papers/path_b_relativistic_defect/PARAMETER_LEDGER.json","evidence/P5/ledger.json")
    copy("A3b","scripts/s11c_guarded_run.py","scripts/s11c_guarded_run.py")
    for stage,stem in [("A1","path_a_stage1_a1_parent_config"),("A2","path_a_stage2_a2_config"),
                       ("A2","path_a_stage2_a2_projection_config"),("A3a","path_a_stage3_a3a_config")]:
        copy(stage,"software/stage1_solver/tools/"+stem+".json",f"evidence/{stage}/{stem}.json")
    selections = {
       "A1":"r3_scalar_stieltjes scalar_stieltjes_sympy r3_pole_refined8192_eps0p1_s0_fr_n5 tensor_compare parent_audit_sympy bv_sympy bv_wolfram_clean sharp_all_domains sharp_retarded_obstruction capped_report_summary final_figure_data r3_spectrum r3_scalar_cut_final_assessment_mesh65536 euclidean_monotonicity portal_p1_m0 portal_p1_m0p1 portal_p2_m0 portal_p2_m0p1 portal_p2_m1 portal_p2_m10",
       "A2":"summary projection_summary round1_figure_endpoints sources stationary_sympy stationary_wolfram v2b_geodesic_lock_sympy v2b_geodesic_lock_wolfram projected_sympy",
       "A3a":"measure comparison_clean checks_sympy checks_clean_wolfram composite_global gap_critical onsets_bilayer trace_bound fem_winding_wolfram asymptotics asymptotics_wolfram window_sympy window_wolfram",
       "A3b":"measure signs static bath_budget_rad bath_budget_dust sympy controls_wolfram metric_wolfram sign_controls_sympy"}
    for stage,no,last in [("A1","1",3),("A2","2",2),("A3a","3",2),("A3b","3",1)]:
        prefix="path_a_stage"+no+"_"+stage.lower()
        top="research/pde_ledger_v3/_measurements/"+prefix
        rec=copy(stage,top+".json","evidence/"+stage+"/manifest.json")
        require(rec["sha256"].startswith(digests[stage]),"manifest digest")
        for suffix in ["","_methods","_opus_review_r"+str(last)]+(["_continuum_pole","_retarded_domain"] if stage=="A1" else []):
            copy(stage,"software/stage1_solver/reports/"+prefix+suffix+".md","evidence/"+stage+"/"+("report"+suffix)+".md")
        names=selections[stage].split()
        if stage=="A3a":
            names += [kind+"_"+pop+n for kind in ("transition","response") for pop in ("PathB","Mix1","Mix2") for n in ("2","3")]
        for name in names:
            ext=".json" if stage=="A1" else ".jsonl"
            src=top+"_data/"+(prefix+"_" if stage in ["A3a","A3b"] else "")+name+ext
            copy(stage,src,f"evidence/{stage}/{name}{ext}")
    # Read git link blobs only. No raw object is dereferenced.
    tree=git("ls-tree","-r",STAGES["A1"],"--","research/pde_ledger_v3/_measurements/path_a_stage1_a1_data/").decode().splitlines()
    links=[]
    for entry in tree:
        metadata,path=entry.split("\t")
        if path.endswith(".raw.jsonl"):
            mode,_,oid=metadata.split()
            links.append(dict(path=path,mode=mode,blob=oid))
    refs=[r for r in links if r["mode"]=="120000"]
    stream=git("cat-file","--batch",data=("".join(r["blob"]+"\n" for r in refs)).encode()).splitlines()
    for r,text in zip(refs,stream[1::2],strict=True):
        r["git_link"]=text.decode()
        r["annex_key"]=text.decode().split("/")[-1]
    compact=[r for r in inventory if r.get("annex_pointer")]
    policy=dict(plain_files=[r["path"] for r in compact],count=len(compact),bytes=sum(r["bytes"] for r in compact),raw_links_only=len(links),purpose="Compact A1 summaries are regular files in the offline publication. Only Git link bytes and identities are retained for the bulk raw chunks.")
    write(ROOT/"SOURCE_MANIFEST.json",dict(baseline=BASE,checkpoints=STAGES,files=inventory,excluded_raw_git_entries=links,annex_policy=policy))
if __name__=="__main__":
    main()

