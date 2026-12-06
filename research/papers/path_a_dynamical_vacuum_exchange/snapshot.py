"""Vendor scientifically relevant inputs from precisely named Git objects."""
import hashlib
import subprocess
from common import ROOT,BASE,PINS,guard,write,sha,require

def main():
    guard()
    records=[]
    def copy(commit,source,target):
        data=subprocess.check_output(["git","show",commit+":"+source],cwd=ROOT)
        path=ROOT/"evidence"/target
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_bytes(data)
        records.append(dict(path=path.relative_to(ROOT).as_posix(),source=source,commit=commit,
                            sha256=sha(path),git_blob=hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()))
    m="research/pde_ledger_v3/_measurements/"
    copy(BASE,"research/papers/path_a_induced_gravity_stability/PARAMETER_LEDGER.json","parent_ledger.json")
    copy(PINS["A2"],m+"path_b_stage1_b1_data/neutral_up.json.gz","neutral_up.json.gz")
    for stage,stem,names in [("A2","path_a_stage2_a2",["sources","round1_figure_endpoints","v2b_geodesic_lock_sympy","v2b_geodesic_lock_wolfram"]),("A3b","path_a_stage3_a3b",["measure","signs","static","bath_budget_rad","bath_budget_dust","verification","metric_sympy","metric_wolfram"])]:
        for n in names:
            copy(PINS[stage],m+stem+"_data/"+("" if stage=="A2" else stem+"_")+n+".jsonl",stage+"/"+n+".jsonl")
        # The seals are compact, immutable indices of the original experiments.
        copy(PINS[stage],m+stem+".json.sha256",stage+"/manifest.sha256")
        copy(PINS[stage],m+stem+".json",stage+"/manifest.json")
    require(sha(ROOT/"evidence/neutral_up.json.gz")=="3ae4007f61a9b25e2c18a1016233391a8090ab5f47462cb0f67544586a41ee86","neutral profile")
    write(ROOT/"SOURCE_MANIFEST.json",dict(baseline=BASE,stages=PINS,files=records))
if __name__=="__main__":main()
