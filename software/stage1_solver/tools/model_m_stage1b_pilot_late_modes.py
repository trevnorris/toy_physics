"""Check the wall-mode conclusion on the longer-equilibrated saved core histories."""
import concurrent.futures
import json
import os
from model_m_stage1b_pilot_singular import solve
from model_m_stage1b_pilot_spectra_summary import group_statistics
from model_m_stage1b_pilot_transition import output,dump

def main():
    jobs=[("slab-long",6,16,p,[.1,.2,.4],"profile") for p in sorted(output.glob("longprobe-6-16-*/config-*.bin"))]
    if len(jobs)!=4:raise ValueError("four long-history configurations required")
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(4,len(os.sched_getaffinity(0)))) as pool:
        list(pool.map(solve,jobs))
    allrows=[]
    for f in sorted((output/"singular").glob("longprobe-*-profile.json")):
        for r in json.loads(f.read_text()):
            r["_start"]=int(r["file"].split("/")[0].split("-")[-1]);allrows.append(r)
    sys=[]
    for u in [.1,.2,.4]:
        rr=[r for r in allrows if r["m"]==u];m={"m1":u}
        for r in rr:r["core"]=r["v_density"][0];r["leaflet"]=(r["v_density"][3]+r["v_density"][-3])/2
        for key in ["sigma","v_left_chirality","v_right_chirality","core","leaflet","v_density","u_density"]:
            mean,se=group_statistics(rr,key);m[key]=mean.tolist();m[key+"_se"]=se.tolist()
        sys.append(m)
    dump(output/"long_fermion.json",dict(configs=len(jobs),solves=len(allrows),summary=sys,
         max_residual=max(r["residual"] for r in allrows)))
    print("long histories",len(jobs),"new squared-Wilson solutions",len(allrows))
if __name__=="__main__":main()
