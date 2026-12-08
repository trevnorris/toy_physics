"""Deterministic spin-reduced control and non-circular shard inputs."""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
import csv
import hashlib
import json
import math
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
MEAS = ROOT / "research/pde_ledger_v3/_measurements"
OLD = MEAS / "model_m_stage1c_data"
OUT = MEAS / "model_m_stage1c_ext_data"
PARENT_SHA = "53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843"
MASSES = (-.7, -.9, -1.1, -1.3, -1.5)
J = np.arange(24)
COORD = (J+12)%24-12

def write(name, data):
    (OUT/name).write_text(json.dumps(data, indent=1, allow_nan=False)+"\n")

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20), b""):h.update(block)
    return h.hexdigest()

def window(h):
    z=np.arcsinh(3.)*np.tan(np.pi*COORD/24)/np.tan(np.pi*h/48)
    return 1/(1+(np.sinh(np.clip(z,-60,60))/3)**2)

def reduced(p, mass, par, normal):
    block=np.zeros((48,48),complex)
    block[2*J,2*J]=block[2*J+1,2*J+1]=5+mass-par*np.sum(np.cos(p))
    block[2*J,2*J+1]=block[2*J+1,2*J]=1j*par*np.linalg.norm(np.sin(p))
    block[2*J,2*((J-1)%24)]=-np.roll(normal,1)
    block[2*J+1,2*((J+1)%24)+1]=-normal
    return block

def orbit(k):
    return math.factorial(4)//math.prod(math.factorial(n) for n in Counter(k).values())*2**sum(n not in (0,4) for n in k)

def spectra(par, normal, mass):
    candidates=[]
    for k in combinations_with_replacement(range(5),4):
        A=reduced(np.pi*np.array(k)/4,mass,par,normal)
        if any(k):
            singular=np.linalg.svd(A,compute_uv=False)[::-1]
        else:
            _,s,vh=np.linalg.svd(A)
            singular=s[::-1]
            keep=abs(s-s[-1])<1e-11
            density=(abs(vh[keep])**2).reshape(sum(keep),24,2).sum(axis=2).mean(axis=0)
            p0=np.repeat(singular,2)[:6].tolist()
            if sum(keep)!=2 or abs(density.sum()-1)>1e-12:raise RuntimeError("p=0 multiplet")
            p_each=[(abs(vh[-1-i//2])**2).reshape(24,2).sum(axis=1).tolist() for i in range(6)]
        for i,value in enumerate(singular[:3]):
            candidates.extend([(float(value),k)]*min(6,2*orbit(k)))
    low=sorted(candidates)[:6]
    return dict(sigma=[t[0] for t in low],momentum_class=[t[1] for t in low],sigma_p0=p0,p_MF=density.tolist(),
                right_profiles_p0_basis=p_each)

def main():
    manifest=MEAS/"model_m_stage1c.json"
    if sha(manifest)!=PARENT_SHA:raise RuntimeError("parent manifest")
    sealed=json.loads(manifest.read_text())["sha256"]
    controls=[];shards=[];sources={}
    def verify(path):
        key=str(path.relative_to(ROOT))
        digest=sha(path)
        if digest!=sealed[key]:raise RuntimeError(key)
        return digest
    for h,b in [(4,127),(6,127),(8,127),(6,160)]:
        for r in range(4):
            tag=f"wall-8-8-24-H{h}-b{b}-r{r}-q0"
            loc=OLD/tag
            path=loc/"links-64.bin"
            inputs={p:verify(loc/p) for p in ("links-64.bin","links-64.audit.json","sector.json")}
            audit=json.loads((loc/"links-64.audit.json").read_text())
            if audit["coherent"] or not json.loads((loc/"sector.json").read_text())["zero"]:raise RuntimeError("coherent flux")
            par,normal=np.asarray(audit["layer"]).T**.25
            links=np.memmap(path,"<c16",mode="r",shape=(24,8,8,8,8,5))
            loops=np.stack([links[...,mu].prod(axis=4-mu).reshape(24,-1).mean(axis=1) for mu in range(4)],axis=1)
            sources[tag]=dict(sha256=inputs,parallel=par.tolist(),normal=normal.tolist(),
                              wrapping_loops=np.stack([loops.real,loops.imag],axis=-1).tolist())
            for m in MASSES:
                mass=.3-(.3-m)*window(h)
                rec=spectra(par,normal,mass)
                probe=float(np.linalg.svd(reduced(np.array([.05,0,0,0]),mass,par,normal),compute_uv=False)[-1])
                vel=math.sqrt(max(0,probe**2-rec["sigma_p0"][0]**2))/math.sin(.05)
                controls.append(dict(snapshot=tag,m_in=m,H=h,beta_in=b/100,replica=r,**rec,sigma_probe=probe,v_F_MF=vel))
                for side in ("left","right"):
                    mask=(COORD<0)&(COORD!=-12) if side=="left" else (COORD>0)
                    avg=np.asarray(rec["p_MF"])[mask]@loops[mask]
                    if min(abs(avg))<1e-12:raise RuntimeError("ambiguous phase")
                    shards.append(dict(shard_id=len(shards),snapshot=tag,beta_in=b/100,H=h,replica=r,m_in=m,side=side,
                        links_relpath=str(path.relative_to(ROOT)),links_sha256=inputs["links-64.bin"],theta_leaf=(np.angle(avg)/8).tolist(),
                        run_twist_min=m in (-.9,-1.1,-1.3),run_dispersion=m==-1.1))
    if (len(shards),sum(r["run_twist_min"] for r in shards),sum(r["run_dispersion"] for r in shards))!=(160,96,32):raise RuntimeError("coverage")
    write("sources.json",sources);write("meanfield.json",controls);write("shards.json",shards)
if __name__=="__main__":main()
