"""Exploratory quenched bare TT clover measurement on the sixteen archived configurations."""
import hashlib
import json
from itertools import combinations

import numpy as np
from m1c_ext_controls import window
from m1e_response import ROOT, OUT, write_csv

PARENT = "53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843"
VOLUME = 8**4
CHANNELS = [(i,j,d) for i,j in combinations(range(4),2)
            for d in range(4) if d not in (i,j)]


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def clovers(links):
    """Each positive elementary plaquette at four base sites has identical orientation."""
    field = {}
    for mu,nu in combinations(range(5),2):
        u,v = links[...,mu],links[...,nu]
        axis_mu,axis_nu = 4-mu,4-nu
        plaq = (u*np.roll(v,-1,axis_mu)*np.roll(u,-1,axis_nu).conj()*v.conj()).imag
        pair = plaq+np.roll(plaq,1,axis_mu)
        field[mu,nu] = (pair+np.roll(pair,1,axis_nu))/4
        field[nu,mu] = -field[mu,nu]
    return field


def transform(path,width,hi):
    links = np.memmap(path,"<c16",mode="r",shape=(24,8,8,8,8,5))
    F = clovers(links)
    W = window(width)
    # The two specified faces have W=1/2 analytically.
    W[np.abs((np.arange(24)+12)%24-12)==width/2] = .5
    slab = W>=.5
    beta = .45+(hi-.45)*W
    perp = (beta+np.roll(beta,-1))/2
    perp = (perp+np.roll(perp,1))/2
    coeff = lambda v:v[:,None,None,None,None]
    results = np.zeros((2,len(CHANNELS),3),complex)
    for mu,nu in combinations(range(4),2):
        tensor = coeff(beta)*sum(F[mu,d]*F[nu,d] for d in range(4) if d not in (mu,nu))
        tensor += coeff(perp)*F[mu,4]*F[nu,4]
        for n,mask in enumerate((slab,~slab)):
            modes = np.fft.fftn(tensor[mask].sum(axis=0))
            for c,(i,j,d) in enumerate(CHANNELS):
                if (i,j)==(mu,nu):
                    for freq in range(3):
                        idx = [0]*4
                        idx[3-d] = freq
                        results[n,c,freq] = modes[tuple(idx)]
    return results, (int(slab.sum()),int((~slab).sum()))


def estimate(modes,connected):
    if connected:
        return (abs(modes-modes.mean(axis=0))**2).sum(axis=0).mean()/((len(modes)-1)*VOLUME)
    return (abs(modes)**2).mean()/VOLUME


def main():
    parent = OUT.parent/"model_m_stage1c.json"
    if digest(parent)!=PARENT:
        raise ValueError("M1c manifest hash")
    pinned = json.loads(parent.read_text())["sha256"]
    raw,summary,inputs = [],[],{}
    for width,hi in ((4,127),(6,127),(8,127),(6,160)):
        values = []
        for replica in range(4):
            tag = f"wall-8-8-24-H{width}-b{hi}-r{replica}-q0"
            base = OUT.parent/"model_m_stage1c_data"/tag
            for filename in ("input.json","sector.json","links-64.bin"):
                path = base/filename
                rel = str(path.relative_to(ROOT))
                inputs[rel] = digest(path)
                if inputs[rel]!=pinned[rel]:
                    raise ValueError(rel)
            cfg = json.loads((base/"input.json").read_text())
            if not json.loads((base/"sector.json").read_text())["zero"] or cfg["lo"]!=.45 or cfg["hi"]!=hi/100:
                raise ValueError(tag)
            modes,counts = transform(base/"links-64.bin",width,hi/100)
            values.append(modes)
            for n,mask in enumerate(("slab","exterior")):
                for c,(mu,nu,d) in enumerate(CHANNELS):
                    for k,z in enumerate(modes[n,c]):
                        raw.append(dict(snapshot=tag,mask=mask,layers=counts[n],mu=mu,nu=nu,axis=d,
                            k=k,T_re=z.real,T_im=z.imag,raw_power_over_V4=abs(z)**2/VOLUME))
        all_modes = np.asarray(values)
        for n,mask in enumerate(("slab","exterior")):
            for group in ("Euclidean","spatial"):
                indices = [c for c,channel in enumerate(CHANNELS) if group=="Euclidean" or min(channel)>0]
                for k in range(3):
                    sample = all_modes[:,n,:,k][:,indices]
                    val = estimate(sample,k==0)
                    deletions = np.array([estimate(np.delete(sample,r,axis=0),k==0) for r in range(4)])
                    se = np.sqrt(3/4*np.sum((deletions-deletions.mean())**2))
                    simple = (abs(sample)**2).mean(axis=1).std(ddof=1)/(2*VOLUME) if k else ""
                    summary.append(dict(H_over_a=width,beta_in=hi/100,mask=mask,layers=counts[n],
                        group=group,channels=len(indices),replicas=4,k=k,q_a=k*np.pi/4,
                        estimator="connected variance" if k==0 else "mean power",C=val,
                        SE_jack=se,SE_sample=simple,SNR=abs(val)/se if se else "",zero_SE=se==0,
                        **{f"delete_{r}":x for r,x in enumerate(deletions)}))
    write_csv("quenched_fft.csv",raw)
    write_csv("quenched_TT.csv",summary)
    with (OUT/"quenched_inputs.json").open("x") as f:
        json.dump(inputs,f,indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()

