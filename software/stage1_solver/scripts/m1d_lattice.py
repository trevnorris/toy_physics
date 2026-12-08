"""Exact finite Wilson slabs, archived finite-twist curvatures and kinematic comparators."""
import csv
import io
import json
from itertools import product
from math import asinh, cos, pi, sin, sqrt
import subprocess
import tarfile

import numpy as np
from scipy.stats import ttest_1samp
from m1c_ext_controls import reduced, window
from m1d_wall import MEAS, write_csv

OLD = MEAS/"model_m_stage1c_ext_data"
LSET = (8,12,16,24,32,64)
DELTA = .05


def energy(momentum, mass, par, normal, decompose=False):
    d = reduced(np.array(momentum),mass,par,normal)
    gram = d.conj().T@d
    if not decompose:
        return np.linalg.svd(d,compute_uv=False)[-1]**2
    y = d.copy()
    y[::2,1::2] = 0
    y[1::2,::2] = 0
    transverse = sum(np.sin(momentum)**2)
    commuting = y.conj().T@y+np.diag(np.repeat(par**2,2))*transverse
    return (np.linalg.eigvalsh(gram)[0],np.linalg.eigvalsh(commuting)[0],
            np.max(abs(gram-commuting)),np.linalg.svd(y,compute_uv=False)[-1]**2)


def cone():
    mf = [r for r in json.loads((OLD/"meanfield.json").read_text()) if r["m_in"]==-1.1]
    src = json.loads((OLD/"sources.json").read_text())
    runs=[]
    for h,mout in product((4,6,8),(.3,1.87)):
        runs.append(("free",h,mout,np.ones(24),np.ones(24),None))
    for r in mf:
        links=src[r["snapshot"]]
        runs.append((r["snapshot"],r["H"],.3,np.array(links["parallel"]),np.array(links["normal"]),r))
    cones,anis=[],[]
    for label,h,out,par,normal,ref in runs:
        mass=out-(out+1.1)*window(h)
        start=(0,0,0,0)
        e0=energy(start,mass,par,normal)
        args=([DELTA,0,0,0],mass,par,normal)
        ed,ec,comm,lam=energy(*args,decompose=True)
        speed=sqrt((ed-e0)/sin(DELTA)**2)
        d0=reduced(np.zeros(4),mass,par,normal)
        _,sv,vh=np.linalg.svd(d0)
        keep=abs(sv-sv[-1])<1e-12
        weights=(abs(vh[keep])**2).reshape(-1,24,2).sum(axis=2).mean(axis=0)
        avg=weights@par
        split=(ed-ec)/sin(DELTA)**2
        yshift=(lam-e0)/sin(DELTA)**2
        row=dict(preparation=label,H=h,m_out=out,gap=sqrt(e0),velocity=speed,weighted_link=avg,
                 commuting_remainder=(ec-e0)/sin(DELTA)**2-avg**2,commutator_delta_v2=split,
                 commutator_max=comm,Y_shift=yshift,archive_error=None,max_free_identity=None)
        if ref:
            row["archive_error"]=speed-ref["v_F_MF"]
            if abs(row["archive_error"])>1e-10 or np.max(abs(weights-ref["p_MF"]))>1e-10:
                raise RuntimeError("archived smooth stencil")
        else:
            tests=([DELTA,0,0,0],[.14,-.2,.44,.12],[pi/4,pi/4,0,0])
            row["max_free_identity"]=max(energy(p,mass,par,normal,True)[2] for p in tests)
            if row["max_free_identity"]>5e-14 or abs(speed**2-1-yshift)>2e-11:
                raise RuntimeError("free factorization")
        cones.append(row)
        for L in LSET:
            for p in sorted(set((.05,.1,.2,pi/8,pi/4,2*pi/L,.025,.0125))):
                ea=energy([p,0,0,0],mass,par,normal)
                eb=energy([p/sqrt(2)]*2+[0,0],mass,par,normal)
                va,vb=sqrt((ea-e0)/p**2),sqrt((eb-e0)/p**2)
                anis.append(dict(preparation=label,H=h,m_out=out,L=L,p=p,
                                 sigma_axis=sqrt(ea),sigma_diagonal=sqrt(eb),
                                 twist_axis=p*L,twist_each_diagonal=p*L/sqrt(2),
                                 C_squared=(eb-ea)/p**4,C_speed=(vb-va)/p**2))
    write_csv("cone.csv",cones)
    write_csv("anisotropy.csv",anis)
    coefficients=[]
    for row in cones:
        points=[r for r in anis if r["L"]==8 and all(r[s]==row[s] for s in ("preparation","H","m_out"))]
        pair=sorted(points,key=lambda r:r["p"])[:2]
        coefficients.append(dict(preparation=row["preparation"],H=row["H"],m_out=row["m_out"],
            **{k:(4*pair[0][k]-pair[1][k])/3 for k in ("C_squared","C_speed")}))
    write_csv("anisotropy_limits.csv",coefficients)


def paired():
    with (OLD/"phase2/velocities.csv").open() as file:
        base={(int(r["id"]),int(r["mu"])):r for r in csv.DictReader(file)}
    velocity,ratios=[],[]
    # Stream members read-only. No extraction to disk.
    with subprocess.Popen(["zstd","-dc",OLD/"shard_results.tar.zst"],stdout=subprocess.PIPE) as proc:
        with tarfile.open(fileobj=proc.stdout,mode="r|") as archive:
            for member in archive:
                if not member.name.endswith(".json"):
                    continue
                data=json.load(archive.extractfile(member))
                probes=data["dispersion"]
                if not probes:
                    continue
                meta=data["row"]
                center=np.array([r["sigma"] for r in data["minimum"]["solve"]["modes"][:2]])
                vs=[]
                for d in probes:
                    r=base[(meta["shard_id"],d["mu"])]
                    if (float(r["beta"]),int(r["H"]),int(r["rep"]),r["side"])!=(meta["beta_in"],meta["H"],meta["replica"],meta["side"]):
                        raise RuntimeError("archive key")
                    sym=(np.square(d["minus"]["sigma"][:2])+np.square(d["plus"]["sigma"][:2]))/2-center**2
                    lo,two=np.sqrt([sym[0],np.mean(sym)])/sin(d["dth"])
                    if abs(lo-float(r["velocity"]))>2e-12 or not np.isfinite(two):
                        raise RuntimeError("probe reconstruction")
                    vs.append((lo,two))
                for i,method in enumerate(("lowest","two_level")):
                    for j,axis in enumerate("txyz"):
                        template=dict(beta=meta["beta_in"],H=meta["H"],rep=meta["replica"],side=meta["side"],method=method,axis=axis)
                        velocity.append(dict(**template,v=vs[j][i],v_over_mf=vs[j][i]/float(r["meanfield"])))
                        if j:
                            ratios.append(dict(**template,ratio=vs[j][i]/vs[0][i]))
        if proc.wait():
            raise RuntimeError("archive decompression")
    if (len(velocity),len(ratios),len(base))!=(256,192,128):
        raise RuntimeError("snapshot coverage")
    keys=("beta","H","side","method","axis")
    family=[]
    for key in sorted({tuple(r[k] for k in keys) for r in ratios}):
        vals=np.array([r["ratio"] for r in ratios if tuple(r[k] for k in keys)==key])
        if len(vals)!=4:
            raise RuntimeError("replica pairing")
        family.append(dict(zip(keys,key),n=4,mean=vals.mean(),se=vals.std(ddof=1)/2,
                           p_raw=ttest_1samp(vals,1).pvalue))
    adjusted=0.
    for i,r in enumerate(sorted(family,key=lambda r:r["p_raw"])):
        adjusted=max(adjusted,min(1,(len(family)-i)*r["p_raw"]))
        r["p_Holm"]=adjusted
    write_csv("velocities.csv",velocity)
    write_csv("paired_ratios.csv",ratios)
    write_csv("paired_inference.csv",family)


def species():
    rows=[]
    for L in LSET:
        for p in sorted(set((2*pi/L,.05,.1,.2,pi/8,pi/4))):
            for name,value,slope in (
                ("singular_value_slope",sin(p)/p,-1/6),
                ("fermion_transfer_comparator",asinh(sin(p))/p,-1/3),
                ("Hamiltonian_photon",2*sin(p/2)/p,-1/24),
                ("Euclidean_photon",2*asinh(sin(p/2))/p,-1/12),
                ("DSG_branon_continuous_time",2*sin(p/2)/p,-1/24),
                ("DSG_branon_Euclidean_time",2*asinh(sin(p/2))/p,-1/12)):
                rows.append(dict(L=L,p=p,preparation=name,finite_phase_slope=value,c=1,A=slope))
    write_csv("species.csv",rows)


if __name__=="__main__":
    cone()
    paired()
    species()
