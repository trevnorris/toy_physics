"""Read-only flux, holonomy and sector-resolved observables on archived 6^4 x 16 histories."""
import csv
import itertools
import json
import math
from pathlib import Path

import numpy as np
from model_m_stage1b_pilot_transition import summary

DATA = Path(__file__).resolve().parents[3] / "research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data"
SAVED = DATA / "continuation"
DEST = DATA / "revision_r1"
L, W = 6, 16
CORE = [15, 0, 1]
DIRECTIONS = "txyz"
PAIRS = list(itertools.combinations(range(4), 2))


def count(values):
    labels, counts = np.unique(values, return_counts=True)
    return {str(i): int(n) for i, n in zip(labels, counts)}


def census(links):
    # Stored axes w,z,y,x,t; each parallel link index has the opposite axis order.
    phases = np.angle(links)
    plaquette_flux = {}
    core_counts = {}
    max_error = 0.
    for mu, nu in PAIRS:
        name = DIRECTIONS[mu] + DIRECTIONS[nu]
        ax, ay = 4 - mu, 4 - nu
        def ahead(field, axis):
            return np.roll(field, -1, axis=axis)
        um, un = links[..., mu], links[..., nu]
        oriented = um * ahead(un, ax) * np.conj(ahead(um, ay) * un)
        angles = np.angle(oriented)
        unwrapped = phases[..., mu] + ahead(phases[..., nu], ax) - ahead(phases[..., mu], ay) - phases[..., nu]
        branches = np.rint((unwrapped - angles) / (2*np.pi)).astype(np.int64)
        # The sum of the unwrapped oriented link angles telescopes on each torus.
        exact = -branches.sum(axis=(ax, ay))
        measured = angles.sum(axis=(ax, ay)) / (2*np.pi)
        error = float(np.max(np.abs(measured - exact)))
        if error > 1e-11:
            raise ValueError(f"Plane quantization failed in {name}: {error}")
        max_error = max(max_error, error)
        plaquette_flux[name] = exact.tolist()
        core_counts[name] = count(exact[CORE])
    return plaquette_flux, core_counts, max_error


def holonomies(links, counts):
    # A winding plane can suppress the spatially averaged loop. Only use directions
    # clear of any core flux for the constant-holonomy diagnostic.
    directions = {}
    squares = []
    for mu, name in enumerate(DIRECTIONS):
        loops = links[..., mu].prod(axis=4-mu).reshape(W, -1)
        avg = loops[CORE].mean()
        clean = all(list(dist) == ["0"] for plane, dist in counts.items() if name in plane)
        angle = float(np.angle(avg))
        momenta = (2*np.pi*np.arange(L) - angle)/L
        kinetic = float(np.min(np.sin(momenta)**2))
        directions[name] = dict(phase=angle, coherence=float(abs(avg)), flux_free=clean,
                                layer_phase=np.angle(loops.mean(axis=1)).tolist(),
                                layer_coherence=np.abs(loops.mean(axis=1)).tolist())
        if clean:
            squares.append(kinetic)
    return directions, math.sqrt(sum(squares))


def saved_modes(path, history, start, config):
    source = SAVED / "singular" / f"{path.parent.name}-{path.stem}-profile.json"
    output = []
    for mode in json.loads(source.read_text()):
        if mode["file"] != str(path.relative_to(SAVED)) or mode["mode"] != "profile":
            raise ValueError(str(source))
        row = dict(history=history, start=start, config=config, mass=mode["m"], sigma=mode["sigma"])
        for v in ("v", "u"):
            rho = mode[v+"_density"]
            if abs(sum(rho)-1) > 1e-8:
                raise ValueError("Unnormalized saved singular vector")
            row[v+"_density"] = rho
            for side in ("left","right"):
                row[v+"_"+side+"_chirality"] = mode[v+"_"+side+"_chirality"]
                row[v+"_"+side+"_weight"] = mode[v+"_"+side+"_weight"]
            row[v+"_center"], row[v+"_left_layer"], row[v+"_right_layer"] = rho[0], rho[-3], rho[3]
        output.append(row)
    if sorted(r["mass"] for r in output) != [.1, .2, .4]:
        raise ValueError("Incomplete mass set")
    return output


def potentials(directory):
    series = np.fromfile(directory/"series.bin", dtype="<f8").reshape(-1, W, 2+4*(L//2))
    pairs = series[:, CORE, 2::4].mean(axis=1)
    result = []
    for col in pairs.T:
        sample = summary(col)
        if sample["mean"] <= 2*sample["se"]:
            raise ValueError("Unresolved core correlator")
        result.append((-math.log(sample["mean"])/L, sample["se"]/(L*sample["mean"])))
    return result


def prediction(records, distance):
    factors = []
    for record in records:
        field = []
        for axis in "xyz":
            dist = record["core_counts"]["t"+axis]
            # Sparse compact defects are kept separately in the census.
            winding = int(max(dist, key=dist.get))
            if dist[str(winding)] <= sum(dist.values())/2:
                raise ValueError("Temporal-plane sector not resolved")
            field.append(winding)
        factors.append(np.mean(np.cos(2*np.pi*np.array(field)*distance/L)))
    if abs(factors[0]-factors[1]) > 1e-12:
        raise ValueError("Different winding factors on saved configurations")
    return float(factors[0])


def main():
    records, modes, comparisons = [], [], []
    for history, template, snapshots in [
        ("short", "box-6-16-6-{}", (31,63)),
        ("long", "longprobe-6-16-{}", (79,159)),
        ("Coulomb", "box-6-16--1-{}", (31,63)),
    ]:
        potential, snapshots_by_start = {}, {}
        for index, start in enumerate(("cold","hot")):
            folder = SAVED / template.format(index)
            snapshots_by_start[start] = []
            for config in snapshots:
                path = folder / f"config-{config}.bin"
                links = np.fromfile(path, dtype="<c16").reshape(W,L,L,L,L,5)
                if not np.isfinite(links).all() or np.max(np.abs(np.abs(links)-1)) > 1e-10:
                    raise ValueError(f"Non-unit link in {path}")
                planes, counts, error = census(links)
                loops, floor = holonomies(links, counts)
                record = dict(history=history,start=start,config=config,file=str(path.relative_to(SAVED)),
                              core_counts=counts,planes=planes,quantization_error=error,
                              holonomies=loops,flat_kinetic_floor=floor)
                records.append(record)
                snapshots_by_start[start].append(record)
                modes.extend(saved_modes(path,history,start,config))
            if history != "Coulomb":
                potential[start] = potentials(folder)
        if potential:
            for idx, ((cold, ec), (hot, eh)) in enumerate(zip(potential["cold"], potential["hot"])):
                r = idx+1
                ratio = prediction(snapshots_by_start["hot"],r) / prediction(snapshots_by_start["cold"],r)
                predicted = -math.log(ratio)/L
                comparisons.append(dict(history=history,R=r,cold=cold,hot=hot,delta=hot-cold,
                                        conditional_se=math.hypot(ec,eh),predicted=predicted,
                                        residual=hot-cold-predicted))
    def write(name, obj):
        with (DEST/name).open("x") as out:
            json.dump(obj,out,indent=2,allow_nan=False)
            out.write("\n")
    write("flux.json",dict(plane_axes="w followed by the two unsummed axes in z,y,x,t order",
                          core_layers=CORE,configurations=records,potential=comparisons))
    write("sector_modes.json",modes)
    scalar_keys = [k for k in modes[0] if k not in ("v_density","u_density")]
    with (DEST/"sector_modes.csv").open("x") as out:
        table = csv.DictWriter(out,fieldnames=scalar_keys,extrasaction="ignore")
        table.writeheader()
        table.writerows(modes)
    print(f"{len(records)} configurations; {len(modes)} saved mode records; {len(comparisons)} potential contrasts")


if __name__ == "__main__":
    main()
