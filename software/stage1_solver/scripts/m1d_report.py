"""Render the figure, findings and methods tables from M1d measurement payloads."""
import csv
import json
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from m1d_wall import OUT, ROOT

REPORT=ROOT/"software/stage1_solver/reports"
DATA="../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/"
MARK="<!-- M1D SAVED TABLES -->"


def data(name):
    with (OUT/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def nums(rows,key):
    return np.array([float(r[key]) for r in rows])


def subset(rows,**criteria):
    return [r for r in rows if all(r[k]==str(v) for k,v in criteria.items())]


def f(value):
    try:
        return f"{float(value):.7g}"
    except (ValueError,TypeError):
        return str(value)


def table(head,rows):
    return "\n".join(["| "+" | ".join(head)+" |","|"+"---|"*len(head)]+
                     ["| "+" | ".join(map(f,row))+" |" for row in rows])


def link(name):
    return f"[{name}]({DATA}{name})"


def figure(wall,cone,paired,species):
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.titlelocation":"left","axes.titleweight":"bold","svg.fonttype":"none"})
    fig,axs=plt.subplots(2,2,figsize=(11.3,7.9),layout="constrained")
    teal="#00796b"; blue="#295792"; red="#aa4935"
    ax=axs[0,0]
    eps=nums(wall,"epsilon")
    ax.loglog(eps,nums(wall,"m_lH"),"o-",color=teal,label="Radion range")
    ax.loglog(eps,nums(wall,"H0"),"s-",color=blue,label="Half-window width")
    ax.loglog(eps,nums(wall,"H_pi_over_2"),"--",color=red,label="M1.1 face width")
    ax.set(xlabel="Effective bias ε",ylabel="Length in units of ℓ₀",title="A   Range and wall thickness")
    ax.legend(frameon=False)
    ax=axs[0,1]
    centers=[(4,1.27),(6,1.27),(8,1.27),(6,1.6)]
    vel=data("velocities")
    for offset,method,label,mark,col in ((0,"MF","Smooth MF","D",teal),
               (-.13,"lowest","Lowest level","o",blue),(.13,"two_level","Two levels","s",red)):
        means=[];ses=[]
        for h,b in centers:
            if method=="MF":
                sample=nums([r for r in cone if f"H{h}-b{round(100*b)}-" in r["preparation"]],"velocity")
            else:
                block=subset(vel,H=h,beta=b,method=method)
                sample=np.array([nums(subset(block,rep=i),"v").mean() for i in range(4)])
            means.append(np.mean(sample));ses.append(np.std(sample,ddof=1)/2)
        ax.errorbar(np.arange(4)+offset,means,yerr=ses,fmt=mark,color=col,label=label,capsize=3)
    ax.axhline(1,color="0.5",linewidth=1,linestyle=":")
    ax.set_xticks(range(4),["4 / 1.27","6 / 1.27","8 / 1.27","6 / 1.60"])
    ax.set(xlabel="H/a  /  interior β",ylabel="Finite-step singular curvature speed",title="B   Mean field and quenched probes")
    ax.legend(frameon=False,ncol=1,loc="lower right",fontsize=9)
    ax=axs[1,0]
    for offset,side,method,mark,col in ((-.18,"left","lowest","o",blue),(-.06,"right","lowest","s",blue),
                            (.06,"left","two_level","o",red),(.18,"right","two_level","s",red)):
        rows=subset(paired,H=8,side=side,method=method)
        ax.errorbar(np.arange(3)+offset,nums(rows,"mean"),yerr=nums(rows,"se"),fmt=mark,color=col,
                    mfc=col if side=="left" else "white",capsize=3,label=f"{side}, {method.replace('_',' ')}")
    ax.axhline(1,linestyle=":",color="0.4")
    ax.set_xticks(range(3),list("xyz"))
    ax.set(xlabel="Spatial direction",ylabel="Paired spatial / temporal ratio",title="C   Within-field anisotropy at H/a = 8")
    ax.legend(frameon=False,ncol=2,fontsize=8,loc="lower left")
    ax=axs[1,1]
    for field,label,mark,col in (("singular_value_slope","Fermion singular value","o",blue),
            ("fermion_transfer_comparator","Fermion transfer","s",red),("Hamiltonian_photon","Hamiltonian photon / branon","^",teal),
            ("Euclidean_photon","Euclidean photon / branon","D","#735696")):
        rows=sorted(subset(species,preparation=field,L=8),key=lambda r:float(r["p"]))
        ax.plot(nums(rows,"p")**2,nums(rows,"finite_phase_slope"),marker=mark,color=col,label=label)
    ax.set(xlabel="Squared lattice momentum (ap)²",ylabel="Finite phase slope",title="D   Species dispersion at fixed spacing")
    ax.legend(frameon=False,fontsize=8)
    for ax in axs.flat:
        ax.grid(True,alpha=.13)
    fig.savefig(REPORT/"figures/model_m_stage1d.png",dpi=170)
    plt.close(fig)


def main():
    options=argparse.ArgumentParser(description=__doc__)
    options.add_argument("--text-only",action="store_true",help="Update tables after independent wall quadrature")
    args=options.parse_args()
    w,cone,pair,species,vel,prod = [data(k) for k in
        ("wall","cone","paired_inference","species","velocities","production_stencil")]
    free=subset(cone,preparation="free")
    mf8=[r for r in cone if "H8-b127-" in r["preparation"]]
    mfmean=nums(mf8,"velocity").mean()
    wlf=json.loads((OUT/"response_wolfram.json").read_text())
    wl=json.loads((OUT/"wolfram.json").read_text())
    if wlf["kernelMessages"] or wl["kernelMessages"]:
        raise RuntimeError("unaccepted kernel output")
    ncas=len(wlf["identities"])+len(wl["identities"])
    eig=wlf["partner_shooting"]
    geometry=data("wall_quadrature")
    sc=json.loads((OUT/"scales.json").read_text())
    vr=nums(free,"velocity")
    bps=data("endpoint_tension")[1]
    mono=data("monopoles")
    selected=[r for r in mono if int(r["Lw"])==(24 if r["H"]=="8" else 16)]
    def rng(x,key):
        v=nums(x,key)
        return f"{v.min():.5f}–{v.max():.5f}"
    original=ROOT/"_scratch/s11c/model_m_stage1d/response_wolfram/stdout"
    if original.exists():
        historical=sum("::" in line for line in original.read_text().splitlines())
    else:
        historical=json.loads((OUT.parent/"model_m_stage1d.json").read_text())["checks"]["historical_wolfram_messages"]
    note=(f"The accepted Wolfram outputs contain zero kernel messages. The earlier high-precision shooting run emitted "
          f"{historical} messages and exited unsuccessfully. The historical zero-message gate failed. "
          "The corrected solver uses exact rational trial values at the inner integration boundary. "
          "An initial BVP seed exceeded the mesh budget, and an initial SymPy expression needed factoring before substitution. "
          "The successful outputs replace those attempts. Independent blind review is pending.")
    findings=f"""# Model M M1d · Findings

**The flat Wilson kinetic term has a unit sine cone.** Direct application of the pinned four-spin stencil gives a maximum matrix-identity error of {nums(prod,'max_operator_error').max():.2g}. At δ=0.05 the six mass-subtracted free curvatures span {vr.min():.9f}–{vr.max():.9f}. The Wilson mass block accounts for the finite-step departure from unity. At H/a=8 the zero-mode weighted link is {nums(mf8,'weighted_link').mean():.8f}, and the full smooth stencil gives **{mfmean:.8f}**. All {len(pair)} paired spatial/temporal tests have Holm-adjusted p={nums(pair,'p_Holm').min():g}. Four replicas per preparation leave appreciable uncertainty on anisotropy. These Euclidean data do not determine a common interacting pole speed.

| Sector | Result |
|---|---|
| Exterior and shedding | The resting exterior has cₛ=c and a quadratic phase portal. A massive radion can decay to two bulk phonons. At ε=0.5 the calculated Γ/mᵦ is {float(subset(w,epsilon="0.5")[0]['width_coefficient']):.7g} (g/v²)² m³/Kθ. Two-phonon exchange gives potential r⁻⁹ and force r⁻¹⁰. Rolling backgrounds give cₛ²/c²=5/7 or 1/2 at the two M1.1 anchors, zero static single-phonon exchange, and a moving-source channel. |
| Charge | A periodically returning same-position tube has zero 4D charge. A localized first-brane charge needs a distinct flux termination. At ε={float(bps['epsilon']):g} and g₄²q²=4πα, the BPS value of Kθma⁴ is {float(bps['BPS_Ktheta_m_a4']):.6g}. An elementary fixed-side scalar force survives in neutral matter. The electrostatic BI core plus J/R expands without a growing energy. |
| Wall and compact gauge sector | At ε={float(w[0]['epsilon']):g}, mH₀={float(geometry[0]['mH0']):.8f}, the M1.1 face width is {float(geometry[0]['mH_pi_2']):.8f}, and mᵦ/m={eig[0]['mass']:.10g}. The smallest stipulated monopole line cost is {min(nums(selected,'prescribed_cost')):.6f} against ln7={sc['entropy']:.6f}. This screens straight crossing defects under the stated estimate. |
| Gravity | Scalar PV with zero shift gives α₁=−8 and α₂=−1. A single flat-space embedding coordinate and a smooth elastic displacement supply no linear TT carrier. Paper 6A supplies a conditional Einstein reference. A dynamical metric and universal mouth free fall remain open in Model M. |

![Four panels showing wall lengths, curvature speeds, paired ratios and species slopes](figures/model_m_stage1d.png)

**Audit disposition.** Two independent CAS implementations check {ncas} named identities. {note}

**Baseline.** Master at b45e46fa42423397458929b939d3ab4136ee9a15, immediately above a7e87f8c927fe886a09e7563422e97d81692ddbe. The measurements reuse the archived fields' reduced data. [Methods and tables](model_m_stage1d_methods.md) · [Sealed inventory](../../../research/pde_ledger_v3/_measurements/model_m_stage1d.json)
"""
    (REPORT/"model_m_stage1d.md").write_text(findings)
    methods=REPORT/"model_m_stage1d_methods.md"
    body=methods.read_text().split(MARK)[0]+MARK+"\n"
    parts=[]
    def section(title,explanation,head,rows,files):
        parts.extend(["## "+title,explanation,table(head,rows)," · ".join(map(link,files))])
    section("Continuum spectrum and portal width",
        "Independent 60-digit quadrature integrates the centered zero-stress BVP to each level, checking nine interior coordinates per bias against the exact profile. The two face widths use this quadrature. Peak gives the energy-density separation. Mass and range use high-precision partner shooting. Inertia and decay use direct collocation. B is Γ/mᵦ divided by (g/v²)²m³/Kθ.",
        ["ε","mH₀","mHπ/2","mHpeak","mᵦ/m","mℓH","ℓH/H₀","B"],
        [[r["epsilon"],geom["mH0"],geom["mH_pi_2"],r["energy_peak_separation"],d["mass"],1/d["mass"],1/(d["mass"]*float(geom["mH0"])),r["width_coefficient"]] for r,d,geom in zip(w,eig,geometry,strict=True)],
        ["wall.csv","wall_quadrature.csv","response_wolfram.json"])
    pn=data("pinning")
    section("Width-coordinate inertia, restoring force and lattice lift",
        "T uses units Kθm, K uses Kθm³. Two M1.1 columns use θb=π/2. The final two columns are estimates of mPN/m. The static half-window values and direct refinement errors are in the linked table.",
        ["ε","Tmode","Kmode","Tπ/2","Kπ/2","ω₀²/m²","mPN (ma=.2)","mPN (ma=.5)"],
        [[r["epsilon"],r["T_mode"],r["K_mode"],r["T_M11_face"],r["K_M11_face"],r["translation_eigenvalue"],
          *[p["PN_mass_over_m"] for p in subset(pn,epsilon=r["epsilon"])]] for r in w],["wall.csv","pinning.csv"])
    bi=data("BI_equilibria")
    section("Core and tension anchors",
        f"The point BI integral is {sc['BI_integral']:.13g} in units 4πTBI r₀³. Here J/(E₀r₀)=bₙr₀ⁿ/E₀=1 and E₀=4πTBI r₀³. The curvature units are E₀/r₀². The electron KK comparison gives {sc['electron_ratio']:.6g}. The published inverse-α values used here differ by a fractional {sc['alpha_comparison_fraction']:.3g} with quadrature uncertainty {sc['alpha_comparison_se']:.3g}.",
        ["Growing term","R*/r₀","E*/E₀","E″r₀²/E₀"],[[r[k] for k in ("term","R_over_r0","E_over_E0","curvature")] for r in bi],
        ["BI_equilibria.csv","endpoint_tension.csv","scales.json"])
    section("Endpoint side tests and UV pressure",
        "τₛa²=1.50, g₄²q²=4πα. S1 uses the transverse α mismatch tolerance 10⁻¹⁰ and S2 uses Rα≤10⁻³⁸. The final two columns give the absolute UV contrast divided by 2εV₀, multiplied by Kθma⁴, at ma=1/5.",
        ["ε","BPS Kθma⁴","S1 minimum","S2 minimum","complex scalar","Wilson Dirac"],
        [[r["epsilon"],r["BPS_Ktheta_m_a4"],r["S1_min_Ktheta_m_a4"],r["S2_min_Ktheta_m_a4"],
          *[s["ratio_times_Ktheta_m_a4"] for s in subset(data("UV_bag"),epsilon=r["epsilon"],ma=.2) if s["species"]!="unit_UV_contrast"]]
         for r in subset(data("endpoint_tension"),normalization="unit_electron_charge")],["endpoint_tension.csv","UV_bag.csv"])
    bounds=subset(data("radion_bounds"),epsilon="1e-06")
    section("Radion anchors and torsion balance",
        f"At ε=10⁻⁶ with the stated mass preparations a∂H ln I={sc['a_dlog_inverse_g2_dH']:.7f} and a∂H ln m_overlap={sc['MF_gap_log_slope']:.7f}. The last column uses the published |α| curve. The table covers all three physical cutoffs; the payload repeats the comparison across the full bias grid. The α=1 mass coefficients for 50 and 38.6 μm are {sc['mass_reference_50um_eV']:.6g} and {sc['mass_limit_38_6um_eV']:.6g} eV.",
        ["a⁻¹ (GeV)","Mass preparation","αAB","Predicted range (μm)","λmax (μm)"],
        [[r["cutoff_GeV"],r["preparation"],r["alpha"],r["range_um"],r["bound_relation"]+" "+f(r["lambda_limit_um"])] for r in bounds],
        ["radion_bounds.csv","torsion_curve.csv"])
    section("Coherent cross-slab loop",
        f"The imposed coefficient is {sc['cV']:.9f} from G₄(0)={sc['G4']:.10f}, with entropy {sc['entropy']:.9f}. These are native static extents where available, with the 24-layer H/a=8 probe profile. The final column uses the standard single-loop normalization after first-character matching.",
        ["βin","H/a","Lw/a","Σβ","Σ excess","cV × excess","cV × mapped excess","unit-loop cost"],
        [[r[k] for k in ("beta","H","Lw","sum_beta","excess","prescribed_cost","mapped_cost","standard_unit_loop_cost")] for r in selected],
        ["monopoles.csv"])
    section("Free Wilson fibre",
        f"The C++ test compiles a small Fourier-fibre adapter for the pinned DW::apply. It checks the full 96×96 matrix for oblique momenta as well as axial displacements about θ*=0, 0.08 and 0.31. The largest full-spectrum difference from the spin-reduced symbol is {nums(prod,'max_SVD_error').max():.3g}.",
        ["H/a","mout","σ₀(0)","v(.05)","Δλ₀/sin²δ","operator residual"],
        [[r[k] for k in ("H","m_out","gap","velocity","Y_shift","max_free_identity")] for r in free],
        ["production_stencil.csv","cone.csv","wolfram.json"])
    groups=[(4,1.27),(6,1.27),(8,1.27),(6,1.6)]
    means=[]
    for h,beta in groups:
        links=[r for r in cone if f"H{h}-b{round(100*beta)}-" in r["preparation"]]
        row=[h,beta,*[nums(links,k).mean() for k in ("weighted_link","commuting_remainder","commutator_delta_v2","velocity")]]
        for method in ("lowest","two_level"):
            row.append(nums(subset(vel,H=h,beta=beta,method=method),"v_over_mf").mean())
        means.append(row)
    section("Tadpole link, exact corrections and quenched normalization",
        "Each group has four fields. The δ columns correct v². The two right columns average the same-snapshot v/vMF over replicas, walls and axes. Paired means do not provide independent directions.",
        ["H/a","βin","⟨u⟩","δ commuting","δ commutator","vMF","lowest/MF","two-level/MF"],means,["cone.csv","velocities.csv"])
    summary=[]
    for h,beta in groups:
        for side in ("left","right"):
            for method in ("lowest","two_level"):
                block=subset(pair,H=h,beta=beta,side=side,method=method)
                summary.append([h,beta,side,method,*[f"{float(r['mean']):.5f} ± {float(r['se']):.5f}" for r in block],
                                min(nums(block,"p_Holm"))])
    section("Paired directional ratios",
       f"There are {len(data('paired_ratios'))} per-snapshot ratios. Each cell gives the across-field mean ± paired replica SE. Minimum unadjusted p={nums(pair,'p_raw').min():.7f}; adjusted values use the whole family.",
       ["H/a","βin","Face","Estimator","x/t","y/t","z/t","min Holm p"],summary,
       ["paired_ratios.csv","paired_inference.csv","velocities.csv"])
    anis=data("anisotropy_limits")
    classrows=[]
    for r in free:
        hit=subset(anis,preparation="free",H=r["H"],m_out=r["m_out"])[0]
        classrows.append(["Free",r["H"],r["m_out"],hit["C_squared"],hit["C_speed"]])
    for h,beta in groups:
        rr=[r for r in anis if f"H{h}-b{round(100*beta)}-" in r["preparation"]]
        classrows.append([f"MF β={beta}",h,.3,nums(rr,"C_squared").mean(),nums(rr,"C_speed").mean()])
    section("SO(4) coefficients",
        "Two-point extrapolation in p² uses 0.0125 and 0.025. The finite-probe payload gives both singular values at all five requested common momenta and 2π/L for each size.",
        ["Preparation","H/a","mout","C_squared","C_speed"],classrows,["anisotropy_limits.csv","anisotropy.csv"])
    speciesrows=[]
    for name in dict.fromkeys(r["preparation"] for r in species):
        sample=subset(species,preparation=name)
        row=[name,sample[0]["c"],sample[0]["A"]]
        for L in (8,12,16,24,32,64):
            row.append(next(r["finite_phase_slope"] for r in sample if r["L"]==str(L) and abs(float(r["p"])-2*np.pi/L)<1e-12))
        speciesrows.append(row)
    section("Ideal species intercepts and finite-size slopes",
        "Columns labelled by L use p=2π/L. A multiplies p² in the phase slope. DSG entries show the unpinned linearized branch.",["Observable","cᵢ","Aᵢ","8","12","16","24","32","64"],speciesrows,["species.csv"])
    parts.extend(["## Verification and review",note,
      "The ledger pairs independent kernel identities by name. Algebraic checks support the indicated equations. Topology, experimental comparisons, spin classification and no-go theorem hypotheses are argued in the text. No message suppression was used. "
      +" · ".join(link(k) for k in ("sympy.json","wolfram.json","response_sympy.json","response_wolfram.json"))])
    methods.write_text(body+"\n"+"\n\n".join(parts)+"\n")
    if not args.text_only:
        figure(w,cone,pair,species)


if __name__=="__main__":
    main()
