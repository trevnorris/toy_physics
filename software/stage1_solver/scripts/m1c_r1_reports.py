"""Assemble the revised reports from the archived text and the post-processing tables."""
import csv
import numpy as np
from m1c_common import DATA, ROOT, load
from m1c_report import pm

ARCHIVE=DATA/"round1_archive"
OUT=DATA/"round1_revision"
REPORTS=ROOT/"software/stage1_solver/reports"
URL="../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/"
REVIEW="[Verbatim Round 1 review](model_m_stage1c_opus_review_r1.md)"

def rows(name, folder=OUT):
    with (folder/name).open() as f:
        return list(csv.DictReader(f))

def table(headers, data):
    render=lambda row:"| "+" | ".join(map(str,row))+" |"
    return "\n"+"\n".join([render(headers),render(["---"]*len(headers)),*(render(r) for r in data)])+"\n\n"

def filelink(name, label):
    return "["+label+"]("+URL+"round1_revision/"+name+")"

def number(x):
    return "open" if x is None else f"{x:.3g}"

def cut(r):
    return f"R/a {'>' if r['strict'] else '≥'} {r['lower']:g}"

def write():
    fits=load(OUT/"static_models.json")
    def get(L,H,beta,lower,strict,shrink=.35):
        return next(r for r in fits if (r["L"],r["H"],r["beta"],r["lower"],r["strict"],r["shrink"])==(L,H,beta,lower,strict,shrink))
    def interval(r):
        return f"{number(r['mass'])} [{number(r['lo'])}, {number(r['hi'])}]"
    matches=[]
    for L in (12,16):
        for lower,strict in ((2,False),(3,True),(4,False)):
            slab=get(L,3,1.27,lower,strict);control=get(L,0,1.27,lower,strict)
            matches.append([L,cut(slab),slab["n"],f"{slab['delta']:+.1f}",f"{control['delta']:+.1f}",f"{slab['shape_r']:.4f}"])
    matched=table(["Lₛ/a","Distance cut, both ensembles","Vectors each","H/a=3 Δχ²","Homogeneous Δχ²","corr(G₃,G₄)"],matches)
    comparison="""[DERIVED] With the same distance cut and the same 0.35 covariance shrinkage, Δχ² = χ²₄ − χ²₃ distinguishes the H/a = 3 slab from the homogeneous β = 1.27 control most clearly on 8 × 16³ × 16. At R > 3a the two differences are +40.0 and −30.9. On 12 × 12³ × 16 they are +14.2 and −2.8, and the small control changes sign at R ≥ 4a. The short-cut control gives a much larger difference. At Lᵥ/a = 16, the first nonzero transverse momentum sets a length of about Lᵥ/(2π) ≈ 2.5a. Beyond it the periodic 4D kernel approaches the shape of the 3D kernel. Their unweighted Pearson shape correlation for R > 3a is 0.988–0.991."""
    cuts_note="""[DERIVED] The Yukawa parameter absorbs the short-distance crossover from the 4D interior to the long-distance slab response. At H/a = 2, βᵢₙ = 1.27, removing the R = 2a displacement brings zero into the nominal mass band on both volumes and at all three shrinkages. At βᵢₙ = 1.60 the apparent mass persists past the nominal H = 2a, then its band reaches zero for R ≥ 2.5a on Lₛ/a = 16 and R ≥ 3.5a on Lₛ/a = 12, again at all three shrinkages. At H/a = 3, βᵢₙ = 1.60 the strict cut also includes zero on both volumes. These data resolve cut dependence and support a finite-thickness crossover. A nonzero long-distance screening mass remains unestablished."""
    calibration="""[DERIVED] The covariance is estimated from a single blocked chain per preparation and regularized. A typical slab χ²/dof is about 0.04. All Δχ² comparisons and the nominal Δχ² = 3.84 mass bands below are conditional fit diagnostics. Their frequentist coverage has not been calibrated."""
    shortcuts=[]
    for H,b,lo,strict in ((2,1.27,2,False),(2,1.27,2,True),(2,1.60,2,True),(2,1.60,2.5,False),(2,1.60,3.5,False),(3,1.60,3,False),(3,1.60,3,True)):
        r=get(12,H,b,lo,strict);s=get(16,H,b,lo,strict)
        shortcuts.append([H,f"{b:.2f}",cut(r),interval(r),interval(s)])
    bandtable=table(["H/a","βᵢₙ","Distance cut","Lₛ/a=12 mγa [band]","Lₛ/a=16 mγa [band]"],shortcuts)
    pairs=[r for r in rows("same_wall.csv") if r["kind"]=="comp" and float(r["m"])<=-1.1]
    faces=rows("face_modes.csv")
    gated=rows("gated_chirality.csv")
    def face_set(h,vec):
        return [r for r in faces if r["kind"]=="comp" and r["H"]==str(h) and r["mode"]=="0" and r["vector"]==vec and float(r["m"])<=-1.1]
    s8=face_set(8,"v")
    large=[max(float(r[s]) for s in ("left","right")) for r in s8]
    small=[min(float(r[s]) for s in ("left","right")) for r in s8]
    main_pairs=[r for r in pairs if r["beta"]=="1.27"]
    def same(rr,vec="v"):
        return f"{sum(r[vec+'_same']=='True' for r in rr)}/{len(rr)}"
    identity=f"""[DERIVED] At H/a = 8 and mᵢₙ ≤ −1.1, all {len(s8)} compensated lowest modes occupy a single leaflet. The right singular vector v₀ carries {min(large):.2f}–{max(large):.2f} of its norm in the populated three-layer window. Across these same solves the opposite window ranges from {min(small):.1e} to {max(small):.1e} (median {np.median(small):.1e}). At mᵢₙ = −1.1, replicas 0, 2 and 3 occupy the left wall and replica 1 the right. Opposite chiralities occur across left-wall and right-wall replicas. At a given occupied wall, v₀ and u₀ have opposite chirality. The two peaks in the former ensemble-average plot had different replica origins.

[DERIVED] Comparing the three-layer probabilities of v₁ and v₀ assigns their dominant wall to the same side in {same(main_pairs)} deep-mass pairs across the three primary widths at βᵢₙ = 1.27, and {same(pairs)} when the βᵢₙ = 1.60 control is included. This supports a single-wall Weyl spin doublet for the majority of pairs. The assignment has exceptions. The ratio σ₁/σ₀ alone cannot identify an excited KK state or the opposite leaflet."""
    chir=[r for r in gated if r["H"]=="8" and r["m"]=="-1.1" and r["mode"]=="0" and r["kind"]=="comp"]
    def gated_value(vec,side):
        row=next(r for r in chir if (r["vector"],r["side"])==(vec,side))
        return f"{float(row['mean']):+.3f} (n={row['n']})"
    identity+="\n\n[DERIVED] At −1.1 the occupied left/right window means of γw are "+gated_value("v","left")+" and "+gated_value("v","right")+" for v₀, and "+gated_value("u","left")+" and "+gated_value("u","right")+" for u₀. Each mean excludes windows with probability below 0.05. The compensated 8⁵ calibration placed the two gap minima near −0.28 and −2.16 at β = 1.27."
    hols=rows("holonomy_summary.csv")
    def holo(b,h,m,k):
        return next(r for r in hols if r["profile"]==r["gauge"]==k and float(r["beta"])==b and int(r["H"])==h and float(r["m"])==m)
    holnote="""[DERIVED] The core twist averages W > 1/2 and excludes w = ±H/2. The localized modes therefore sample a residual wrapping phase. At mᵢₙ = −1.5 and βᵢₙ = 1.27, the mode-weighted momentum floor rises from 0.023 to 0.031 to 0.044 across H/a = 4, 6, 8. The corresponding σ₀ means rise from 0.015 to 0.021 to 0.036. Across all 16 backgrounds, Pearson r at this mass is 0.909 after the core twist and 0.995 on raw links. The deep-mass gap chiefly measures leaflet holonomy. Intrinsic tunneling remains open until a leaflet-local twist or a boundary-twist scan is tested with at least four to six modes. The broader mode at −0.7 has compensated r = 0.078. The holonomy explanation at deep mass does not transfer to that branch."""
    flavors=rows("saved_flavor_intervals.csv")
    def weak_n(b,u,cutoff):
        return next(r["N_min"] for r in flavors if r["candidate"].startswith("B_") and float(r["loop"])==1e-6 and
                    float(r["bare"])==b and float(r["u"])==u and int(r["cutoff"])==cutoff)
    btable=table(["βbare","Nmin at Λℓ₀=5, u=0.1 / 0.2","Nmin at Λℓ₀=10, u=0.1 / 0.2"],
                 [[f"{b:.2f}",*[weak_n(b,.1,c)+" / "+weak_n(b,.2,c) for c in (5,10)]] for b in (0,.3,.45,.6)])
    weak="""[DERIVED] At the matching anchor gθ = 10⁻³, Λℓ₀ = 5, Candidate B has no positive-A₀ interval. At gθ = 10⁻⁶ it is feasible at both cutoffs. The table reads the smallest admissible integer directly from the saved response rows at β𝚌 = 0.747. The values above N = 512 use the original affine extrapolation. At Λℓ₀ = 5, Candidate A retains the same integer minima at both loop couplings for the three nonzero bare couplings. At βbare = 0, weakening the loop coupling opens A’s interval at N = 514 or 513 for u = 0.1 or 0.2."""
    review=f"Round 1 verdict **REVISE**. This revision awaits independent Round 2 review. {REVIEW}"
    old=(ARCHIVE/"model_m_stage1c.md").read_text()
    anchor=old.split("**[DERIVED] M1c.3")[1].split("[DERIVED] At zero bare")[0]
    main=old.split("**[DERIVED] M1c.1")[0]+review+"\n\n## M1c.1 · Static response at matched distances\n\n"
    main+=comparison+"\n"+matched+calibration+"\n\n"+cuts_note+"\n\n[DERIVED] Mass bands below use shrinkage 0.35.\n"+bandtable
    main+="[DERIVED] On 12⁴ × 16, fitting the 3D template at R ≥ max(2a,H) gives slopes of inverse coupling per lattice width of 0.786 ± 0.084 and 1.18 ± 0.11 at βᵢₙ = 1.27 and 1.60. H/a = 4 and 6 give weaker shape discrimination. The H/a = 3 result also survives increasing Lᵥ/a to 24. The exterior slope at the midpoint is about 1.50 ± 0.02 from R/a = 2 to 3. This checks the confining bulk far from the wall.\n\n"
    main+="## M1c.2 · Localized chiral modes and the gap\n\n"+identity+"\n\n"+holnote+"\n\n"
    main+="## M1c.3 · Flavor thresholds\n\n[DERIVED] "+anchor.split("** At ",1)[1].replace("Λℓ₀ = 5","At Λℓ₀ = 5",1)+weak+"\n"+btable
    main+="[Methods and measurement tables](model_m_stage1c_methods.md) · [Figure](../figures/model_m_stage1c.png) · [Manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1c.json)\n"
    (REPORTS/"model_m_stage1c.md").write_text(main)
    old=(ARCHIVE/"model_m_stage1c_methods.md").read_text().split("## Reading the figure and seal")[0]
    old=old.replace("# Model M · Stage M1c methods and measurements","# Model M · Stage M1c methods and measurements\n\n"+review)
    old=old.replace("The reported homogeneous comparison uses R≥2a.","The original homogeneous reference at R ≥ 2a is retained alongside the matched-cut analysis below.")
    old=old.replace("|[DERIVED] geometry | H | βin | start | R vectors", "[DERIVED] Original all-geometry fit table. Every row uses R ≥ max(2a,H) at shrinkage 0.35. For homogeneous rows H = 0 and the cut is R ≥ 2a. The last column gives a conditional Δχ² = 3.84 band.\n\n|[DERIVED] geometry | H | βin | start | R vectors")
    old=old.replace("|[DERIVED] geometry | βin | H | 1/g₄²", "[DERIVED] The distance cut for every fitted inverse coupling below is R ≥ max(2a,H), with shrinkage 0.35.\n\n|[DERIVED] geometry | βin | H | 1/g₄²")
    old=old.replace("|[DERIVED] geometry | H | βin | Q flag","[DERIVED] The string increment in this table uses R/a = 2 → 3 at the exterior midpoint. The plaquettes are local.\n\n|[DERIVED] geometry | H | βin | Q flag")
    old=old.replace("[DERIVED] pᵥ and pᵤ","[DERIVED] The immutable Round 1 CSVs retain their original ungated chirality columns. The revision uses only the occupied-face values tabulated below. pᵥ and pᵤ")
    static="## Matched cuts, covariance and crossover\n\n"+calibration+"\n\n"+comparison+"\n"+matched
    static+="[DERIVED] Exact χ², coefficient, mass, blocks, nominal intervals and leave-one-vector-out refits for every model at shrinkages 0.15, 0.35 and 0.65 are retained. Identical R ≥ 2a and R ≥ max(2a,H) masks at H/a = 2 appear once. On the smaller homogeneous control at R ≥ 4a the saved-history refit gives +2.0 for Δχ² at shrinkage 0.35. The reviewer quoted +2.6. Both give the same weak reversal. "+filelink("static_models.json","Full fit records")+" · "+filelink("cut_sensitivity.csv","Cut, shrinkage and omission table")+"\n\n"+cuts_note+"\n"
    data=[]
    for H,b,lo,strict in [(2,1.27,2,False),(2,1.27,2,True),(2,1.60,2,False),(2,1.60,2,True),(2,1.60,2.5,False),(2,1.60,3.5,False),(3,1.60,2,False),(3,1.60,3,False),(3,1.60,3,True)]:
        for L in (12,16):
            rs=[get(L,H,b,lo,strict,s) for s in (.15,.35,.65)]
            data.append([L,H,b,cut(rs[1]),*[interval(r) for r in rs],f"{number(rs[1]['loo_min'])}–{number(rs[1]['loo_max'])}"])
    static+=table(["Lₛ/a","H/a","βᵢₙ","Distance cut","mγa [band], 0.15","0.35","0.65","LOO mγa, 0.35"],data)
    static+="[DERIVED] On Lₛ/a = 12 at H/a = 2, βᵢₙ = 1.27, the R ≥ 2a band reaches zero at shrinkage 0.65. At 0.35 the leave-one-distance-out mass spans 0–0.219. On the larger lattice at H/a = 3, βᵢₙ = 1.60, removing R = 3a changes the 0.35 fit from 0.179 [0.051, 0.257] to 0.152 [0, 0.251]. The homogeneous Coulomb control itself gives an apparent 3D Yukawa mass around 0.6 at R ≥ 2a. The stronger interior coupling gives a larger apparent mass despite its greater plaquette order. At H/a = 2 the apparent mass also increases on the longer temporal lattice, although the spatial extent changes at the same time. These comparisons favor template mismatch at short distances.\n\n"
    def effective(beta):
        z=np.arcsinh(3*np.sqrt((beta-.45)/(.747-.45)-1))
        return 2*16/np.pi*np.arctan(np.tan(np.pi/16)*z/np.arcsinh(3))
    static+=f"[DERIVED] With the input profile and the M1b central β𝚌, the width where β(w) exceeds 0.747 at nominal H/a = 2 is {effective(1.27):.2f}a at βᵢₙ = 1.27 and {effective(1.6):.2f}a at 1.60. This geometric estimate is only a proxy for a deconfined width.\n\n"
    slopes=rows("thickness_sensitivity.csv")
    def span(beta,var,omit,primary=False):
        vals=[float(r["slope"]) for r in slopes if float(r["beta"])==beta and r["variable"]==var and bool(int(r["omitted_H"]))==omit and (not primary or (r["cut"]=="RH" and float(r["shrink"])==.35))]
        return f"{min(vals):.2f}–{max(vals):.2f}"
    static+="[DERIVED] Four-width slope ranges cover R ≥ 2a, R ≥ max(2a,H) and R > H, and all three shrinkages. The omitted-width range uses R ≥ max(2a,H), shrinkage 0.35. "+filelink("thickness_sensitivity.csv","Width omissions and slopes")+"\n"
    static+=table(["βᵢₙ","Slope vs H, all cuts","Slope vs integrated excess, all cuts","Slope vs H, omit one width"],[[b,span(b,"H",False),span(b,"excess",False),span(b,"H",True,True)] for b in (1.27,1.6)])
    static+="[DERIVED] Restricting the four-width fits to R ≥ max(2a,H) and R > H gives slopes against width of 0.72–0.80 at βᵢₙ = 1.27 and 1.03–1.19 at 1.60 across the three shrinkages. Including R ≥ 2a regardless of H brings shorter separations into the thicker-slab fits and materially lowers the slopes.\n\n"
    static+="[DERIVED] The integrated excess has a geometric slope near βᵢₙ−βₒᵤₜ. This accounts for part of the near-unit slope against excess stiffness. At βᵢₙ = 1.60 the inverse 3D coupling tends to rise as short separations are removed. At βₒᵤₜ = 0.45 the leading character-expansion exterior slope −ln[I₁(β)/I₀(β)] is 1.516, close to the midpoint R/a=2→3 measurement near 1.50. It probes bulk confinement at the midpoint only.\n\n"
    static+="[DERIVED] Both CAS engines use the same zero-mode convention. The multiplier and plaquette cancellations are algebraic consistency checks. The independent numerical evidence is the saved site-space Poisson residual below 10⁻¹³ and agreement of the two Green-function tables to 2.8 × 10⁻¹⁷ (3D) and 1.4 × 10⁻¹⁷ (4D).\n\n"
    old=old.replace("## Wilson masses and chiral profiles",static+"## Wilson masses and chiral profiles")
    start=old.index("|[DERIVED] β | H | mᵢₙ");end=old.index("## Matter-flavor lookup",start)
    ferm="### Individual modes and occupied-face chirality\n\n"+identity+"\n\n"
    ferm+="[4+1D SUBSTRATE INPUT] For this diagnostic, a populated face has probability ≥ 0.05 in its three-layer window. [DERIVED] For each singular vector and each snapshot, sum its saved chirality density over that window and divide by its probability only if it passes the gate. Conditional means weight occupied replicas equally. A lone observation supplies a value and count, with no ensemble standard error. The same-wall classification compares the larger of the left and right window weights for each vector. It can also be evaluated when both faces are populated. "+filelink("face_modes.csv","Both face weights and gated chiralities, modes 0 and 1")+" · "+filelink("same_wall.csv","Per-snapshot wall assignments")+" · "+filelink("gated_chirality.csv","Occupied-face counts, means and errors")+"\n"
    enum=[]
    for b,h in [(1.27,4),(1.27,6),(1.27,8),(1.60,6)]:
        subset=[r for r in pairs if float(r["beta"])==b and int(r["H"])==h]
        enum.append([b,h,len(subset),*[sum(r[key]=="True" for r in subset) for key in ("v_single","u_single","v_same","u_same")]])
    ferm+=table(["βᵢₙ","H/a","Deep pairs","Only one gate passes, v₀","Only one gate passes, u₀","v₀/v₁ same side","u₀/u₁ same side"],enum)
    ferm+="[DERIVED] This table covers all four masses mᵢₙ ≤ −1.1. The review cited 43/48 same-wall pairs. With the explicit three-layer v-weight criterion and primary βᵢₙ = 1.27 selection above we obtain "+same(main_pairs)+". Counting the additional coupling has a different denominator. Window occupations provide spatial evidence for the spin-doublet interpretation, without a direct spin measurement.\n\n"
    summary=rows("wall_summary.csv",DATA)
    values=[]
    for r in summary:
        cells=[]
        for s in ("left","right"):
            entry=next(g for g in gated if all(g[k]==r[k] for k in ("H","beta","m")) and g["kind"]=="comp" and g["mode"]=="0" and g["vector"]=="v" and g["side"]==s)
            cells.append(f"{float(entry['mean']):+.3f} ({entry['n']})" if entry["mean"] else "— (0)")
        values.append([r["beta"],r["H"],r["m"],*[pm(r[k],r[k+"_se"]) for k in ("comp0","comp1","raw0","MF_min")],*cells])
    ferm+=table(["βᵢₙ","H/a","mᵢₙ","σ₀ comp","σ₁ comp","σ₀ raw","MF minimum","v₀ γw left (n)","v₀ γw right (n)"],values)
    ferm+="### Mode-weighted leaflet holonomy\n\n[DERIVED] For each saved snapshot, Pμ(w) is the complex average of its full wrapping loops on layer w. The saved core twist changes it by exp(−iLμθ̄μ). The instrument checks the compensated core phase and forms φμ = arg[Σw pᵥ₀(w) Pμ(w)]. The free Weyl dispersion then gives |p_leaflet| = [Σμ sin²(φμ/Lμ)]¹ᐟ². We weight the raw and compensated loops with the corresponding normalized right singular profile before taking the argument. Per-snapshot tables also supply both cross-weightings. Pearson coefficients use independent snapshots at fixed mass. The same backgrounds recur at different masses. "+filelink("layer_holonomy.csv","Complex layer loops")+" · "+filelink("leaflet_momenta.csv","Individual phases, floors and gap ratios")+" · "+filelink("holonomy_summary.csv","Correlations and ratios by mass, coupling and width")+"\n\n"+holnote+"\n"
    holtable=[]
    for m in (-1.8,-1.5,-1.3,-1.1,-.9,-.7,-.5):
        rc=holo(0,0,m,"comp");rr=holo(0,0,m,"raw")
        holtable.append([m,rc["n"],*[f"{float(x):.3f}" for x in (rc["r"],rr["r"],rc["mean_ratio"],rr["mean_ratio"])]])
    ferm+=table(["mᵢₙ","Snapshots","r comp","r raw","Mean σ₀/|p| comp".replace("|p|","p_abs"),"Mean σ₀/p_abs raw"],holtable)
    ferm+=table(["βᵢₙ","H/a","mᵢₙ","Comp floor","Comp σ₀","Mean σ₀/p_abs comp","Mean σ₀/p_abs raw"],
                [[1.27,h,-1.5,*[f"{float(holo(1.27,h,-1.5,kind)[key]):.4f}" for kind,key in (("comp","mean_floor"),("comp","mean_sigma"),("comp","mean_ratio"),("raw","mean_ratio"))]] for h in (4,6,8)])
    levels=rows("levels.csv",DATA)
    rel_res=max(float(r["residual"])/float(r["sigma"]) for r in levels)
    adj=max(float(r["adjoint"]) for r in levels)
    ferm+=f"[DERIVED] At −0.7 the finite-width exponential has fitted ξw/a ≈ 1.6. At deeper masses the core-compensated plateau tracks the local holonomy, which the smooth real-link mean field omits. The correlation leaves room for disorder corrections and finite-volume effects. Across all saved wall solves the largest relative left residual is {rel_res:.1e} and the largest randomized adjoint discrepancy is {adj:.1e}.\n\n"
    old=old[:start]+ferm+old[end:]
    old+="\n"+weak+"\n"+btable+filelink("saved_flavor_intervals.csv","Saved integer witnesses by coupling and cutoff")+"\n\n"
    old+="## Figure and preservation\n\n[DERIVED] A and B use the identical R > 3a fit on 8 × 16³ × 16. The plotted lines follow (x,0,0), (8,y,0), then (8,8,z). In A, the mean data-minus-G₃ residual is +2.12 × 10⁻⁴ (0.61 marginal standard errors), +2.36 × 10⁻⁴ on the plotted path and +2.09 × 10⁻⁴ off it. The median unshrunk inter-separation correlation is 0.950. The shared offset is inexpensive in the correlated fit. C uses R ≥ max(2a,H). E identifies the dominant-wall pairing in its primary sample. G gives each replica a separate axis with the same probability scale, and H shows only individually occupied faces. The small horizontal offsets in H distinguish replica points at the same mass.\n\n"
    old+="The round1_archive directory holds byte copies of the original reports, figure, manifest and detached checksums. The revised inventory records their original paths, the immutable Round 1 review and the verification of the prior M1b inventory. The detached checksum file covers the publication guard’s terminal records. [Revised manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1c.json) · [Archived Round 1 inventory]("+URL+"round1_archive/model_m_stage1c.json)\n"
    (REPORTS/"model_m_stage1c_methods.md").write_text(old)
if __name__=="__main__":write()
