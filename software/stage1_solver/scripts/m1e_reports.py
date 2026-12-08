"""Generate the executive findings and numerical methods from the saved payloads."""
import csv
import json
from collections import Counter
from math import sqrt
from m1e_response import ROOT,OUT
from m1e_comparisons import csvrows
from m1e_summary import match,pick,HISTORY

REPORT=ROOT/"software/stage1_solver/reports"
BASE="../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/"
LOCK="7f3dd824cf36cba3e8c1cf8c69885ecbfd633967"
PARENT="08275e7d5766029cbaa22eae2a8fededbb4d8d20"
SCOPE=("M1e measures the conditional one-loop response to a prescribed background metric. "
    "The four-sector matched total contains θ, z, ψ and a_M. The resting ρ has constant mass M₀ and zero wall excess. "
    "The resting bulk Goldstone φ has a kinetic step KΦ(v²+gW) and is omitted from this total. "
    "The microscopic origin of a dynamical metric, universal matter coupling and Newtonian (0PN) free fall "
    "of two draining mouths remain open in Model M.")


def link(name,label=None):
    return f"[{label or name}]({BASE}{name})"


def table(headers,rows):
    def line(r):
        return "| "+" | ".join(str(v).replace("|","∣") for v in r)+" |"
    return "\n".join([line(headers),line(["---"]*len(headers)),*(line(r) for r in rows)])


def fmt(v,d=8):
    return f"{float(v):.{d}g}"


def matched_width_interval(row):
    walls=csvrows("translation_refined.csv")
    widths=[float(row[key]) for key in ("H_lo","H_hi")]
    biases=[float(pick(walls,family=row["family"],Lw_over_a=float(row["Lw"]),H_over_a=h,
                       operator="native-factorized",Lambda_a=1,reg=row["reg"])["eps"]) for h in widths]
    return f"H/a = {widths[0]:g} → {widths[1]:g}, ε = {biases[0]:.6f} → {biases[1]:.6f}"


def methods_1():
    return """## M1e.1 · Continuum response and contact terms

Rotate the 1–2 axes through π/4. The transverse metric becomes diag(exp(t), exp(−t)), has determinant one, and its symmetric inverse frame has eigenvalues exp(∓t/2). The two nonzero principal extrinsic curvatures of the flat x₃ slices are ±t′/2. With positive sphere curvature, R₅=R₄=−tr(K²)=−(t′)²/2. The contracted spin connection is proportional to (K₊+K₋)γ³ and vanishes for every t. Varying the two off-diagonal inverse-metric components gives S′(0)=−∫tT₁₂. Per unit parallel three-volume, Γ⁽²⁾=½∫dq₃/(2π) t(−q₃)Π(q₃)t(q₃). The Euclidean term −A∫√gR contributes Π=Aq₃², hence A=Π″(0)/2. A=c⁴/(16πG) and h=ℏc/(32π²). [Paper 6A](../../../research/papers/path_a_induced_gravity_stability/manuscript.tex)

For a Laplace block the signed trace of 1/6−E/R gives the curvature coefficient. It is 1/6−ξ for a real scalar and +1/3 for a four-component Dirac field. The trace of the one-form Ricci endomorphism is R. Removing two real ghost blocks gives −2/3 for Maxwell, and removing one gives −1/2 for Proca. Route 1 multiplies by F. With bⱼ=(−1)ʲ binomial(n,j), the PV moment F is Σbⱼ(m²+jΛ²)ln(m²+jΛ²) and F(0)/Λ² is ln4 or ln(64/27). For exp[−1/(sΛ²)] the Gaussian integral gives 2mΛK₁(2m/Λ), with F(0)=Λ².

Route 2 varies H on a fixed inner product. Write X for the Gaussian momentum average of H″ and B for the average of the momentum-transfer product of H′ vertices. With the common (4πs)⁻² and mass factors removed the integrand is η[X−s∫₀¹dα exp(−sα(1−α)q²)B]. The rotated scalar orbital vertices are p₋²−p₊² and p₋²+p₊². The squared Dirac operator also has a qγ³(−γ⁺p₊+γ⁻p₋)/2 vertex. The orthonormal one-form has a connection vertex q(p₊J₊₃−p₋J₋₃) and Ricci terms. The traced expansion through order q² is

| Block | X | B | η |
|---|---|---|---|
| Scalar | 1/s−ξq² | 1/s² | +1 |
| Dirac | 4/s | 4/s²+q²/s | −1 |
| One-form | 4/s+q² | 4/s²+2q²/s | +1 |
| FP scalar | 1/s | 1/s² | −2 |

The seagull cancels the bubble at q=0 before proper-time integration even for PV2. The fraction integral generates the orbital q² term. The two lines and seagull carry the same PV index. The Gaussian multiplier acts once on total s. Route 2 integrates its own kernel. The CSV gives both routes, their absolute difference, the working-precision spread and Π(0) for every required point.

The orthonormal-frame gauge variable has metric-independent norm. With δβ A=β⁻¹δ(βA), the normalized longitudinal mode dφ/√λ carries λ/ξgf. Rescaling this variable by √ξgf with the gauge-volume normalization reduces its quadratic form to λ for every ξgf>0. Co-regulate the normalized blocks, cancel one real ghost, and remove scalar zero modes. The remainder is ½Tr_T ln Δ̃₁−½Tr′ ln Δ₀. The physical Maxwell comparisons have m=0.

For the separated-point TT correlator C_TT(Q²)=∫dσρ₂/(Q²+σ), −½C′_TT(0)=½∫ρ₂/σ² is strictly positive for nonzero positive spectral measure with finite moment. The four-dimensional Laplacian in momentum space gives −∫x²〈ΘΘ〉c/96=−∫ρΘ/σ²/12. UV subtractions and contact polynomials enter the determinant response. Signed PV sums have no general reflection-positivity guarantee. The massless conformally improved trace vanishes at separated points by its field equation. Contact and anomaly terms have separate support.

Insert the specified scalar density [m²+(1−6ξ)σ/2]²√(1−4m²/σ)/(8π²) above threshold. Subtract the analytic powers of an upper σ cutoff. The coefficient of m²/σ in 8π²ρΘ/σ² is (1−36ξ²)/2. The separated logarithm has coefficient h(1−36ξ²)/6, the determinant logarithm h(1/6−ξ), and their difference hξ(6ξ−1). At ξ=0 both give h/6 and at ξ=1/6 both vanish. At ξ=3/16 the full and separated coefficients are −h/48 and −17h/384, a difference of 3h/128. The explicit curvature insertion accounts for −hξ. For Dirac, ρΘ=m²σ(1−4m²/σ)³ᐟ²/(8π²) gives the same +h/3 determinant logarithm under the same analytic UV subtraction.
"""


def main():
    summary=json.loads((OUT/"summary.json").read_text())
    tr=summary["translation"]
    c=summary["continuum"]
    lat=summary["lattice"]
    snap=summary["exploratory_quenched"]
    ferm=pick(summary["fermion"],m_out=.3,reg="PV3")
    census=summary["matter_census"]
    minimal=pick(census["anchor"],reg="PV3",Nz=1)
    large=pick(census["anchor"],reg="PV3",Nz=94)
    force=pick(summary["force_anchor"],reg="PV3")
    are=pick(summary["area_anchor"],reg="PV3")
    lattice=lat["three_sector"]
    t=summary["thin"]
    title="# Model M Stage M1e · Induced gravity on a prescribed wall"
    executive=f"""{title}

On the matched DSG wall, one minimally coupled θ, one complex z, one continuum Dirac field and the free five-dimensional Maxwell tower give **S=A₁ᵉˣ/(hΛ²)={fmt(minimal['S'])}** for PV3. Matching to Newton's constant requires **Λ/M_Pl={fmt(minimal['Lambda_over_MPl'])}** under Paper 6A’s localized-excess assumption. With {large['Nz']} complex Gaussian flavors the ratio is **{fmt(large['Lambda_over_MPl'])}**. These rows use H/a=6, Lw/a=96, Λa=1, m_out a=1.87 and β_in=1.27. {link("matter_census.csv","Matter census")}

| Measurement | Finding |
|---|---|
| Amended translation check | All {tr['refined_tests']} matched Fourier width, mesh, box and cutoff combinations passed. The maximum ∣ω₀²∣/Λ² was {fmt(tr['max_Fourier'],4)}. The native factorized maximum was {fmt(tr['max_native'],4)}. |
| Contact closure | The two continuum routes agreed to {fmt(c['max_residual'],4)} hΛ² over {c['cases']} cases, with Π(0)=0. |
| Fermion sign | At the lighter exterior mass m_out a=0.30, PV3 gave {fmt(ferm['F3'])} on the native Wilson lattice and {fmt(ferm['F1_960'])} in the continuum. The measured zero crossing lies between spacing ratios {ferm['crossover_brackets']}. |
| Width dependence and energy | The four-sector PV3 **matched-family slope** on W-DSG-matched was {fmt(force['ratio'])}, normalized by 2ε₆V₀. Across the refined interval ({matched_width_interval(force)}), both width and bias vary. The sector-slope cancellation factor was {fmt(force['cancellation'])} and the area ratio at H/a=6 was {fmt(are['ratio'])}. |
| Lattice regulator | At s=0.25 the matched θ+z+ψ slope was {fmt(lattice['lattice_A_a2'])} in ℏc/a², versus {fmt(lattice['smooth_A_a2'])} for smooth PV3. Local symmetry-breaking two-derivative counterterms affect this comparison. |

**Exploratory quenched measurement.** All {snap['snapshots']} archived snapshots contributed. With q_min a=π/4, a bare stress operator, four replicas per ensemble and missing dynamical fermion loops and metric contact terms, these data cannot determine the q²→0 slope or the sign of A₁. {link("quenched_TT.csv","Stress correlators and jackknife errors")}

{SCOPE}

[Methods and full data index](model_m_stage1e_methods.md) · [Six-panel figure](figures/model_m_stage1e.png) · [Manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1e.json)
"""
    (REPORT/"model_m_stage1e.md").write_text(executive)
    pieces=["# Model M Stage M1e · Methods, verification and measurement tables",
        SCOPE,
        f"Amended lock `{LOCK}`, initial lock `41b13ebd8b7a2676e29139ba3e843d089f6ecd7d`, M1d checkpoint `{PARENT}`. The first stop manifest has SHA-256 `{HISTORY}`. Its six payloads and completed M1e.1 guard records were preserved. The amended check uses separate native and Fourier operators. The Round 1 independent blind audit reproduced the numerical results and returned `REVISE` on the text and figure. The audited manifest SHA-256 was `eae4dcae23ad3dcd706d4e6870fdc10f539c672cc085d2568beb7007e8724f14`. The Round 2 independent blind audit of `5dbd866044887c2c84c323789e57fd11a79a68007f758955841655126f85ea4a` closed B1, B3, B4, B5 and N2 and returned `REVISE` on the B2 data-index wording. Round 3 blind review is pending.",
        methods_1(),
        f"Maximum absolute route discrepancy {fmt(c['max_residual'])} hΛ², maximum precision spread {fmt(c['max_precision_spread'])} hΛ², maximum gauge-normalization residual {fmt(c['max_gauge_residual'])}. The optional fixed-mass PV comparator was omitted. "+link("continuum_response.csv","All route residuals")+" · "+link("gauge_normalization.csv","Gauge sweep")]
    pieces+=thin_methods(t)
    pieces+=census_methods(summary)
    pieces+=lattice_methods(summary)
    pieces+=snapshot_methods(snap)
    pieces+=["## Data and implementation index",
        "CSV tables preserve full numeric precision. In the sector files A columns are in hΛ² units. A_loc_unit also carries inverse length. E_ex_a4 is signed energy per area in ℏc/a⁴. A blank Planck ratio denotes S≤0. Some census entries coincide when a chosen flavor count is zero. Grid counts describe parameter combinations. Match census_row in the observables table to the one-based data row of the flavor census to recover the corresponding integrated and local coefficients.",
        table(("Payload","Contents"),[(link(p.name),explain(p.name)) for p in sorted(OUT.iterdir()) if p.is_file()]),
        "The scientific scripts, input hashes, archived payload hashes and file inventory are indexed in the [stage manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1e.json). The archived zero-mode stop report generator remains available for provenance. One continuation Wolfram attempt left the F3 derivative limit unevaluated for an unspecified function. The retained successful check extracts the first Taylor coefficient on smooth test functions. Both attempts emitted zero kernel messages. One census worker initially lacked a pool slot and one comparison entry point initially failed to import. Both calculations subsequently completed under the guard. The final findings and figure read the saved tables. Guard and process records reside under the stage scratch directory."]
    (REPORT/"model_m_stage1e_methods.md").write_text("\n\n".join(pieces)+"\n")



def thin_methods(t):
    deficits=t["benchmarks"]
    mass=csvrows("thin_shift.csv")
    return ["## M1e.2 · Reflectionless continuum toy",
        """Set M=M_out/Λ. The positive bound state sech(M_out w) has zero eigenvalue. The continuum density shift from the derivative of the transmission phase 2 atan(M_out/k) contributes −(2/π)∫₀∞du exp[−M_out²s(1+u²)]/(1+u²). Adding the bound state gives K_ex=erf(M_out√s). The spin-factored deficit is ∫dx w(x)erfc(M√x)/(I x²). This defined toy has a different spectrum from each Model M wall.

With u=M√x the integrand becomes 2M²w(u²/M²)erfc(u)/(Iu³). For PVn the leading coefficient is 2∫du u^(2n−3)erfc(u)/I. Exchanging the two Gaussian integrals gives Γ(n−½)/[(n−1)√π I], hence 1/(2I₂M²) or 3/(8I₃M⁴). Differentiating the Gaussian deficit in M gives −2 exp(−2M), with D(0)=1. For the sharp window, integration by parts gives erfc(M)−M²Γ(−½,M²)/√π = (1+2M²)erfc(M)−2M exp(−M²)/√π. Its leading tail is exp(−M²)/(√π M³). The quadrature evaluates erfc directly and factors out exp(−M²) for the sharp tail. The PV2, PV3 and sharp tail grids respectively reach and extend the specified M=20, 50 and 30 checks. The last column gives the isolated bound-state shift, 1−F(m_b²)/F(0), at m_b/Λ=10⁻⁴. Its integrand is w(x)[1−exp(−10⁻⁸x)]/(I x²). Giving the well and reference the same mass shift multiplies this integrand by erf(M√x) for the loss of the full normalized excess R_thin. Since the integrand is nonnegative and 0≤erf(M√x)≤1, the tabulated bound-state shift is an upper bound on that loss for every M.""",
        table(("Regulator","M","Benchmark deficit","Isolated bound-state shift 1−F(m_b²)/F(0)"),[
            (reg,M,fmt(deficits[reg],12),fmt(pick(mass,reg=reg)["one_minus_F_over_F0"],12))
            for reg,M in (("PV2",1000),("PV3",30),("G",10),("sharp",4))]),
        f"""On the periodic mesh, sum translated sech images until exp(−K_max Lw M_out)<10⁻¹⁶. The specified first difference annihilates those positive samples bond by bond. Its Gram matrix has off-diagonals −1/hw² and diagonal (ψⱼ₋₁+ψⱼ₊₁)/(ψⱼ hw²). Reflection about the center gives even and odd tridiagonal blocks, with √2 boundary couplings for normalized even endpoints. Retain the analytic zero weight, including in the independently projected raw well, and use the exact periodic lattice Laplacian plus M_out² as reference. The CSV logs the actual floating-point light eigenvalue before restoration for both operators. At Lw M_out=64 and hw M_out=0.005, the largest **unextrapolated** error across both operators, four regulators and four masses was {fmt(t['max_unextrapolated_error'])}. The coarser meshes also report Richardson estimates. {link("thin_final_mesh.csv","Final mesh")} · {link("thin_boxes.csv","Box and spacing refinement")}"""]


def census_methods(s):
    t=s["translation"]
    tr=csvrows("translation_refined.csv")
    sec=csvrows("sector_W-DSG-matched_96.csv")
    grid=[]
    for h in (4,5.5,6,6.5,8):
        common=dict(H_over_a=h,Lw_over_a=96,Lambda_a=1,reg="PV3",family="W-DSG-matched")
        a=pick(tr,**common,Nw=96)
        b=pick(tr,**common,Nw=960)
        grid.append((h,a["eps"],fmt(a["e0_over_Lambda2"]),fmt(b["e0_over_Lambda2"]),
                     fmt(a["ex_over_hLambda2_xi0"]),fmt(b["ex_over_hLambda2_xi0"])))
    c=s["matter_census"]
    box_counts=Counter()
    g3_counts=Counter()
    with (OUT/"matter_census.csv").open() as source:
        for row in csv.DictReader(source):
            box_counts[row["family"]]+=1
            if row["gauge"].startswith("G3-"):
                g3_counts[row["gauge"]]+=1
    core=[]
    for criteria in [dict(model="Qfac"),dict(model="Gaussian"),dict(model="F1",m_out=1.87,Nw=960),
                     dict(model="G1",beta_in=1.27),dict(model="G2",beta_in=1.27,cg=1),
                     dict(model="G2-T2-add",cg=1)]:
        r=pick(sec,H=6,reg="PV3",Lambda_a=1,**criteria)
        core.append((r["model"],*(fmt(r[k]) for k in ("A_tot","A_hom","A_ex","A_loc_peak","A_loc_unit"))))
    f=s["fermion"]
    ext=pick(csvrows("theta_exterior_sensitivity.csv"),H=6,Lw=96,reg="PV3",Lambda_a=1)
    return ["## M1e.3 · Three wall families and their spectra",
        """The imposed W-M1c family extends the pinned tangent window periodically at each circumference. With centered coordinate w, its argument is z=asinh(3)tan(πw/Lw)/tan(πH/(2Lw)) and W=[1+(sinh z/3)²]⁻¹. Its primary box is 24a. This preparation supplies profiles for z, ψ and the gauge field. It has no specified equilibrium θ Hessian. The W-M1c census therefore reports that imposed-wall subset explicitly.

For W-DSG-matched set ma=0.5, y=√[ε/(4+ε)]sinh[m√(1+ε/4)w], θ=2π+4 atan y and W=(1+y²)⁻¹. Sample the infinite-line kink on the periodic boxes. The wall is an exact infinite-line solution. The periodic samples provide a finite-volume regulator. The native θ block uses positive Q_fac built from image-periodized θ′. The raw Fourier control diagonalizes the spectral kinetic matrix with eigenvalues (2πk/Lw)² plus m²[cosθ+(ε/4)cos(θ/2)]. All three cutoffs share each physical eigenpair.""",
        table(("H/a","ε","Native ω₀²a²","Fourier ω₀²a²","Native θ excess","Fourier θ excess"),grid),
        f"""The table uses Lw/a=96, N_Fourier=960, PV3, Λa=1 and ξ=0. The full grid uses 480 and 960 Fourier nodes, both large boxes and all cutoffs. Its worst raw ∣ω₀²∣/Λ² is {fmt(t['max_Fourier'])}. The archived primary native three-point value {fmt(t['old_native_raw'],16)} is a local O((ma)²) truncation diagnostic. The analytical continuum translation is restored only when tracing the near-zero block. The numerical Fourier zero check always uses its unprojected eigenvalue. The native operator's first two levels give translation and odd radion. A_rest_ex subtracts the complete homogeneous trace from the remaining finite-box tower.""",
        f"""For W-DSG-wide the native ma=0.2 runs use the four specified bias and box pairs. Their largest raw Fourier ∣ω₀²∣/Λ² is {fmt(t['wide_Fourier_max'])}. The matched-box bound applies to the five matched widths. The wide rows retain their measured Fourier sensitivity and stay outside all census totals. {link("wide_scalar.csv","Wide native traces")} · {link("translation_refined.csv","Fourier checks and trace shifts")}""",
        f"""The primary homogeneous θ operator uses the independently prescribed vacuum mass κ²=m²(1+ε/4) with the same periodic kinetic mesh as the slab. At finite spacing h the factorized sampled exponential tail instead tends to 4sinh²(κh/2)/h². This finite-spacing difference contributes an extensive reference shift. On the primary PV3 slice the θ excess is {fmt(ext['A_ex_continuum_mass'])} using the physical homogeneous mass and {fmt(ext['A_ex_tail_mass'])} using the tail-matched lattice mass. The separate reference table quantifies that difference at every native circumference. {link("theta_exterior_sensitivity.csv","Exterior mass sensitivity")}""",
        """For each real block diagonalize the specified normal operator. With squared masses λₙ, define A_tot/(hΛ²)=a₁ΣF(λₙ)/Λ² and subtract the exact homogeneous spectrum in the same box. The physically inferred A requires Paper 6A’s assumption that the localized excess supplies the Einstein term. In the local diagnostic a normalized discrete eigenvector contributes Σⱼ|vⱼₙ|²Wⱼ², with continuum ψ=v/√hw. Subtract the homogeneous diagonal with its uniform weight. Divide by W(0)² for the peak convention or hwΣW² for the unit-L² convention. The latter has an additional inverse-length unit. A general w-dependent metric insertion couples different KK modes. The diagonal-density diagnostic alone does not evaluate that determinant.

The z block is the periodic nearest-neighbor Laplacian plus 1−0.99W in native a units. Each candidate flavor supplies two real scalars. Multiplying the tabulated minimal θ and z coefficients by 1−6ξ gives either curvature sensitivity. The ψ and gauge coefficients keep their specified couplings.""",
        table(("Block","A_tot","A_hom","A_ex","A_loc peak","A_loc unit"),core),
        """The table uses H/a=6, PV3, Λa=1, m_out a=1.87, β_in=1.27 and c_g=1. F1 diagonalizes the Fourier kinetic operator plus m²±m′, at Nw=240, 480, 960. Periodic reflection interchanges the chiral blocks of an even mass profile, and the derivative at the seam uses the symmetric value. Thus the equal weighted traces each carry 1/6. The continuum result quoted below uses 960 nodes. F2 forms D=m+r_w[1−(S₊+S₋)/2]−(S₊−S₋)/2, squares it and retains the full normal spectrum. The other chirality has identical trace. Fourier-transform the normal eigenvectors and sum their probabilities below the strict |k|=π/(2a) cut. Subtract the homogeneous band with the identical projector. The complementary high band closes the total. At r_w=0.5 the doubler mass m_in a+2r_w=−0.1. The 0.8, 1 and 1.2 rows give the other controls. F3 uses [diag(1+s a m)−S₊]/(s a) at fixed physical masses, cutoff, width and box. Its s=1 member is F2 at r_w=1. The arrow s→0 in the figure means the independently evaluated F1 limit.""",
        table(("Regulator","m_out a","F1","F2","Sign crossover in s"),
              [(r["reg"],r["m_out"],fmt(r["F1_960"]),fmt(r["F3"]),r["crossover_brackets"] or "none sampled") for r in f]),
        f"""For G1 set B=β⊥¹ᐟ²Dβ∥⁻¹ᐟ² with the adjacent-site midpoint β⊥. Each positive eigenvalue of BᵀB gives (a₁,a₀)=(−½,3). The G1 local diagnostic weights each positive Proca level with its site eigenvector density. A Hodge split would assign separate local weights to the site-vector and bond-scalar components. The constant Maxwell zero and periodic a_w∝1/β⊥ zero together give the same integrated pair. Their respective normalized densities are proportional to β∥ and 1/β⊥. Both zero-mode excesses vanish for f=1 since the exterior has the same harmonics. For G2 add c_g²(1.50)(1−W) to BᵀB and subtract a homogeneous tower of mass c_g√1.50. The primary c_g=1 bound mass is μ₀a={fmt(s['G2_bound_mass'])}. T1 omits a_w and T2 adds a unit-weight scalar with the same mass profile and independently subtracted exterior. G3 imposes a 4D photon on an empty exterior, with an optional massless scalar. The integrated coefficients are −2/3 or −1/2 times I_reg. The imposed midplane delta profile sets the G3 contribution to both A_loc_peak and A_loc_unit in all {sum(g3_counts.values()):,} G3 rows of matter_census_observables.csv ({g3_counts['G3-no-aw']:,} photon-only and {g3_counts['G3-plus-aw']:,} photon-plus-scalar). Integrated G3 coefficients and the corresponding Planck ratios are independent of this profile choice. {link("gauge_harmonics.csv","Harmonic profiles")} · {link("matter_census_observables.csv","Census observables")}""",
        table(("G1 fit power","A∞","c","OLS intercept SE","Spread between powers"),
             [(r["p"],fmt(r["A_inf"]),fmt(r["c"]),fmt(r["OLS_intercept_SE"]),fmt(r["model_spread"])) for r in s["G1_fit"]]),
        f"""These fits use Lw/a=24,48,64,128. The OLS residual error and change between powers describe extrapolation sensitivity. They are separate from statistical Monte Carlo errors. The census enumerates {box_counts['W-M1c']:,} configurations in the W-M1c primary box and {box_counts['W-DSG-matched']:,} in the W-DSG-matched primary box, including zero-flavor degeneracies and the labeled Gaussian flavor-count sensitivities. Across both primary boxes there are {c['counts']['total']:,} rows combined, {c['counts']['positive']:,} with S>0 and {c['counts']['sub_Planckian']:,} with S>2π. The counts carry no prior over model choices. For S>0, G_ind=2πc³/(ℏΛ²S) with Λ an inverse length, and Λ/M_Pl=√(2π/S) in common energy units. The strict sub-Planckian crossing requires S>2π. Paper 6A’s homogeneous real-scalar reference at r_comp=0.05 first crosses at 28 and 44 real scalars for PV2 and PV3. Here N_z counts complex Gaussian flavors with a measured wall excess. [Paper 6A numerical crossings](../../../research/papers/path_a_induced_gravity_stability/numbers.tex)""",
        table(("Regulator","N_z","S","Λ/M_Pl"),
            [(r["reg"],r["Nz"],fmt(r["S"]),fmt(r["Lambda_over_MPl"])) for r in c["anchor"]])]



def lattice_methods(s):
    l=s["lattice"]
    conv=csvrows("lattice_convergence.csv")
    rows=[]
    for space in (1,.5,.25):
        for sector in ("theta","z","psi"):
            cond=dict(family="W-DSG-matched",sector=sector,s=space)
            a=pick(conv,**cond,observable="A_a2")
            p=pick(conv,**cond,observable="Pi0_a4")
            rows.append((space,sector,fmt(p["Duffy48"]),fmt(a["Duffy48"]),fmt(a["Duffy48_minus_32"])))
    miss=l["tensor_misses"][0]
    fd=max(abs(float(r["transfer_difference"])) for r in csvrows("wilson_slope_checks.csv"))
    contour=max(float(r["abs_error"]) for r in csvrows("wilson_slope_cauchy.csv"))
    comp=pick(csvrows("lattice_scalar_independent.csv"),family="W-DSG-matched",sector="theta",s=.25,observable="A_a2")
    ir=[]
    for mu in (0,.001,.01):
        rr=csvrows(f"lattice_W-DSG-matched_H6_s1_IR{mu:g}.csv")
        ir.append((mu,*(fmt(pick(rr,method="Duffy",N_par=48,reference="excess",sector=sec)["A_a2"]) for sec in ("theta","z","psi"))))
    benchmarks=csvrows("homogeneous_benchmarks.csv")
    forces=csvrows("vacuum_force.csv")
    refined_pv3=pick(s["force_anchor"],reg="PV3")
    areas=csvrows("vacuum_area.csv")
    anchor=[]
    for fam,ep in (("W-M1c",1e-6),("W-M1c",.001),("W-M1c",.5),("W-DSG-matched",.777552582864496)):
        for reg in ("PV3","G","lattice"):
            cond=dict(family=fam,reg=reg,eps_pressure=ep,fermion="Wilson" if reg=="lattice" else "F1",
                      gauge_model="none" if reg=="lattice" else "G1")
            ar=pick(areas,**cond,H=6)
            wide=pick(forces,**cond,DeltaH=2)
            fine=pick(forces,**cond,DeltaH=.5)
            anchor.append((fam,fmt(ep,5),reg,fmt(wide["ratio"]),fmt(fine["ratio"]),fmt(ar["ratio"]),fmt(fine["cancellation"])))
    return ["## M1e.4 · Constant and varying lattice shear",
        r"""Use dimensionless momenta in the spacings sa in all five directions. Write kᵢ=sin pᵢ, cᵢ=cos pᵢ and b=Σ(1−cᵢ). On each normal scalar eigenstate the unsheared denominator is X=2b+λ. The 0,3,w forward gradients and mass term are unchanged along the path. The 1,2 forward-gradient squares carry cosh t and the product of the two symmetric gradients carries −2 sinh t. The extra ξR term uses R_lat=−(∇₃⁺t)²/2. In momentum space the vertices are v=−2k₁k₂ and v₂=2(2−c₁−c₂). The bubble connects X(p)⁻¹ to X(p+q₃)⁻¹. At q=0 the integrand per real field is [v₂/X−v²/X²]/2. Differentiating in q and integrating by parts in p₃ gives 4k₁²k₂²k₃²/X⁴−ξ/(2X) for the slope. Scalar force and energy carry a factor of two for one complex z. Native θ uses Q_fac.

For the full Wilson operator D=Y+iγ·k, the two chiral blocks of Y are adjoints, with A=diag(1+sa m+b)−S₊. Thus D†D decomposes into two copies each of A†A+k² and AA†+k². The curved 1,2 kinetic hops are γ¹[cosh(t/2)∇₁ˢʸᵐ−sinh(t/2)∇₂ˢʸᵐ]+γ²[cosh(t/2)∇₂ˢʸᵐ−sinh(t/2)∇₁ˢʸᵐ]. Directions 0 and 3 use the flat symmetric derivative. Spin transport along this pinned discretization is trivial. The curved Wilson term has b(t)=b+(cosh t−1)(2−c₁−c₂)−sinh(t)k₁k₂. The normal hop is exactly 1−P₊S₊−P₋S₋. With u=−k₁k₂, v⃗=(0,−k₂/2,−k₁/2,0), V=uI+iγ·v⃗ and V₂=(2−c₁−c₂)I+i(γ¹k₁+γ²k₂)/4, the full-spin normal vertices are

$$
U(p',p)=D(p')^† V+V^†D(p),\qquad J=D^†V_2+V_2^†D+2V^†V .
$$

At q≠0 the determinant kernel is −½ Re tr[G(p)J−G(p′)U G(p)U†], integrated over the Brillouin zone. The cosine has two momentum transfers p′=p±q and mean square ½. Thus the cosine-amplitude Hessian per volume is Π/2 for a generic nonzero q. The explicit finite-q table retains this normalization. The implementation tests the full 4Lw×4Lw spin-layer resolvents and both signs of the transfer. The integration evaluates their exact Clifford contraction. At p′=p the seagull is (2−c₁−c₂)L+(k₁²+k₂²)+2u² with L=∂_b(A†A). The transfer vertex splits into u(L+2+Δb), iγ·v⃗ Δb−iγ³u Δk₃ and γ³γ·v⃗ Δk₃. Chiral reflection gives the second spatial resolvent from the first.

For the exact q² coefficient define G=(A†A+k²)⁻¹, M=L+2, and G′=−k₃ G(L+2c₃)G. Expand the transferred resolvent and vertex before integration. The orbital part after periodic integration by parts is

$$
u^2\left[-\tfrac12\,\mathrm{tr}(G'MG'M)+c_3\mathrm{tr}(G^2M)+k_3^2\mathrm{tr}(G^2)\right].
$$

The spin-even part adds |v⃗|²c₃² tr(G²). The spin-odd part adds (|v⃗|²k₃²+u²c₃²)tr(G₊G₋). Multiply the sum by two for the signed full Dirac determinant. The displayed formula is the integrated q² coefficient A=Π″(0)/2. Zero shear, a direct finite momentum transfer, and this derivative use distinct vertices. The identical gauge links are unity throughout.""",
        f"""Rotating the spin basis gives the archived flat symbol with maximum entry discrepancy {fmt(l['M1d_symbol_max'])}. Direct and contracted vertices agree to {fmt(l['direct_vertex_max'])} in the saved momentum witnesses. A real finite-difference check of the unsubtracted integrand missed its absolute threshold of 3×10⁻⁷ at one point, with maximum discrepancy {fmt(fd)}. Cauchy coefficient extraction using two contour radii gave maximum discrepancy {fmt(contour)}. Both measurements are retained. To integrate, permute the cyclic normal matrix to bandwidth two, solve all layer columns, and interpolate the subtracted trace invariants in b and Σkᵢ² on bounded Chebyshev panels. Independent probe errors per preparation are in the lattice files. The Duffy quadrature chooses the largest positive parallel coordinate r and scales the other three by r, with Jacobian 4r³. Reflection and permutation weights cover the entire 4D zone. A separate tensor Gauss quadrature uses the unsplit cube. Both use orders 16,24,32,48. Energy and Π(0) scale as (sa)⁻⁴ and A as (sa)⁻². A finite nonzero constant-shear response is allowed by the hypercubic regulator. {link("wilson_vertices.csv","Full-spin witnesses")} · {link("wilson_finite_q.csv","Integrated nonzero-q result")}""",
        table(("s","Sector","ΔΠ(0) a⁴","ΔA a²","Duffy 48−32 in ΔA"),rows),
        f"""All {l['primary_pass']}/{l['cells']} primary refinements passed 10⁻⁷+10⁻⁵|value|. The direct tensor grid at order 48 missed the fine matched θ slope by {fmt(abs(float(miss['Duffy48_minus_tensor48'])))} against a target of {fmt(miss['target'])}. An independent integration uses proper time and scaled Bessel functions Bₙ=e⁻²ˢ Iₙ(2s). Three periodic integrations by parts give the minimal real-scalar slope as ∫ds ΔK_normal B₁³B₀/12. The independent result for this cell is {fmt(comp['Bessel'],12)} and its difference from the primary result is {fmt(abs(float(comp['difference'])))}. The scalar table also checks the seagull, vacuum logarithm and ξ coefficient. {link("lattice_convergence.csv","All refinement errors")} · {link("lattice_scalar_independent.csv","Independent Bessel check")}""",
        table(("μ_IR a","θ slope","z slope","ψ slope"),ir),
        """The IR rows add (s μ_IR a)² to both normal resolvents at fixed vertices and give the limiting native slopes. A massless q⁴ln(q²) term leaves the q² coefficient finite. The regulator comparison uses identical W-DSG-matched geometry, s=0.25 and the three sectors θ+z+ψ with the same normal stencils. Local symmetry-breaking two-derivative terms on the hypercubic lattice admit independent counterterms. The bare lattice slope and the three covariant regulated slopes therefore do not define a universal numerical matching condition.""",
        "### UV vacuum energy and wall opening",
        """Use ρ=−h a₀ V and dρ_B/dm²=+hF for one real boson. PV3 gives V=−½Σbⱼ(m²+jΛ²)²ln(m²+jΛ²), with V(0)/Λ⁴=(9/2)ln3−6ln2. Gaussian V=2m²Λ²K₂(2m/Λ) has V(0)/Λ⁴=1. The signed a₀ values are +1 for θ, +2 per z, −4 per Dirac, +2 for Maxwell and +3 per Proca. The extra canonical a_w scalar has +1. PV2 leaves the absolute vacuum volume moment divergent and is confined to curvature-response rows. On the five-dimensional lattice each real boson gives +½∫ln det X and the full Wilson spinor gives −½∫ln det(D†D), each with the exterior box subtracted.

The independent homogeneous scalar benchmark integrates [exp(−t)−exp(−0.01t)] [exp(−2t)I₀(2t)]⁵/t. For the Wilson benchmark integrate the fifth angle of ln(A−Bcos p₅) analytically and use four-dimensional Gauss quadrature on the remaining angles. These thermodynamic-limit checks have no wall. The table quotes energy contrast. The corresponding pressure contrast reverses sign.""",
        table(("Field","Recomputed Δf a⁵/(ℏc)","Archive","Difference"),[
              (r["field"],r["Delta_f"],r["archive"],fmt(r["residual"])) for r in (benchmarks[1],benchmarks[-1])]),
        f"""For each sector take the signed width difference −[E(H_hi)−E(H_lo)]/(H_hi−H_lo). Sum the sector differences before taking the magnitude. On W-M1c the width scan holds the other inputs fixed. On W-DSG-matched the width and ε vary together. The normalized four-sector PV3 matched-family slope is {fmt(refined_pv3['ratio'])} on the refined interval ({matched_width_interval(refined_pv3)}). Its denominator uses the central 2ε₆V₀. A fixed-ε mechanical opening force would require a width scan at constant ε. Set Kθma⁴=1, giving V₀a⁵=ma. The `ratio` column in `vacuum_force.csv` stores R_force, the magnitude of the normalized width slope. R_area uses 2εV₀H_eff with H_eff=hwΣW. C=|ΣEᵢ|/Σ|Eᵢ| for energy, with the same definition on signed slope components. The following smooth rows use z+ψ+G1 on the imposed wall and add θ on the matched wall. Lattice rows use z+ψ and add θ on the matched wall. Full tables also give the smooth gauge-free mask, all gauge model toggles and continuum/native/fine Wilson options for ψ.""",
        table(("Family","ε for normalization","Regulator","Normalized slope ΔH=2a","Normalized slope ΔH=0.5a","R_area at 6a","Fine slope C"),anchor)]


def snapshot_methods(s):
    d=csvrows("quenched_TT.csv")
    return ["## M1e.5 · Exploratory archived quenched stress",
        """Verify each archived zero-flux configuration against the M1c manifest before reading its 24×8⁴×5 complex links. For μ<ν, form the positively oriented elementary loop. The four oriented leaves of a clover are that plaquette based at x, x−μ, x−ν and x−μ−ν. In U(1) each leaf has the same oriented product under cyclic rebasing. Their mean imaginary part is the pinned mean sine. Set Fνμ=−Fμν. Weight Σρ≠μνw FμρFνρ by β∥ and the FμwFνw product by the centered mean of the upper and lower midpoint normal β. Include the analytic W=1/2 faces in the slab. Sum T over layers in each mask before the unnormalized four-dimensional FFT, using V₄=8⁴.

At positive momenta use |T̃|²/V₄ for each replica. At q=0 recompute the channel means across replicas, subtract, and divide the sum of squares by (n−1)V₄. Average the estimator over all 12 shear/perpendicular-axis channels and separately the three spatial channels. For each deletion recompute the entire estimator on three replicas with its own zero-mode means and denominator. The primary error is √[(n−1)/n Σ(C_(−r)−C̄_delete)²]. SNR=|C|/SE. Replica sample SE is also reported for positive momenta. Rows include masks, channel/replica coverage and all deletion values.""",
        table(("H/a","β_in","Mask","qa","C, 12 channels","Jackknife SE","SNR"),
           [(r["H_over_a"],r["beta_in"],r["mask"],fmt(r["q_a"]),fmt(r["C"]),fmt(r["SE_jack"]),fmt(r["SNR"]))
            for r in d if match(r,H_over_a=6,beta_in=1.27,group="Euclidean")]),
        f"""There are {s['cells']} descriptive cells for {s['snapshots']} archived configurations. The number with zero jackknife SE is {s['zero_se']}. The largest difference of jackknife and ordinary sample SE at q≠0 is {fmt(s['sample_SE_difference'])}. **N14.** With q_min=π/4 in native units, four replicas, an unrenormalized bare lattice EMT lacking the Caracciolo normalization, quenched fermions and missing metric contact terms, this correlator cannot extract a q²→0 slope or inform the sign of A₁. The two nonzero momenta and error bars are descriptive. {link("quenched_fft.csv","Channel and replica Fourier amplitudes")} · {link("quenched_TT.csv","Connected and positive-momentum summaries")}"""]


def explain(name):
    if name.startswith("sector_W-"):
        return "Normal spectra traced at three cutoffs and regulators, with total, exterior, excess, local weights and signed vacuum energy"
    if name.startswith("lattice_W-"):
        return "Lattice energy and shear per sector, spacing, IR mass and quadrature order"
    if name.endswith(("_sympy.json","_wolfram.json")):
        return "Exact symbolic residuals"
    if name.startswith("energy_scan_"):
        return "Five-dimensional lattice vacuum contrast along the width scan"
    descriptions={
        "summary.json":"Verified headline measurements and coverage",
        "continuum_response.csv":"Independent regulated continuum routes and precision spread",
        "gauge_normalization.csv":"Longitudinal normalization and gauge-parameter residual",
        "translation_check.csv":"Preserved native three-point and positive factorized eigenvalues",
        "translation_refined.csv":"Fourier versus native θ eigenvalues and excesses",
        "theta_exterior_sensitivity.csv":"Physical homogeneous mass and matched lattice tail reference",
        "thin_boxes.csv":"Factorized and projected toy spectra at three boxes and three spacings",
        "thin_final_mesh.csv":"Final unextrapolated toy comparison",
        "thin_shift.csv":"Isolated bound-state loss and upper bound on the full common-shift excess loss",
        "thin_continuum.csv":"Toy deficits and tails",
        "wide_scalar.csv":"Standalone wide-wall θ sector",
        "gauge_harmonics.csv":"Separate gauge zero modes and imposed G3 benchmark",
        "gauge_extrapolation.csv":"Four-box G1 fits and uncertainties",
        "wilson_normal_levels.csv":"Native squared masses and low/high Fourier probabilities",
        "fermion_scaling.csv":"F3 distances from F1 and sign-crossover brackets",
        "matter_census.csv":"All minimal and large-flavor Planck ratios",
        "matter_census_observables.csv":"Total, homogeneous, excess and both normalized local responses for every census row",
        "matched_three_sector.csv":"Smooth and hypercubic coefficients with identical fine normal spacing",
        "wilson_vertices.csv":"Direct full-spin resolvent and pinned flat-symbol tests",
        "wilson_slope_checks.csv":"Pointwise momentum-transfer curvature and periodic total-derivative verification",
        "wilson_slope_cauchy.csv":"Independent complex-contour q² extraction",
        "wilson_finite_q.csv":"Integrated Wilson determinant with nonzero momentum transfer",
        "lattice_convergence.csv":"Orders 32 to 48 and independent tensor comparison",
        "lattice_scalar_independent.csv":"Bessel integration of each scalar response",
        "homogeneous_benchmarks.csv":"M1b thermodynamic-limit benchmark reproduction",
        "vacuum_force.csv":"Signed width differences at two resolutions, including the DSG matched-family slopes, cancellation and tuning ratios",
        "vacuum_area.csv":"Signed energies per area, cancellation and tuning ratios",
        "quenched_inputs.json":"Verified archived snapshot and ensemble input hashes",
        "quenched_fft.csv":"Exploratory per-replica bare clover FFT amplitudes",
        "quenched_TT.csv":"Exploratory connected estimates, jackknife, sample SE, coverage and SNR"}
    return descriptions[name]


if __name__=="__main__":
    main()

