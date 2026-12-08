"""Render the scope-limited stop record from archived validation measurements."""
import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from m1e_response import OUT, ROOT

REPORT=ROOT/"software/stage1_solver/reports"
DATA="../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/"


def rows(name):
    with (OUT/name).open() as file:
        return list(csv.DictReader(file))


def figure(native,continuum):
    fig,axs=plt.subplots(1,2,figsize=(10.2,4.35),layout="constrained")
    colors=("#274b79","#007960","#b35335")
    for box,style,color in ((96,"o-",colors[0]),(128,"x--",colors[1])):
        r=[a for a in native if int(a["Lw_over_a"])==box and float(a["Lambda_a"])==1.]
        x=[float(a["H_over_a"]) for a in r]
        y=[abs(float(a["raw_e0"])) for a in r]
        axs[0].semilogy(x,y,style,label=f"Raw, {box} layers",color=color)
    axs[0].axhline(1e-8,color=colors[2],linestyle=":",label="Required upper limit")
    axs[0].legend(frameon=False)
    axs[0].set(title="Native DSG translation test",xlabel="Half-window width H/a",
               ylabel="Magnitude of lowest eigenvalue, a²|ω₀²|",ylim=(3e-9,.02))
    for reg,color in zip(("PV2","PV3","G"),colors):
        r=[a for a in continuum if a["regulator"]==reg and a["sector"]=="scalar" and a["xi"]=="0"]
        x=np.array([float(a["m_over_Lambda"]) for a in r])
        axs[1].plot(x,[float(a["A_R1"]) for a in r],"-",label=reg,color=color)
        axs[1].scatter(x,[float(a["A_R2"]) for a in r],facecolors="white",edgecolors=color,s=32,zorder=3)
    axs[1].set(title="Minimal scalar on a prescribed metric",xlabel="Mass / cutoff",ylabel="A / (hΛ²)")
    axs[1].legend(frameon=False,title="Line: heat trace\nCircle: TT response")
    for a in axs:
        a.spines[["top","right"]].set_visible(False)
        a.grid(axis="y",alpha=.17)
    fig.savefig(REPORT/"figures/model_m_stage1e.png",dpi=170)
    plt.close(fig)


def main():
    data=rows("translation_check.csv")
    c=rows("continuum_response.csv")
    gauge=rows("gauge_normalization.csv")
    criteria=[r for r in data if int(r["Lw_over_a"]) in (96,128)]
    excluded=sum(r["bound_excludes_threshold"]=="True" and r["abs_raw_pass"]=="False" for r in criteria)
    center=[r for r in criteria if r["H_over_a"]=="6" and r["Lambda_a"]=="1.0"]
    if len(center)!=2 or excluded!=len(criteria):
        raise RuntimeError("unexpected stop disposition")
    residual=max(float(r["absolute_difference"]) for r in c)
    spread=max(float(r["precision_spread"]) for r in c)
    gf=max(abs(float(r["residual"])) for r in gauge)
    base=json.loads((OUT/"response_sympy.json").read_text())
    paired=json.loads((OUT/"response_wolfram.json").read_text())
    extra=json.loads((OUT/"wall_sympy.json").read_text())
    if (paired["kernelMessages"] or any(v["difference"]!="0" for v in paired["identities"].values())
        or any(v["difference"]!="0" for v in base.values()) or any(v!="0" for v in extra.values())
        or not (set(base)|set(extra))<=set(paired["identities"])):
        raise RuntimeError("paired symbolic coverage")
    a,b=center
    scope=("M1e tests the conditional one-loop response to a prescribed metric. The intended wall total covers θ, z, ψ and a_M. "
           "The resting ρ amplitude has constant mass M₀ and zero wall excess. The prescribed total omits the resting bulk "
           "Goldstone φ with kinetic step KΦ(v²+gW). The microscopic origin of a dynamical metric, universal matter coupling "
           "and Newtonian (0PN) free fall of two draining mouths remain open in Model M.")
    status=("M1e.1 continuum identities and response grid, plus the M1e.3 raw and factorized DSG translation check, were evaluated. "
            "M1e.2, the remaining M1e.3 census and Planck matching, M1e.4 and M1e.5 were not run. There is no induced G, "
            "wall vacuum-energy estimate or snapshot stress measurement in this record.")
    summary=f"""# Model M M1e · Stopped at the DSG translation check

At the primary matched wall, the required raw-stencil inequality **|ω₀²|/Λ² < 10⁻⁸ fails**. For H/a=6, ma=0.5 and Λa=1, direct periodic diagonalization gives **{a['raw_e0']}** at 96 layers and **{b['raw_e0']}** at 128 layers. The 65-digit Rayleigh calculation gives an upper bound of **{float(a['native_Rayleigh_upper_a2']):.14g}** on the lowest eigenvalue at 96 layers. Every value allowed by this bound violates the test. Both numerical methods completed successfully.

| Requested check | Measured outcome |
|---|---|
| Raw versus factorized θ operator | Independent bounds exclude the threshold in {excluded}/{len(criteria)} large-box width/cutoff combinations. The primary factorized eigenvalue is {float(a['fac_e0']):.4g} in a⁻² and its translation-vector residual is {float(a['L_translation_residual']):.4g} in a⁻¹. |
| Continuum heat trace versus TT Hessian | All {len(c)} primary regulator, mass and curvature combinations agree; maximum absolute difference {residual:.4g} in hΛ². The exact seagull–bubble cancellation gives Π(0)=0. |
| Gauge normalization | {len(gauge)} determinant comparisons with a common regulator on normalized blocks, maximum absolute discrepancy {gf:.4g}. The Wolfram run emitted zero kernel messages. |

**Decision for continuation.** Retain the native raw value as a measured discretization error and apply the zero-mode test to Q_fac, or specify an independent normal mesh and its convergence criterion for a continuum raw-operator test. Increasing the circumference at fixed a does not remove the local truncation error.

{status}

{scope}

Master lock `41b13ebd8b7a2676e29139ba3e843d089f6ecd7d`, parent `08275e7d5766029cbaa22eae2a8fededbb4d8d20`. [Derivations and measurements](model_m_stage1e_methods.md) · [Partial manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1e.json)

![Native-grid translation test and continuum response](figures/model_m_stage1e.png)
"""
    (REPORT/"model_m_stage1e.md").write_text(summary)
    derivation=r"""# Model M M1e · Methods through the translation stop

## Continuum background and contact terms

Use x₊=(x₁+x₂)/√2 and x₋=(x₁−x₂)/√2. The transverse metric becomes diag(eᵗ,e⁻ᵗ). In the original axes its symmetric inverse frame is the shear matrix with parameter −t/2. The determinant is one, so all variations use a fixed Hilbert-space measure. With the curvature convention giving a unit two-sphere scalar curvature +2, the extrinsic curvature of a slice x₃=constant has eigenvalues ±t′/2,0,0 and zero trace. The flat-slice contraction gives R₅=−tr K²=−(t′)²/2; the w factor leaves R₄ identical. An independent coordinate Christoffel and Ricci contraction is in the Wolfram payload. The only nontrivial diagonal-frame connection forms are ωᵢ₃=kᵢ eⁱ on the two sheared axes. Their contracted Clifford term is proportional to (k₊+k₋)γ³ and vanishes to all orders. The rotation back to the symmetric frame is constant.

For Tμν defined by varying the inverse metric, the two inverse off-diagonal variations give S′=−∫tT₁₂. The Euclidean Einstein term −A∫√g R gives (A/2)∫(t′)². With Γ⁽²⁾=½∫dq₃/(2π) t(−q₃)Π(q₃)t(q₃), the Einstein contribution is Π=Aq₃² and A=Π″(0)/2. We use A=c⁴/(16πG) and h=ℏc/(32π²). [Paper 6A conventions and excess assumption](../../../research/papers/path_a_induced_gravity_stability/manuscript.tex)

**Heat trace.** For a real Laplace block the local linear curvature coefficient is tr(1/6−E/R). A real scalar gives 1/6−ξ. The parity-even Dirac endomorphism R/4, four spin components and determinant sign −1 give +1/3. For a one-form the Ricci endomorphism has trace R; its four components give −1/3. Subtracting two real minimal ghost blocks gives −2/3. Subtracting one gives the massive Proca coefficient −1/2. Multiplication by F gives A/h. For binomial window order n the shifted sum is Σⱼ(−1)ʲ binomial(n,j)(m²+jΛ²)ln(m²+jΛ²); common log units cancel. The massless moments are ln4 and ln(64/27). For the Gaussian window, y=1/(sΛ²) and folding y=(m/Λ)exp(u) gives 2mΛ K₁(2m/Λ), with massless limit Λ². The optional fixed-auxiliary-mass comparator was not used.

**Independent determinant variation.** Write X and B for the momentum-averaged traces of H″ and H′(p+q,p)H′(p,p+q). Remove the common Gaussian normalization (4πs)⁻². The regulated kernel before proper-time integration is

$$
\eta\left[X-s\int_0^1 d\alpha\, e^{-s\alpha(1-\alpha)q^2} B\right].
$$

The mass factor is e⁻ˢᵐ². The shear carries momentum in direction 3 and leaves the transverse momenta unchanged. The zero-momentum scalar first vertex is p₋²−p₊² with Gaussian squared moment 1/s², and the second vertex is p₊²+p₋² with moment 1/s. The curvature coupling contributes −ξq² to X. The first-order Dirac vertex for the squared operator adds qγ³(−γ⁺p₊+γ⁻p₋)/2. In the orthonormal vector operator, the spin connection adds q(p₊J₊₃−p₋J₋₃) and the linear Ricci term is traceless and of order q². The vector connection-square and Ricci seagulls contribute +2q² and −q². Their difference survives. The traces through q² are

| Block | X | B | η |
|---|---|---|---:|
| Real scalar | 1/s−ξq² | 1/s² | +1 |
| Full-spin Dirac | 4/s | 4/s²+q²/s | −1 |
| One-form | 4/s+q² | 4/s²+2q²/s | +1 |
| FP ghosts | 1/s | 1/s² | −2 |

At q=0 the seagull and bubble cancel pointwise, including the PV2 volume term. The Feynman fraction in the exponential generates the orbital q² term. For the Gaussian regulator the multiplier is applied once to total s. For a binomial regulator the product of the two shifted propagation factors is exp[−(m²+jΛ²)s] for the same j, which also weights the seagull. The numerical determinant route integrates its own fraction and proper-time kernel. The analytic heat-trace route uses finite log sums or the Bessel function. Precision spreads compare 24 and 43 decimal working digits; these are refinement differences. The Maxwell rows have zero physical mass. The reported Π(0) entries record the exact integrand cancellation. [Continuum response grid](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/continuum_response.csv)

**Gauge fixing.** For β>0 the weighted codifferential acts by δβ A=β⁻¹δ(βA). The exact one-form dφ/√λ corresponding to a normalized scalar eigenvector has longitudinal eigenvalue λ/ξgf. Primed determinants omit harmonic modes. With the normalized gauge average the longitudinal variable rescales by √ξgf; perform this normalization before applying the same cutoff to the real blocks. Its eigenvalue becomes λ and cancels one real ghost determinant. The residual scalar gives Γ=½Tr_T ln Δ̃₁−½Tr′ ln Δ₀. On the bare logarithm the normalization adds ½lnξgf per longitudinal mode. Applying identical fixed cutoffs to the unnormalized λ/ξgf and λ would change the regulated cancellation. The numerical test constructs the weighted gradient B=β⊥¹ᐟ²Dβ∥⁻¹ᐟ² on the archived 24-layer window, and tests the normalized vector quadratic form and regulated determinant at k=0,0.43 and ξgf=0.2,1,3. [Gauge measurements](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/gauge_normalization.csv)

**Spectral signs.** For the separated correlator C_TT(Q²)=∫dσ ρ₂(σ)/(Q²+σ), −½C′_TT(0)=½∫ρ₂(σ)/σ² is positive for nonzero positive measure with finite moment. In four dimensions −Δ_q evaluated at q=0 gives −8 times the Q² derivative. Thus the trace moment −∫x²⟨Θ(x)Θ(0)⟩c/96 equals −∫ρΘ(σ)/σ²/12. These statements apply to separated spectral terms with declared UV subtractions. Contact polynomials affect Π, and signed PV sums need not be reflection positive. For a free conformally improved massless scalar the separated trace vanishes by the field equation; trace contacts and the curved-space anomaly require their own treatment.

For the specified massive scalar density expand the integrand ρΘ/σ² in y=m²/σ. The coefficient of y, before 1/(8π²), is (1−36ξ²)/2. Integrate to an upper scale Λ² and discard the analytic UV terms. The logarithm in the trace route has coefficient h(1−36ξ²)/6. The full determinant gives h(1/6−ξ), leaving hξ(6ξ−1). At minimal and conformal coupling the differences vanish. At ξ=3/16 the full and separated coefficients are −h/48 and −17h/384, a difference +3h/128. The explicit ξR⟨φ²⟩/2 insertion contributes −hξ to the full coefficient and accounts for only one part of the comparison. For a four-component Dirac scalar trace mψ̄ψ the spin sum and two-body phase space give ρΘ=m²σ(1−4m²/σ)³ᐟ²/(8π²). With the same analytic subtraction the high-σ term m²/(8π²σ) in the trace integral gives +h/3 times m²ln(m²/Λ²). These signs alone do not fix an induced Newton constant. [SymPy residuals](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/response_sympy.json) · [Wolfram residuals](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/response_wolfram.json)

## Native DSG translation check

The raw and factorized operators use the same N=Lw/a site lattice, with periodic boundary rows, unit normalization a=1, and ma=0.5. The five biases and widths are the matched inputs. The raw potential samples the infinite-line kink. The periodic circle is a regulator, and the profile is not asserted to solve a discrete nonlinear field equation. The raw kinetic matrix is 2I−S₊−S₋. The factorized difference uses the ratios of neighboring positive, image-periodized samples of θ′. The bond annihilates this vector exactly in algebra. The first positive odd level and numerical residuals are in the CSV.

Method one diagonalizes the symmetric raw matrix and checks its eigenpair residual and overlap with the translation. Method two uses 65-digit arithmetic and a trial vector formed from θ′ of the infinite-line solution sampled on the same circle. It sums the squared forward differences across **all** bonds including the periodic one, then adds the diagonal potential expectation. The potential uses its rational expression in y, independent of the first method's trigonometric implementation. The quotient bounds the lowest eigenvalue from above. A quotient below −10⁻⁸Λ² excludes the entire requested interval without requiring an eigensolver.

In the continuum Qθ′=0. The raw kinetic symbol 4sin²(ka/2)/a² underestimates k², with local leading error −a²∂w⁴/12. On a smooth periodic trial profile this gives a negative leading expectation proportional to −a²∫|∂w²θ′|². Circumference and normal resolution control different errors. The native-lattice result cannot certify an auxiliary continuum extrapolation. The check is an operator-discretization diagnosis, with no inference of a dynamical continuum instability. [SymPy translation checks](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wall_sympy.json) · [Both numerical methods and all widths](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/translation_check.csv)
"""
    # Raw string keeps the LaTeX kernel unambiguous in the generated Markdown.
    table=["| H/a | Lw/a | Raw a²ω₀² | Rayleigh upper bound | Factorized a²ω₀² |",
           "|---:|---:|---:|---:|---:|"]
    for r in criteria:
        if r["Lambda_a"]=="1.0":
            table.append("| "+" | ".join([r["H_over_a"],r["Lw_over_a"],r["raw_e0"],
                   f"{float(r['native_Rayleigh_upper_a2']):.14g}",f"{float(r['fac_e0']):.5g}"])+" |")
    methods=derivation+"\n"+"\n".join(table)+f"""

The maximum continuum route difference is {residual:.5g} hΛ² and the maximum precision spread is {spread:.5g} hΛ². The maximum gauge determinant discrepancy is {gf:.5g}. The two CAS files agree on the zero residuals for {len(set(base)|set(extra))} named tests. Wolfram additionally contracts the four-dimensional Ricci block separately.

## Disposition

{status}

{scope}

The options are to record the native raw result as a diagnostic while retaining the Q_fac zero-mode gate, or to specify a separate h_w/a and convergence rule for a continuum diagnostic. Either choice changes how the requested native raw check is judged. The manifest covers only this stop record. [Findings](model_m_stage1e.md) · [Partial manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1e.json)
"""
    (REPORT/"model_m_stage1e_methods.md").write_text(methods)
    figure(data,c)


if __name__=="__main__":
    main()
