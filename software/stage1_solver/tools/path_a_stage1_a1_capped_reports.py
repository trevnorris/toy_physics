"""Write final capped reports from saved evidence; run guarded, emit first."""
import json,hashlib
from pathlib import Path
import mpmath as mp
mp.mp.dps=110
D=Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data');R=Path('software/stage1_solver/reports');S=Path('_scratch/path_a_stage1_a1')
data=json.loads((D/'capped_final_assessment.json').read_text())['coverage']
cut=json.loads((D/'r3_scalar_cut_final_assessment_mesh65536.json').read_text())
diffs=[abs(mp.mpf(row['five_eta_difference'])) for row in cut['time_comparison_summary']['available_comparisons']]
inputs={'capped_assessment':data,'cut_comparison_summary':cut['time_comparison_summary'],'cut_kernel_comparison':cut['kernel_comparison']}
print(json.dumps({'key':'report_operands','value':inputs}),flush=True)
summary={'comparison_root_count':sum(r['reference_candidates'] for r in data['capped_complex']),'locally_certified_upper_nonreal_poles':sum(r['locally_certified_nonreal_poles_upper'] for r in data['capped_complex']),'cut_Bromwich_maximum_absolute_difference':mp.nstr(max(diffs),85),'time_mesh_maximum_absolute_difference':mp.nstr(max(mp.mpf(r['mesh_difference']) for r in data['scalar_time']),85),'time_order_maximum_difference':mp.nstr(max(mp.mpf(r['order96_144_difference']) for r in data['scalar_time']),85)}
print(json.dumps({'key':'report_summary','value':summary}),flush=True)
(D/'capped_report_summary.json').write_text(json.dumps({'operands':inputs,'summary':summary},indent=2)+'\n')
short=f'''# Path A Stage A1 — completed within the user-authorized scope cap

Immutable baseline **`73289231ef96283fe8917db301374f5c97aece05`**, branch `ledger-v3-rebuild`. Papers 1–5 remain pinned at `356445e1`, `ba1431e7`, `54b09766`, `b1f8de4b`, `4a771f08`. No preregistration exposure or new commit.

Independent derivations give **300 zero tensor differences** and **38 zero dimensional residual vectors**. Both portals and the bilayer Sturm verifier have clean Wolfram checks. The physical P2 proper-time result is the authorized negation of the preserved positive-integral output.

The R2a/R2b2/R2b3 census contains **44 physical-sheet and 776 oriented, threshold-labeled adjacent-sheet nonzero poles**, with residues and six-momentum omega catalogs. Spectral, dispersion, static and causal time-domain controls are retained; degenerate origins and infrared divergences are explicit.

For sharp windows, **128 preparation/channel families** have poles with unbounded positive Im(omega). This obstructs an ordinary retarded inverse of finite exponential order. All **16 R1 inner catalogs** are reconciled. Large annuli are retained through **pop06**, which was already active at the cap; **pop07–pop15 were not launched**. No finite list is presented as the infinite sharp spectrum.

R3-smooth scalar spin 2 has a physical-sheet classification across **30 preparations: 6 Euclidean poles and no nonreal poles**. Separate local certificates include **18 Euclidean poles** across the broader channel set and a scalar spin-zero complex pair. The capped ε=0.1 Dirac/PathB/Mix1/Mix2 search completed **10 population/channel cases**, yielding **{summary['comparison_root_count']} comparison roots** and **{summary['locally_certified_upper_nonreal_poles']} locally certified upper-half-plane poles** in these new searches. Its rectangle is Re z/κ²∈(−80,200), Im z/κ²∈(0.05,64); it is **not an exhaustive rectangle or global census**. Euclidean/static summaries preserve that distinction.

The scalar spin-2 retarded calculation covers **6 momenta × 3 positive times × 2 spectral meshes**, with four inversion orders and an independent spectral-cut comparison. Negative-time support vanishes by the exact causal construction. Numerical differences and Abel-extrapolation limitations are recorded separately. The twelve refined smooth scalar static cases are retained. The final sharp static cap is **r0–r12**; **r13–r16 are stopped**. The ε=0.01 spin-zero boxes have counts **3 at R=50** and **6 at R=100**; **R=200 is incomplete**. Euclidean poles receive no decaying Yukawa prescription.

The tightest one-loop portal boundaries are approximately **4.916456008728304×10⁻⁷ (P1)** and **1.757498720101166×10⁻⁷ (P2)**; full recorded digits and regulator dependence are in the methods and tables. These are perturbative boundaries, not all-orders bounds.

Read [methods](path_a_stage1_a1_methods.md), [sealed manifest](../../../research/pde_ledger_v3/_measurements/path_a_stage1_a1.json), and [inspected figure](figures/path_a_stage1_a1.png). The manifest supplies every run, limits record, sampled/kernel memory peak, swap observation and artifact hash. Remaining outside the authorized cap: a global/adjacent R3 atlas, all-population bilayer time grids and further static grids. No clearance verdict, commit, push, review or Stage A2 work.
'''
methods=f'''# Path A Stage A1 methods — final user-capped coverage

## Baseline and scope

Baseline `{ '73289231ef96283fe8917db301374f5c97aece05' }` on `ledger-v3-rebuild` is unchanged. Original commit/tree pins for Papers 1–5, Stages 1A–1E and B1–B3 are embedded verbatim in the manifest. The three forbidden preregistration documents were not opened, searched or diffed. No paused R4, blind R3 research, Stage A2, Paper 6 or galactic-scale calculation was undertaken. “R3” below denotes only the specified bilayer regulator. No external scientific source was consulted; runtime libraries and guard OS accounting are infrastructure.

The user's final cap supersedes the original demand for a global all-population bilayer atlas. It retains the scalar spin-2 time/cut comparison; finite physical-sheet checks for Dirac, PathB, Mix1 and Mix2 at ε=0.1; active annuli and static refinements; and final accounting. No new large-annulus catalogs were launched after the cap. Completed pop00–pop05 are retained, as is pop06, already running when the cap arrived. Pop07–pop15 large annuli were not launched. All 16 earlier inner catalogs remain available. Two obsolete finite-box jobs were stopped only after explicit user authorization; their partial counts are not promoted to completed contours. Suspended expansive queue controllers were not resumed. The final immediate-wrap-up instruction additionally stopped exactly five long-tail jobs: sharp_static_pop02_resume_r13, r14, r15, r16, and r3_finite_mass_enclosed_eps0p01_s0_fr. Sources, partial outputs and original guard records remain untouched. For the latter, the completed upper-half-plane boxes have counts 3 at R=50 and 6 at R=100, each on Re z/κ²∈[−R,R], Im z/κ²∈[1,R]. R=200 was stopped partway through; it has no completed count. `final_scope_cap.json` and the termination receipts record this final scope.

Fresh run names and prelaunch hashes preserve every original, failed and superseded attempt. Completed original portal, SymPy and spectrum jobs were not replayed. The final manifest lists raw artifacts, exact commands, guard receipts, input hashes and independent verification sources. Some early resumed jobs did not enumerate every transitive helper individually; available pins are evidence, not a retroactive claim of complete dependency attestation. Prior reports/figures/manifests remain archived. No review or clearance verdict was assigned.

## E2 conventions, dimensional audit and independent routes

Substrate time t, x0=ct, signature (+---), opposite-standard Lorentzian curvature, z=(ω/c)²−k² and Q²=−z are used throughout. With h=ħc/(32π²), K2=z(A/2+z C_nl(−z)), K0s=z(−A+6z B_nl(−z)), K2_E=−K2(−Q²), K0s_E=K0s(−Q²). The flat a0 tadpole is subtracted at total vacuum density zero. No adjustable UV counterterm, deleted pole or Yukawa prescription is added.

For f(u)=∫₀¹ exp[−α(1−α)u]dα, the independent covariant constructions give:

```
scalar FW = (6f+u−6)/(12u²)
scalar FR = [144fu²ξ²−72fu²ξ+9fu²−144fuξ+36fu+60f+144uξ−26u−60]/(288u²)
Dirac FW  = −(3fu+12f−u−12)/(6u²)
Dirac FR  = −(3fu+30f+2u−30)/(36u²)
Maxwell FW= (3fu²+12fu+12f−10u−12)/(12u²)
Maxwell FR= −(3fu²+12fu−60f−22u+60)/(144u²)
```

`bv_sympy.json` and `bv_wolfram_clean.json` retain exact small-u and large-positive-u expansions and the identity 2u f′+(1+u/2)f=1. Large-positive-u expansions are not silently extended across complex Stokes sectors. Local coefficients are:

| Bundle | A1 | bW | bR |
|---|---:|---:|---:|
| Scalar | 1/6−ξ | 1/120 | (ξ−1/6)²/2 |
| Dirac | 1/3 | 1/20 | 0 |
| Maxwell plus FP ghosts | −2/3 | 1/10 | 0 |

The flat-space route expands all ten symmetric metric vertices, connections, curvature endomorphisms, bubble/contact terms and volume subtraction in the densitized flat-L2 operator. Gaussian moments and longitudinal contractions are computed before comparison. `tensor_compare.json` records 300 exact zero differences between independent 10×10 tensor constructions, including the Ward contractions and Barnes–Rivers projections. `parent_audit_sympy.json` and its clean Wolfram counterpart give 38 zero (M,L,T,Q) residual vectors, including the authorized portal normalization and bilayer factorization. M_bulk has inverse-length units. Earlier parser and mass-unit attempts remain history.

## Regulators, populations and real-axis kernels

The 16 mass/coupling preparations implement all seven fixed populations. Four 4D windows are compared: R1 sharp, R2a PV, R2b n=2 and R2b n=3. For r=m²/Λ², gravity PV masses squared are r,2,4,6 and weights are 1,−(r−4)(r−6)/8,(r−2)(r−6)/4,−(r−2)(r−4)/8. The first three mass moments cancel exactly. Smooth windows are binomial mass-shift sums. Physical and regulator thresholds are labeled separately.

`kernel_algebra.json` derives the β-polynomial logarithmic primitives. I0(x)=E1(x), I1(x)=exp(−x)−xE1(x) for sharp proper time; PV/smooth use −ΣC log x and ΣC x log x. `euclidean_analytic.json` contains 64 preparations × 97 momenta across Q²/Λ²=10⁻⁶…10⁶ at 70 decimal working precision. Analytic refinement supersedes the preserved cancellation-prone double-precision pilot. A sampled sign grid alone excludes neither tangential nor complex roots. `sharp_axis_completion.json` establishes nine nonzero R1 Euclidean poles across 32 channels.

The bilayer uses the authorized Friedrichs problem, exact zero mode and compact support. Each positive scalar level has multiplicity one, each positive Dirac level multiplicity two, and each positive vector level is Proca (Maxwell bundle plus one minimal scalar); zero-mode multiplicities are as specified by the user. The independent 64/128/256-cell Wolfram Sturm verifier reuses completed dense cases and finishes with zero messages. The failed dense attempt remains untouched.

The smooth KK tail is algebraic after proper-time integration. It is never replaced by the sharp exp(−λN) criterion. Step-potential min–max brackets, Pruefer bounds and shortened-interval trial spaces give complete infinite-tail enclosures; 8192-cell interval serialization and transfer-sign audits underlie local continuum certificates. Separate saved 16384/32768/65536-cell estimates give two Richardson comparisons and 2048 positive modes. Infinite comparison tails use quadratic spectral determinants with explicit bounds. Estimated eigenvalues, mesh differences and rigorous spectral intervals remain distinct objects. All three thicknesses and both leaflet windows have saved full-population kernel grids.

## Complex census and sharp-window obstruction

R2 uses interval homotopy, exact local logarithmic primitives, explicit bank detours and convergent exterior expansions. `r2_outer.json` gives 439 distinct exterior certificates plus nine aliases, with largest radius 1048576. `r2_labeled_catalogs/` contains 44 physical and 776 oriented adjacent nonzero pole records; opposite bank orientation is obtained by conjugation. Adjacent sheets are labeled by their crossed threshold prefix. The origin and its monodromy are recorded separately in `r2_ir_monodromy_audit.json`. Root/residue boxes and all six ω(k) values are retained. Fresh explicit interval conjugation preserves the earlier failed script. `bank_identity.json` and `bank_comparison.json` reconcile independent cut-bank residues.

For R1 and R3-sharp, `sharp_all_domains.json` establishes 128 physical-sheet large-index families with unbounded positive Im ω at every fixed real k. An ordinary Bromwich inverse of finite exponential order therefore lacks a contour right of all singularities. An ordinary real-support spectral representation is also obstructed by the nonreal physical poles. No artificial causal prescription is assigned. `sharp_adjacent_families.json` adds 29 oriented R1 families and three aliases; `sharp_vertical_exhaustion.json` covers 157 distinct vertical families. R1 real-sector bounds cover 61 distinct channel/sheets. Full bilayer real-sector bounds retain the unbounded tower by splitting its masses and bounding both portions; `exterior_join_assessment.json` records positive independent margins.

All 16 R1 inner catalogs are reconciled, including independent residues. Larger annuli through pop06 use finite Schwinger expansions with full algebraic/exponential remainders. Independent Wolfram comparisons and geometric joins are separately identified; unverified boundary additions are not inferred from other preparations. `sharp_join_serialization_assessment.json` records outward decimal padding and the positive physical tail margin after a serialization-only discrepancy. The user capped further high-radius enumeration; the infinite-family obstruction does not depend on finishing those extra catalogs.

Sharp bilayer outer-count pilots use five-arc keyholes. At ε=0.1, massless minimal scalar spin 2, radii 8192 and 16384 give counts 652 and 1304; spin zero radii 8234 and 16468 give 654 and 1310. These counts are distinct from complete coordinate catalogs. Threshold-sign ambiguities remain conditional in cases where unresolved. No global adjacent bilayer atlas is claimed.

## Smooth bilayer finite scope

`r3_real_circles8192_eps*.json` contains 18 local Euclidean-pole certificates with full KK uncertainty. `r3_pole_refined8192_eps0p1_s0_fr_n5.json` separately encloses a scalar spin-zero complex pair. Its comparison center is 91.868446103486047170080625200691399154270405300562572344235766588463998570448943207 + 10.98296045805735604592490861586570457553046179628415561700229958476257592905848342423 i; the certified radius is 0.7321973638704904030616605743910469717020307864189437078001533056508383952705655616156. Decimal centers are estimates, not exact coordinates. Broad residue intervals are retained without inventing a sign.

The positive scalar spin-2 Stieltjes construction classifies 30 preparations: six ξ=1/12 Euclidean poles and no nonreal physical-sheet poles. The conformal origin is separately degenerate. This result does not transfer to spin zero or mixed populations. Exact response/dispersion identities have independent CAS checks. The Dirac finite-axis and exterior proofs settle six mass/thickness Euclidean axes; 324 independent reference values lie in their saved intervals. They do not establish complex absence.

The final capped search uses ε=0.1 and both channels for Pop-D at masses 0 and 0.1, PathB, Mix1 and Mix2: ten cases. Each uses 24 fixed secant seeds, Re z/κ²∈{{−48,−8,8,32,80,160}}, Im z/κ²∈{{0.25,2,8,32}}, and saves candidates only in (−80,200)×(0.05,64). Failed seeds and real/outside candidates are retained. The complete reference tail and separate continuum uncertainty remain present. Candidate-local nested circles use exact Log argument increments, derivative/Taylor bounds and a full-continuum Rouche inequality. A failed enclosure is unresolved; it is never a zero count. Independent 180-digit Wolfram moment recurrence/direct quadrature checks H and H′ with zero messages. Results are in `capped_complex_*.json` and `capped_final_assessment.json`.

The ten searches yield {summary['comparison_root_count']} nonreal comparison roots and {summary['locally_certified_upper_nonreal_poles']} newly certified upper-half-plane continuum poles. These totals are preparation/channel records, not deduplicated universal states. **No exhaustive absence statement covers the seed rectangle, |Im z|≤0.05 strip, unbounded exterior or R3 adjacent sheets.** No additional thickness search was launched under the cap. Existing three-thickness real-axis and static results remain available.

## Spectral, static and real-time observables

Cut densities use ρ=−Im(1/K)/π on the exact upper bank, with exact threshold square roots; a finite imaginary offset is not identified with the cut limit. All R1/R2 population grids, smooth bilayer grids and twelve sharp bilayer mass/thickness grids are preserved. Independent sharp cut-sign primitives include the Proca and paired-Dirac levels. Positive cut density alone does not imply an ordinary Kallen–Lehmann representation when complex physical poles remain.

R2 dispersion/static calculations cover 48 preparations. The 504 closure comparisons in `response_reconciliation.json` have maximum relative difference 2.488213375397361705058824317184582248207316897150987683077938897124965673797465e−54, an observed agreement rather than a quadrature theorem. A=0 conformal origins and infrared-divergent static cases remain unsplit. With G=c⁴/(16πA), Phi/(−GM/r)=A(2P2+P0)/3 and Psi/(−GM/r)=A(P2−P0)/3. The sign of A is retained. Euclidean poles imply oscillatory/boundary-prescription-dependent transforms; no decaying Yukawa form is assigned.

All twelve smooth scalar mass/thickness static refinements are saved. An independent 100-digit audit exposed cancellation in earlier high-Q samples; their history is preserved. The replacement integrates positive Einstein moments and uses the exact identity q²C=2q[(p0+p2+p4)e1−p0 ec+p0 D−p2 J0−3p4 J2]. The actual local term is retained. Separate interpolation, Gauss, Euler and mesh controls are recorded in `static_stable_assessment*.json`; none is advertised as a rigorous total potential error. The retained sharp static calculation covers only radius indices r0–r12 after the final immediate-wrap-up cap, rΛ=0.1…10^(5/4). The original MemoryError is preserved; fresh jobs evaluated missing orders and reused completed orders plus saved 70-significant-digit analytic pieces. The user then explicitly stopped r13–r16; their partial outputs do not establish completed potentials. No expansive new grid was launched. `sharp_static_pop02_final_capped.json` assembles only the completed r0–r12 outputs. The capped mixed/Dirac static summary reports saved Euclidean data and poles; it does not fabricate numerical potential grids. The PathB and Mix1 Euclidean poles remain explicitly prescription-dependent.

All 48 R2 causal time calculations include convolution quadrature and Bromwich controls. Exact origin terms are restored with the independently checked z⁻¹, z⁻² and z⁻³ inverse transforms. Failed long-time de Hoog/quadosc convergence attempts remain historical. Eight selected Fourier–Euler/cut comparisons agree within 6.822813934562660163867803242747840571714643076947861326174737171008533041132227376884e−24. This is selected numerical evidence, not a uniform time-domain theorem.

The retained R3-smooth pilot is massless minimal scalar spin 2 at ε=0.1, k/κ={{0.01,0.1,0.5,1,2,5}}, tcκ={{1,3,10}}, with spectral meshes 32768/65536 and de Hoog orders 48/72/96/144. G has units c/(hκ³). Its exact origin term is −R0 sin(kt)/k; thus the long-wavelength poles propagate at ±ck. Negative-time response vanishes by the causal Stieltjes construction, not by numerical clipping. No finite samples establish an all-time decay rate. The scalar spin-2 analytic classification supplies its absence of nonreal physical poles; spin-zero and mixed channels do not inherit that result.

The independent cut calculation uses exact banks, threshold panels, Gauss orders 12/24, the complete quadratic KK tail and Smax=10⁶. It uses Abel factors exp(−η√s), η={{0.08,0.06,0.04,0.03,0.02,0.01}}, with explicit omitted-tail component bounds. Finite η is not the original response. Several polynomial η→0 extrapolants are compared; no rigorous extrapolation-remainder claim is made. Nine independent high-precision cut nodes give maximum relative kernel difference {cut['kernel_comparison']['maximum_relative_difference']}; the long-double high-s arithmetic is not described as high-digit accuracy. Weighted dispersion closure retains the positive omitted-tail bound; the minimal scalar total unweighted spectral weight diverges.

Against the refined mesh, the maximum absolute five-eta cut/Bromwich difference is **{summary['cut_Bromwich_maximum_absolute_difference']}**. The maximum spectral-mesh response difference is **{summary['time_mesh_maximum_absolute_difference']}** and maximum order96→144 difference is **{summary['time_order_maximum_difference']}**. These are separate controls; there is no rigorous total response-error bound. Full rows, units and all other extrapolants are retained in `r3_scalar_cut_final_assessment_mesh*.json`.

## Portal normalization and bounds

Both portals use the authorized full dispersive operator, α_bulk=1 and masses M_bulk/Λ={{0,0.1,1,10}}, with α_bulk=0 covariant null controls. Portal PV pairs are (20,40),(40,80),(80,160),(160,320), weights 1,−(M2²−Mbulk²)/(M2²−M1²),(M1²−Mbulk²)/(M2²−M1²). Gravity's three-regulator set is separate. Proper-time cutoff ratios are 1,2,4,8; P1 uses s1+s2≥Λpt⁻² and P2 regulates the full gauge-covariant operator. P2 vertices/seagulls verify zero photon mass and the Ward identity. The one-loop photon shift is (δZB−δZE)/2; P1 uses Zs−Z0.

The physical P2 sign is ΓE=+ħc Tr ln P=−ħc∫ds/s Tr exp(−sP). The preserved positive-integral output is negated exactly, as authorized, without replay. Independent Wolfram uses the physical sign directly. All 64 portal boundaries are in `response_reconciliation.json`; all four P1 proper-time masses have clean one-dimensional Wolfram quadrature after the authorized stop of the failed two-dimensional job. Working precision is not an interval quadrature-error claim.

For a saved coefficient d, Δc/c=d g_bulk²+O(g_bulk⁴), so the one-loop strict boundary is |g_bulk|<sqrt(10⁻¹⁵/|d|). The tightest P1 coefficient is 0.00413709682130466761793556884763994519900003543606442978788235 (mass 0, PV160/320), giving **|g_bulk|<0.000000491645600872830425285727526237882477041336834043076348404772**. The tightest P2 magnitude is 0.0323750140204156675988176312497069889463261660724737255041686 (mass 0.1, PV160/320), giving **|g_bulk|<0.000000175749872010116598276747852553179371738676517062671458267607**. Regulator dependence is retained. Formal large-coupling boundaries do not establish perturbative or all-orders control.

## Guard accounting, artifact integrity and stopping

All symbolic, numerical and plotting work used `scripts/s11c_guarded_run.py --pool`, per-job memory caps, zero swap and no requested wall/CPU/inactivity deadlines. Accepted independent Wolfram jobs ran serially with tasks-max64, no warning suppression or allowlist, explicit list braces for multiple AssociateTo rules, and read-only $MessageList. Historical failed jobs can contain messages; they are identified individually and never counted as clean checks. Python audits that reused the serial resource lane are not called Wolfram jobs.

The sealed manifest contains full guarded-run records, limitsVerified values, sampled peaks, recorded kernel HWM, swap observations, original prelaunch pins, current input comparisons and SHA-256 hashes of generated artifacts. Missing launcher outcomes remain missing: terminal child evidence and explicit service-state reconciliation do not manufacture a clean launcher exit. Per-job inherited RLIMIT_CPU was not individually attested. Every displayed result is linked to saved raw output and its producing command. Final figure inspection is tied to its exact bytes.

Completion is **within the final user-authorized cap**. The original unbounded all-population R3 atlas, broader bilayer real-time grids and additional potential grids remain outside that final scope. The induced metric response is a possible sector input to Newtonian gravity; it does not derive production-model draining-mouth 0PN free fall. No commit, push, review, gate verdict or Stage A2 work follows this seal.
'''
archive=S/'report_snapshot_final_before_write';archive.mkdir(exist_ok=False)
for name,text in [('path_a_stage1_a1.md',short),('path_a_stage1_a1_methods.md',methods)]:
    target=R/name
    if target.exists():(archive/name).write_bytes(target.read_bytes())
    target.write_text(text)
(archive/'hashes.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in archive.iterdir() if p.is_file()},indent=2)+'\n')
print(json.dumps({'key':'report_artifacts','value':{'short':str(R/'path_a_stage1_a1.md'),'methods':str(R/'path_a_stage1_a1_methods.md'),'short_word_count':len(short.split()),'source_summary':str(D/'capped_report_summary.json')}}),flush=True)
