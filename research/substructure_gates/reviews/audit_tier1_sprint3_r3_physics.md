# Overall verdict — PHYSICS BUG FOUND

S3A passes within scope. S3B still overclaims dynamical convergence. S3C correctly reports a partial failure, and the proposed stationarity explanation remains unverified.

## S3A-r3 — PHYSICS SCOPED CLEAR

- Correct DFGK transformation and factorization \(V=S^2-S'-2A''\), with maximum discrepancy \(2.22\times10^{-16}\). The wrong-sign control fails appropriately.
- Two-sided AdS WKB integration is correct. At \(W=40\), \(S_L=563.43\), \(S_R=156.64\). Right-hand escape dominates. Strictly, the matching offsets are evaluated at \(\pm36\), since the script samples \(0.9W\). These are tail actions, not precision resonance widths.
- The resonance classification is justified by the gapless asymptotic continuum, \(m_0^2=0.01725975\), and core probability \(0.9217\).
- All 73 valid spin-imbalance shots over \([0.48,0.7995]\) retain positive mismatch, minimum \(0.118453\). The widened numerical kill stands within that window.

## S3B-r5 — PHYSICS BUG FOUND

- **Detailed balance passes.** Correct uncapped Metropolis signs, reversible reflections, commuting flux proposals, and palindromic composition. However, at fixed beta the outer overrelaxation passes cancel **between successive sweeps**. The kernel is a conjugated Metropolis/flux kernel, so claims of non-cancelling acceleration are unwarranted.
- Cold/warm \(Q=0\) agreement is credible for the measured observables. Plaquette difference \(0.00025\), helicity difference \(0.02982\) (approximately \(1.4\sigma\)), monopoles zero. The \(e^{-345}\) estimate describes the cold uniform insertion cost, not a measured equilibrium tunneling rate.
- Padding ratios \(0.9982\) versus \(1.4288\) support localized helicity. The unconditional eigenvector jackknife is fixed. The padded energy \(0.60475\pm0.10313\) remains \(2.35\sigma\) below the free benchmark.
- **Decisive failure:** the wide wetting start is still shrinking, \(10.912\rightarrow9.675\rightarrow8.853\), while the narrow start settles near \(8.259\). Their final separation is \(0.5939\), and the wide residual gradient is \(0.2881\). The last displacement exceeds the remaining inter-start separation. The 1D approximation converges independently to \(8.4363\), but cannot establish live coupled convergence. The controls support gauge stabilization. The claimed converged two-sided dynamical lock is premature.

## S3C-r3 — PHYSICS BUG FOUND

- Common eight-twist potential, re-minimization, wall and EM calculations are genuinely consistent. Near coexistence, the strict plateau passes **only at \(c_2=0.25\)**, with six consecutive sites and slope ratio \(0.0064\).
- Eight-twist \(Z_M/Z_L=22.203\) and \(140.099\). All three 32-twist averaged bosonic stiffnesses are positive at \(c_{\rm sat}=4\). Pure-gauge residual \(-2.34\times10^{-13}\) and broken-diamagnetic response \(-0.008669\) pass convincingly.
- **Exact stationarity remains unresolved.** All four direct checks exceed \(10^{-5}\), ranging from \(1.198\times10^{-4}\) to \(1.811\times10^{-4}\). The energy residuals pass, including eight-twist \(\Delta_M=-4.377\times10^{-7}\). Assuming \(V''=85\) would indeed imply \(|\delta\phi|=1.99\times10^{-6}\), but neither that curvature nor the phase attaining the maximum gradient is established by the saved results. The AP5 finite-volume shift of \(-2.35497\) also remains substantial.

The saved `PARTIAL_DISORDERED_COEX_OR_EM_FAILURE` verdict is **correct**. Exact triple coexistence cannot yet be certified. The EM and scoped plateau findings survive independently.