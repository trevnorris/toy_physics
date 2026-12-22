# Sprint 12N — Blind physics audit

**Two numerical physics bugs require correction.** The principal qualitative findings survive, including the Wilson current scaling, the Mehler polarization split, and the simplicial temporal deficit.

I audited the [script](research/substructure_gates/tier1/s12n_transfer_and_pv_current.py) and [saved results](research/substructure_gates/results/s12n_transfer_and_pv_current.json) against the mathematical identities, GPT Pro’s original calculations, and the S10N/S11N implementations at `f9cf578a7` and `0d4ca28e9`.

## 1. Gate 2C — Factor-of-two normalization bug

**Lines 1047–1069.** For one four-component Wilson Hamiltonian,

\[
P_\pm(k)=\frac{1\pm\hat h(k)}2,\qquad
\operatorname{Tr}_4[P_+(k')P_-(k)]=1-u(k')\cdot u(k).
\]

The script uses \(2(1-u'\cdot u)\), then applies another factor of two for the conjugate copies.

Independently, the single-real-scalar vacuum Hessian is

\[
E_B''=-\frac14\sum_{ij}
\frac{|B_{ij}-e_i e_j f_{ij}|^2}
{e_i e_j(e_i+e_j)}.
\]

Eight real scalars and the real-cosine Fourier weight \(1/2\) give an overall coefficient of **one**. The script uses two.

Consequently, **all five reported Gate 2C susceptibility columns are twice their correct real-cosine values**, including the broken control.

Corrected values at \(q=\pi/64\), obtained by rescaling the saved results:

| Quantity | D=4 | D=5 |
|---|---:|---:|
| \(H_{pp,B}\) | 2.07397422e−7 | 4.93256562e−8 |
| \(H_{pp,F}\) | 1.05697005e−7 | 2.60878230e−8 |
| Total | 3.13094427e−7 | 7.54134792e−8 |
| Total divided by \(q^2\) | 0.000129937809 | 0.0000312974663 |
| Broken control | 0.161942549 | 0.143158080 |

The \(O(q^2)\) symmetric response and finite broken-control limit survive. The broken control is a prescribed squared mismatch whose implemented weight also differs from its explanatory comment.

## 2. Gate 2B — Invalid D=5 spatial momentum

**Line 1241** passes the temporal momentum \(q=\pi/3\) into a four-site spatial box. Its allowed fundamental spatial momentum is \(\pi/2\).

The saved D=5 longitudinal stiffness `−0.008169044845015067` therefore does not represent the claimed finite-box Fourier Hessian.

Use `q_x` for this control. The original Wilson_Direct calculation gives `−0.008273528632850781` at the allowed momentum for the common-AP box. This remains a separate fixed-lattice control. The D=4 momentum is consistent.

## 3. Remaining gate findings

| Gate | Audit finding |
|---|---|
| **1A** | Heat coefficients, improvement signs, spatial-cutoff identity, covariant moment and dispersion bound agree. The step zero `0.22352558078077162` applies at \(\Lambda/m_0=20\). The vetoes retain their specified regulator assumptions. |
| **1B** | AP theta transformation, momentum insertion, Feynman shift and continuum normalization agree. Both four-space temporal ratios near 0.404 are supported. |
| **1C** | Transfer Schur complement, determinant normalization, Wilson stress contacts, extra poles and commuting bond conjugation agree. The D=5 shift/TT ratio `5.220241672760526` is supported. |
| **1D** | Threading phases, winding sign, quadratic derivative, four-term tilt decomposition and corner tadpole cancellation agree with the original calculations. |
| **2A** | Mehler determinant and symplectic trace normalization agree. The QR determinant factorization is algebraically correct. Column permutations invalidate the comment that accumulated \(V\) remains unit-upper-triangular. Its determinant magnitude is explicitly retained. |
| **3A** | Boson/fermion Lehmann split, finite common-cut profiles, spatial contact sign and complement expressions agree with S11N. |
| **3B** | Half-copy signed Hessian normalization is correct. The direct \(512\times512\) fermionic FD check reports absolute error `2.090739275630027e−8` at harmonic one. |

### Gate 2B qualifications

- Flat AP cancellation follows exactly from the reciprocal transfer eigenvalues. Physical periodic/AP cancellation approaches the vacuum limit exponentially with the transfer gap \(E_{\min}\).
- Fixed-sum lapse redistribution and commuting pure shifts give the expected nulls. The nonparallel calculation uses one representative transverse momentum and amplitude `0.06`, despite the comment specifying `0.05`.
- The fixed-mass Mehler oscillator changes the time-dependent bosonic response because its oscillator impedance differs from the discrete Wilson kernel’s \(B\sinh E\). The quadratic response depends on \((\partial_h E)^2\), which distinguishes the two polarizations.
- The Mehler ratios `0.8927367910533752` and `0.8269250377436728` are consistent with this mechanism. At D=5 with four transverse grid points, \(\sin^2 k_i=1/2\) makes the plus-channel first frequency derivative vanish. The resulting Mehler/Q_B agreement is a grid artifact.
- Exact Q_B polarization equality requires matched temporal boundary conditions. The actual periodic/AP ratios are `1.0067549946510848` and `1.00274699320621`. The chart discrepancies of approximately 0.615% and 0.725% remain genuine finite-slice residuals. Both spatial trace responses are positive.

### Gate 3 qualifications

The four-mass sign is correct:

\[
P_4(s)=e^{-sm_0^2}(1-e^{-sm_0^2})^3>0.
\]

The first three mass moments cancel exactly, removing the four-spatial-dimensional \(m^4/\Lambda\) continuum tail and leaving \(O(m^6/\Lambda^3)\).

The continuum component split is truncated at \(K=18\) and \(11\), respectively. The entries labeled `"inf"` capture `0.9942148675402044` and `0.8362174141997627` of the exact total. **Only the combined continuum target is evaluated to infinite momentum.**

Matched-mass complement restoration reaches `14.06897752714969` and `14.164457455136217` times the matched four-space target at 320 sites. This supports the blowup diagnostic under the specified complement prescription.

The elongated mesh and three harmonics provide finite-momentum evidence. They cannot establish the asymptotic susceptibility limit. Gate 3B reports the signed Hessian, whereas Gate 2C reports its negative.

## 4. Numerical verification limits

The saved three-mass temporal and spatial totals agree with S11N within `1.3877787807814457e−17` and `6.661338147750939e−16`. The six shared linear-lapse totals agree within `1.926583892419842e−14`. I found no hardcoded measured outcomes or unexplained script-versus-JSON discrepancies.

Automatic approval failed for the guarded numerical rerun with `approval request failed`. I therefore used analytic derivation, archived numerical cross-checks and saved-result arithmetic. A fresh independent solver execution remains unverified. No files were changed or committed.

**Required fixes:** correct the Gate 2C real-cosine normalization and projector trace, and use the allowed spatial momentum for the D=5 longitudinal control.

PHYSICS BUG FOUND