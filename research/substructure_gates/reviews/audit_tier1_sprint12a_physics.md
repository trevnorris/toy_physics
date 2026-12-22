# Blind physics audit — Tier-1 Sprint 12A

**Two substantive mathematical defects invalidate the claimed rigorous squeezed pressure windows.** The polar-harmonic gauge construction and the bent-hop fermion variance identity survive the analytic audit.

Audited [script](research/substructure_gates/tier1/s12a_active_bulk_bracket.py) and [saved results](research/substructure_gates/results/s12a_active_bulk_bracket.json) against working-tree base `0d4ca28e9`. Neither S12A file is committed at that revision.

## 1. Critical — Gate 2B matching states are nonorthogonal

[Lines 918–1031](research/substructure_gates/tier1/s12a_active_bulk_bracket.py#L918)

Consider one elementary square with cyclic vertices \(0,1,2,3\) and opposite-edge matchings

\[
M=(01,23),\qquad N=(12,30).
\]

Both can produce particles at \(0,2\) and holes at \(1,3\). Their electric translations differ by precisely one plaquette circulation \(c_p\). Consequently,

\[
\langle T_{\delta_M}\Psi_g|T_{\delta_N}\Psi_g\rangle
=\langle\Psi_g|T_{c_p}|\Psi_g\rangle=\eta_p>0.
\]

The fermionic spin contraction also survives. Using the script's Clifford representation, the exchange sign cancels the sign from \(\operatorname{tr}[(M_\mu^\dagger M_\nu)^2]=-2\). Each alternating charge orientation contributes \(1/8\).

For normalized link-pair creation states at \(t=1\), I obtain

\[
\boxed{\langle M|N\rangle=\eta_p/4.}
\]

The same plaquette's magnetic matrix element is

\[
\langle M|-\beta\cos\Phi_p|N\rangle
=-\frac{\beta}{8}(1+\eta_{2p}),
\]

where \(\eta_{2p}=\langle\cos(2\Phi_p)\rangle\).

This directly contradicts the electric-support orthogonality assertion at lines 968–970. Even the uniform two-matching sector has a modified normalization. On \(Q_4\), its unnormalized squared norm becomes \(400+12\eta_p\), owing to the 24 elementary squares.

**Consequences**

- The \(Q_4\) and full-lattice projected Hamiltonians require the actual Gram matrix and cross-matching energy terms.
- The combinatorial inequality, binomial identity, minimizing \(p\), and finite-volume floor estimate are algebraically correct for the surrogate tridiagonal matrix.
- Their applicability to the physical variational state remains unproved. The reported gains `0.31352899743626184` and `0.5365877026973727` per site cannot currently certify pressure bounds.

The single-link norm \(v=1\), excitation cost \(z=5.3125\), and zero electric cross term for a **fixed** translation are correct. The tree-dressed tiled square has a consistent additive construction. Substitution of a lower bound for its closing-link overlap requires a separate monotonicity argument.

The matching count is **41,025**, consistent with the saved coefficient vector. The script header incorrectly says 31,177.

## 2. High — Gate 3A uses incorrect fourth moments

[Lines 1036–1139](research/substructure_gates/tier1/s12a_active_bulk_bracket.py#L1036), [JSON measurements](research/substructure_gates/results/s12a_active_bulk_bracket.json#L704)

Writing \(u=8+X\), independent momentum components give

\[
E[X^2]=8,\qquad E[X^4]=4(6)+6\binom42(2^2)=168
\]

for \(L\ge5\). At \(L=4\), the fourth central moment increases by eight.

| Moment | Proof assumes | Correct | Saved measurement |
|---|---:|---:|---:|
| \(E[u^4], L\ge5\) | 7320 | **7336** | 7336 |
| \(E[u^4], L=4\) | 7328 | **7344** | 7344 |

The correct lower-quadrature interior-node polynomial for \(L\ge5\) is

\[
q(u)=u^2-\frac{125}{7}u+\frac{509}{7}.
\]

The code hardcodes \(123/7,\ 491/7\). Its polynomial minorant check cannot validate the expectation computed using incorrect moments.

The saved `1.381546482405576` lower bound and `7.394280014618588` ceiling therefore lack their claimed four-moment proof. The three-moment construction is correct.

## 3. Remaining gate findings

| Gate | Physics assessment |
|---|---|
| **1A–1E** | Rotor normalization, two-tail Schur correction, polar square completion, open-loop scaling, charged-square Gauss shifts and affine chord inequality check out analytically. The archived core exclusion is conditional on the stated S11 parameters. Saved minimum operator mass `468.3519074679651` exceeds `392.6195866140589`. |
| **2A** | Correct rank \(3(V-1)\), electric bound \(3h/(\beta\alpha)\), and overlap exponent \(-\alpha h/8\). For dual variable \(y\), \(j=y\cdot c_p\in\mathbb Z\). Completing the dual Gaussian square bounds \(E[\cosh(4\pi^2j/s)]\le e^{2\pi^2/s}\), yielding the implemented odd-flux correction. Monotonicity in \(h\) holds. The saved \(L=24\) pure-gauge bracket survives. |
| **2D control** | Rank three and \(h=1+1/\sqrt2\) are correct. The saved large-\(\alpha\) control correctly exposes the missing overlap correction. The implementation enumerates \(29^3\) states, despite the docstring saying \(17^3\). This is a truncated numerical check. |
| **3B** | The 24 bent endpoints contribute \(12t^4-6t^4\langle\cos\Phi_p\rangle\). Straight two-hop products vanish by Wilson nilpotency. The KM extremizer and interval denominator enclosure are correct. At \(d=2.5,t=1\), \(V_2=56,\ u_1=8.5,\ p_{\max}=7/135\). Line 1380 incorrectly says \(12a^4\), while the executable calculation correctly uses \(6a^4\). |
| **3C** | Each link occurs in 15 central and 90 peripheral cluster positions. The \(60V/20=3V\) normalization and kinetic coefficients are correct. Diamagnetism supports zero offset. Finite-cutoff ED gives an upper approximation to the ground energy, so cutoff agreement alone cannot certify the infinite-rotor lower bound. |
| **3D** | The activation and harmonic slab formulas are consistent as diagnostics. The free-fermion small-\(x\) square-root coefficient at line 1448 should be \(1/d\), not \(2/d\). The assumed crossover thresholds do not establish interacting exterior confinement. The profile ends at \(x(12)=0.008163265306122445\), far above the estimated exterior activation. \(L=24\) also requires separate qualification from the thermodynamic limit. |

## 4. What remains defensible

Combining the surviving three-moment gauge trial with the orthogonal **one-pair** \(Q_4\) block trial gives the conservative necessary window for even \(L\ge4\), under the stated clamped-core assumptions,

\[
\boxed{5.884867573374814\ \lesssim\Delta\lesssim\
7.43431700940771.}
\]

The stronger matching-based windows and their width-reduction factors must be withdrawn pending a valid variational derivation.

**Numerical verification limitation.** I checked the saved JSON against the existing guarded-run stdout and independently derived the identities and counterexamples above. The sandbox blocked systemd access, and the escalation request for an independent guarded calculation failed approval. I did not bypass the guard. Fresh eigensolver, lattice-summation and interval-scan reproduction remains outstanding. No files were modified.

**PHYSICS BUG FOUND — Gate 2B nonorthogonal matching states and omitted cross-matching Hamiltonian terms invalidate the multipair certificates. Gate 3A uses incorrect fourth moments, invalidating its stated four-moment certificate.**