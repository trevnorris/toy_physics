**Round-2 finding — M1 remains open.** The corrected active-endpoint bound and rotor curvature survive inspection. The embedded subtraction still does not establish a pure irreducible four-site interaction. M2 also retains overstated wording in the source.

### H1 — Closed, conditional on the stated S13 inputs

[Script, lines 1697–1730](research/substructure_gates/tier1/s14a_active_closeout_and_pair_plaquette.py#L1697)

The operator decomposition is exact. All three subtracted operators require lower bounds, giving the correct upper-bound direction for \(e_0\). The mass-\(1.5\) fermion bound, polar Schur bound and \(-6\beta V\) magnetic bound give

\[
e_0\le-6.343+1.751945527542752
+0.98(5.70084852)+0.192
=1.187777077142752.
\]

One inactive dimer removes \(2+14/8=15/4\) units of activation weight. At coexistence the \(\Delta+e_{\rm ch}(1)\) contribution cancels, leaving

\[
D=14K+\tfrac74\delta+\tfrac{15}{4}e_0
\le8.39166403928532.
\]

There are four undirected bonds per site, two colors per bond and at most 107 blocked edges. Consequently the prefactor 8 and denominator \(1+214z^2\) are correct. At \(z=u/D_{\rm ub}\), the certified gain is \(0.00046073261346467277\) per site, conservatively floored to \(0.000460\).

The exterior lower bound is \(0.00034591389372920104\). Comparing these two lower bounds **does not establish which actual endpoint deepens faster**.

### H2 — Closed

[Script, lines 685–758](research/substructure_gates/tier1/s14a_active_closeout_and_pair_plaquette.py#L685)

Both corrected form factors and the three-plus-three plaquette multiplicity are correct. The excited-state rotor identity reduces the vertices to \(-\beta(1-rF_T)C\) and \(-\beta(c_k-rF_L)C\), yielding

\[
G_s^{\rm ind}=1.2c'(x)(1-2r).
\]

The zero is \(x=1/49\). The analytic curvature is positive at \(0.02\), negative at \(0.04\) and \(0.06\). At \(0.06\), the saved \(\eta_{\rm ind}=-0.046918344871338696\) and \(\eta_{\rm tot}=0.12125182621819\) are both below \(0.8106126136063178\). This conclusion concerns the independent-rotor preparation.

### M1 — Not closed

[Script, lines 1343–1377 and 1636–1662](research/substructure_gates/tier1/s14a_active_closeout_and_pair_plaquette.py#L1343)

The embedded reference correctly preserves the gauge and fermion environment. Two problems remain.

- **Exact second-order cancellation lacks a symmetry justification at finite cutoff.** The truncation imposes \(|E_3|=|m|\le4\), singling out edge 3. Rotation changes \(m\) by a charge-dependent integer. The truncated charged subspace therefore lacks exact cyclic symmetry. The guaranteed subtraction is the sum of four separately embedded single-bond energies.
- **Fourth order includes three-site contributions.** Adjacent bonds share one site and cannot activate simultaneously. Their mixed fourth-order normalization contribution survives single-bond subtraction. Even the elementary blocked two-bond Hamiltonian with common excitation cost \(D\) gives
  \[
  E_{ef}-E_e-E_f=2u^4/D^3+O(u^6).
  \]
  This contribution requires only three orbital sites. Embedded adjacent-bond subclusters must also be subtracted to establish four-site irreducibility.

The reported \(+6.545391509121725\times10^{-9}\) and ratio \(23.424028889456405\) agree with the saved energies and support quartic scaling. They cannot establish the claimed irreducibility.

### M2 — Partially closed

The JSON and stdout correctly identify the diagnostic integral and \(k=\pi/2\) secant. However, [lines 17–20 and 763–764](research/substructure_gates/tier1/s14a_active_closeout_and_pair_plaquette.py#L17) still claim actual integrated wall tension and an interacting speed ratio. Neither interpretation is established.

### L1 and remaining controls

The four requested certificate guards are restored correctly. Gate 4's projected Peierls matrices, hole signs, Gauss shifts and parity controls survive inspection. No additional sign or normalization defect was identified.

### Run6 verification

All 29 stdout lines agree with the saved JSON and formatting, excluding independently printed gate timings. [Outcome]( _scratch/s11c/s14a_run6/outcome.json) records both exit codes `0`, zero stderr, `limitsVerified=true` and no guard failure. The permitted files contain no explicit memory-cap or swap values, so those settings cannot be independently certified.

Read-only audit completed. No files changed or eigensolvers rerun.

PHYSICS BUG FOUND