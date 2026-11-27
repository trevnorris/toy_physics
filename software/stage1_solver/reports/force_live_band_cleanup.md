# Live exterior: in-band forcing and changing attachment

27 November 2026. **Working results checkpointed at the user’s request; independent and formal review pending.** Base `355da7a16bfbe46bfffeb60c51eb8aa8a3f32a57`. This is the requested correction to Section 3 of the [follow-up report](force_response_followup.md); Sections 1 and 2 retain their earlier scope. No production state was loaded or changed. R4 remains paused at accepted outer step 10 and radius 3 stays blind.

Deliverable: remove the finite-box frequency gap, test release of an excited contact, independently measure nullspace energy, and make the two follow-up reduction scripts accept explicit paths.

## Preparation and independent diagnostic

The periodic box is enlarged from `4³` to `32³`, with 491,522 coordinates including two finite-inertia site rolls. Every exterior edge and corner and both rolls evolve directly in real coordinates by velocity Verlet. The stiffness is applied as a sparse matrix; no modal projection, nullspace removal or forcing threshold enters the evolution. The zero-drag mass and spring laws are unchanged. All times, frequencies and derivatives use substrate `t`; no operational-clock factor is inserted.

The bare transverse acoustic minimum is `0.13870055356002337`. The selected drive frequency, at the transverse branch's `(0,2,0)` Fourier index, is `0.2765604075652983`. It is `1.9939387440556637` times the minimum and `0.0977788697985689` times `ω_roll=sqrt(8)`. Thus there is an available transverse wave at the drive frequency, well below the roll resonance. This is still a finite periodic box, not an outgoing boundary calculation.

The harmonic contact angle has amplitude `0.001`, four carrier cycles under a `sin⁴` envelope. The pulse is `q(t)=0.001 sin⁴(πt/T)` for one nominal drive period `T=2π/ω_drive`; its time-dependent components span the acoustic band rather than the old quasistatic gap. The pulse includes zero and higher frequencies; it is not a monochromatic drive. Both protocols end smoothly at zero angle, velocity and acceleration, and are observed until `2T`.

The attachment energy is

\[
E_c=\tfrac12G(t)[q(t)+\chi_2-\chi_1-a_x(0)]^2.
\]

Fixed harmonic and pulse controls retain `G=4`. The matched detachment pulse reduces `G` from 4 to 0 on `0.35T<t<0.65T`, using the smooth quintic `10u³−15u⁴+6u⁵`. The contact is excited during release; it is fully disconnected before the angle drive ends. The user allowed either transfer or detachment; this test uses detachment, with no newly welded neighbor. Drive work includes both `G e q̇` and `½ Ġ e²`. The prescribed release can extract spring energy; it is not an autonomous charge or throat mechanism.

Bare transverse, gapped and zero-mode energies are measured by Fourier projection of the **directly integrated** positions and velocities. Bare zero energy includes four zero modes at each nonzero wavevector plus the homogeneous zero modes. For the fixed contact, the full coupled nullspace can also be measured without diagonalizing or truncating the evolution: project the mass-weighted velocity into the nullspace of the bare exterior plus two free rolls, then subtract its component along the projected contact vector. The resulting squared norm divided by two is the exact coupled-null kinetic energy for this fixed contact. After detachment that constraint is absent, and bare exterior zero energy itself measures freely drifting exterior motion.

The total physical-coordinate energy is independently compared with the spectral partition and integrated actuator work. A half-time-step run repeats only the detachment protocol to check the central residual-drift result. A quadratic fit to the post-drive zero-mode displacement norm squared checks the expected coefficient `2 E_zero` for free linear drift, rather than inferring drift from a single nonzero-energy sample.

## Measurements

**The fixed-contact conclusion does not survive release as a general statement.** In-band fixed-contact drives deposit transverse-wave energy while their exact coupled-null kinetic energy stays at roundoff. Detaching the excited contact leaves genuine bare exterior zero-mode drift.

The ratios below are the ratio of time-averaged energies, using trapezoidal integration over recorded samples strictly inside `0<t<T` and over `T≤t≤2T`. They are stored energy ratios, not emission efficiencies or outward power. The instantaneous partitions and ratios are preserved in the manifest.

| Preparation | During-drive `E_transverse/E_zero` | After-drive mean transverse energy | After-drive mean bare-zero kinetic energy | After-drive ratio |
|---|---:|---:|---:|---:|
| Fixed harmonic, step ≤0.04 | 0.41563229096825605 | 8.170187912755855e-11 | 3.221473088585826e-17 | 2536165.1915405053 |
| Fixed pulse, step ≤0.04 | 0.33966378147894555 | 6.184206873473396e-11 | 1.7316836609679472e-16 | 357121.05004309234 |
| Detachment pulse, step ≤0.04 | 0.2898942698920255 | 4.8013553008025054e-11 | 1.4199637780483218e-10 | 0.3381322379505876 |
| Detachment pulse, step ≤0.02 | 0.2899020312245185 | 4.801915933472891e-11 | 1.4200664894212288e-10 | 0.3381472606560831 |

These are raw numerical estimates, not precision claims. The extremely small fixed-contact residual zero energies have not received a time-step convergence test and lie below the maximum total energy/work discrepancy; their large ratios should be read as transverse dominance, not accurate million-fold predictions. The resolved detachment result *has* been refined. Halving the step changes its post-drive zero energy by `7.233379787208172e-05` fraction, transverse energy by `0.0001167655037508375`, and their ratio by `4.442849219743472e-05`.

The refined detached bare-zero kinetic energy varies by only `7.099149082518529e-15` fraction over the post-drive observation window. The fitted coefficient of `(t−T)²` in its mass-weighted displacement norm squared is `2.8401329788424524e-10`, compared with `2 E_zero = 2.8401329788424575e-10`. Thus the trajectory, not just one energy snapshot, exhibits free drift. After complete detachment the linear bare dynamics have no restoring force or drag in this subspace, so its velocity remains constant indefinitely **within this linear model**. Eventual nonlinear material response is not tested.

Most final detached energy remains in the two free rolls: the refined final roll kinetic energy is `3.047347533590173e-09`, versus total `3.2373752681246443e-09`. The exterior zero-mode drift is therefore about three times its transverse energy, but neither is the majority of the complete-system energy. The rolls and exterior must both be retained in the bookkeeping.

The largest directly measured fixed-contact coupled-null energy magnitude is `1.9852334701272664e-23` for the harmonic drive and `9.926167350636332e-24` for the pulse, from a velocity field that was never projected during evolution. This corroborates the fixed-contact theorem without constructing the answer into the state space. When `G` reaches zero the nullspace enlarges; the former fixed-contact nullspace diagnostic still remains near zero but is no longer the relevant test of released motion. This is precisely why it cannot rule out the observed detachment drift.

Maximum energy/work discrepancies are `1.899894193619476e-13` (harmonic), `1.8614591673435778e-13` (fixed pulse), `1.6625656406740525e-13` (coarse detachment), and `4.156405626227139e-14` (refined detachment). The largest spectral/direct energy-partition discrepancy is `1.6473172652022835e-22`. Both enlarged-box runs and the reductions completed successfully. A finite periodic domain can recirculate its waves; this test establishes energy in propagating transverse branches, not an infinite-space radiation law.

![In-band wave energy and zero-mode drift after release](figures/force_live_band_cleanup.png)

The result constrains a material contact that can disappear while carrying torque: finite roll inertia and zero drag alone do not protect against residual zero-mode motion. A transfer law, retained constraint, or independently justified restoring response would have to address that outcome. No such repair is introduced here, and this is not a production-throat failure or a derivation of 0PN free fall.

## Code and reproduction

The [direct-coordinate experiment](../tools/force_live_band_cleanup.py) accepts `--side`, `--dt`, `--protocols`, and `--output`. The [reduction and plotting script](../tools/force_live_band_summary.py) accepts `--input`, `--refinement`, and `--output`. The [manifest](../../../research/pde_ledger_v3/_measurements/force_live_band_cleanup.json) records the source hashes, commands, raw measurements, checks and guarded outcomes.

The optical [summary script](../tools/force_followup_summary.py) now reads `--input MANIFEST` and writes `--output DIRECTORY`. The [crossover script](../tools/force_followup_crossover.py) reads `--input DENSITY_JSON_OR_MANIFEST` and writes `--output JSON_FILE`. Neither contains hardcoded scratch paths. Their earlier source versions are preserved inside the previous manifest under `source_snapshots_before_cli_cleanup`; the old measurement pins continue to identify the code that originally produced them. CLI validation uses saved inputs and compares numerical outputs with the preceding results.

All numerical and plotting runs use `scripts/s11c_guarded_run.py`, zero swap, and no time limit. The direct-coordinate runs reserve 8 GiB each, within the 64 GiB host; sparse evolution avoids allocating a dense 491,522-square matrix. Reduction runs use 2 GiB or less. There is no new physical law promoted to accepted status and no formal review in this batch. The user subsequently authorized a checkpoint commit without changing that review status.
