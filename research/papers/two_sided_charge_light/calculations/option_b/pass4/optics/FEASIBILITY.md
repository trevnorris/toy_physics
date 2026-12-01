# Pass 4 optical controls: source audit and proposed scope

This is an author-written feasibility record, not independent scientific review. No new numerical job was launched in preparing it. Prior evidence and Option B sources/results remain unchanged. New calculations belong only to this directory. Ordinary runtime logs belong to `_scratch/pass4/optics/`; mandatory shared-guard receipt directories must be under `_scratch/s11c/pass4-*`.

## Existing objects and a factual correction

The width suite has **five** physical widths, `32,16,8,4,0`, each with uniform and thinning preparations. A proposed pure-phase zero-width preparation would be a sixth *preparation*, not a sixth distinct physical width. The uniform source is `../../graded_width_sweep.py` (SHA256 `ab0fa30084eaa89d2b03a2940d268fa6796d85d36dce302b7df6dd2122b2073e`).

The final `sample` row of `../../optics/results/width_32_uniform.json` (SHA256 `e959de2d9eaa253fa8db5ff6870707d7dbe3c743c56ec68cc237d32f35bb75d0`) gives:

| Quantity | Full stored literal |
|---|---:|
| Time | 515997.9293866092 |
| Left-region energy / initial energy | 8.22832512286882e-08 |
| Central-region energy / initial energy | 0.02592994815544676 |
| Right-region energy / initial energy | 0.9728105803364321 |
| Centroid | 53629.00363267618 |
| Launched semidiscrete group speed (`initial_eigenmode`) | 0.3503897283588374 |

The right region is `x>W`; the detector is farther downstream, near `x=3W`. Thus the review's inference that about 97% remains upstream is not supported by this uniform run. The thinning run is a different preparation and does leave most energy upstream. The regional masks omit nodes exactly at `x=±W`, so the three fractions need not sum to one.

## 1. Can alignment remove every Cartesian mixed cell?

Not under the existing interval-average law. On the uniform normal lattice `w_j`, normal spacing `dw=4`, the tangential-edge fraction `f_x` averages the physical phase over `[w_j-dw/2,w_j+dw/2]`, whereas the normal-edge fraction `f_w` averages over `[w_j,w_j+dw]`. Their interval faces are staggered by `dw/2`.

An interface at a node (the present interfaces are `±40`) makes `f_w` pure while giving a mixed `f_x` interval. An interface halfway between nodes makes `f_x` pure but gives a mixed `f_w` interval. No interface translation makes both directional interval families pure. This is a geometric incompatibility, independent of evolution or tolerances.

A zero-mixed-cell comparison on the same difference stencil therefore requires a **different, explicitly declared phase assignment or quadrature**. Binary material labels on both directional edges are one possible control; it changes the discrete constitutive representation and must not be described as mere face alignment. Alternatively, retain the original law and compare the two translations, accepting that one directional fraction remains mixed. Neither option has been run, and no near-unity transmission is an acceptance condition.

## Binary constitutive assignment

The author approved a separate binary phase-assignment control. Each directional interval is assigned by its own midpoint, with the exact face tie assigned to the brane. This changes the constitutive quadrature rather than aligning the original staggered interval families. The same grid, Cartesian stencil, positive-energy law, midpoint integrator, packet construction and observation window are used. Directional material measures are emitted explicitly because the tangential tie changes the effective discrete width. See [BINARY_METHODS.md](BINARY_METHODS.md) for the producing closure and the distinction between this control and the interval-averaged zero-width preparation. Results must be read from the new outputs; approval does not establish any outcome.

## 2. Eigenmode census and profiles

Existing JSONs retain selected and six candidate eigenvalues/core-inertia fractions for every packet wavenumber, and the two group-speed probes. They do not retain eigenvectors. They already support a saved-data table of group speeds and regional energy histories. Full normal profiles and a complete near-carrier mode census require new eigenproblems of roughly 700 coordinates per wavenumber; no two-dimensional propagation is needed.

A prospective diagnostic should preserve the existing six-candidate selection rule, record all selected profiles, and separately report a full spectrum at the carrier and neighboring probes. A closest-six list is not itself a census of a continuum or proof of the physical identity of the selected branch. Profiles must show both `U` and reference energy/inertia, with the core-localization criterion declared. Proposed cap: **2 GiB**, zero swap, shared pooled guard, no deadlines.

## 3. Critical-band energy and available states

Source inspection and the optics/runtime file inventory find no archived full `U,V,theta,theta_dot` states or eigenvectors; only scalar/array diagnostics were written. Regional energy histories are available directly. Energy near a local `f_star(omega)` cannot be obtained by selecting existing regional scalars.

For the **uniform** guide, translation invariance provides an alternative to a two-dimensional PDE replay: reconstruct the prescribed packet from its eigenmodes and apply the exact implicit-midpoint phase `phi=2 atan(omega dt/2)` per step. This is a new modal calculation, not a saved-data reduction. It can reconstruct fields at the original observation times and emit differences from stored region/centroid diagnostics without using their values as target assertions. Critical-band energy must declare its directional-edge mask and nodal kinetic assignment; an empty sampled band is reported as empty, not evidence of absent continuum physics. Nominal and actual carrier-frequency thresholds must remain distinct. Proposed cap: **2 GiB**.

Any reconstruction mismatch remains a result; it does not authorize automatically replaying old evolutions or changing the branch selection. No taper state can be reconstructed by this uniform spectral shortcut.

## 4. Three-mesh thickening

Two new evolutions are needed: coarse `(768,121,120)` and refined `(3072,481,30)` thickening with `thin_fraction=-0.05`. The existing primary thick result and the three corresponding uniform results can be reused. The pinned fitted-sharp source has SHA256 `9aa03f371d49ed29eab8ddf5a8d115cf578de4646752263f8d982a119628a547`.

The equations, fitted mapping, packet, physical domain, observation interval and detectors can remain identical to the prior sharp sequence. Proposed memory caps are **2 GiB coarse** and **16 GiB refined**; the latter matches the documented frozen refined runs. All actual values, nonmonotonicity, null arrivals and conservation diagnostics must precede validity guards. A positive observed order is not a required result.

## 5. Packet-weighted continuum delay

The identity for full-window flux-mean delay is an energy-weighted spectral transit time under lossless, adiabatic, reflection-free propagation. It does not make a carrier-ray comparator exact for a finite packet or a finite window.

The sharp outputs do not store packet modal energies. They can be reconstructed from the prescribed Gaussian amplitudes and uniform discrete eigenprofiles without evolution. The reduction should retain the normalized modal energy weights, discrete eigenfrequencies, and midpoint temporal frequencies separately. A continuum comparator at the semidiscrete frequencies and one at the midpoint frequencies can then distinguish time-discretization conventions. A continuum-packet limit, if supplied, is a separate preparation with continuum eigenprofiles, not silently the exact launched finite-grid packet. Root/quadrature controls belong in raw diagnostics. Proposed cap: **2 GiB**.

## Admission status

At the time of this feasibility audit no Pass 4 optical calculation had been launched. Root coordinates subsequent shared admission; current completion status belongs to the produced outputs, not this planning record. The zero-mixed-cell request needs a declared change of phase-assignment law before it can be represented honestly. Existing sources are frozen; implementations are new files here with explicit input/output paths and source/configuration hashes.
