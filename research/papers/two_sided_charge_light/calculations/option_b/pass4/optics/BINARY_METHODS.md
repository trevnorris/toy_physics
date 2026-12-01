# Binary coefficient-assignment control

The author explicitly selected the binary phase-assignment control after the staggered-interval feasibility audit. This is an **author-written post-baseline control, not independently reviewed**. It is a new discrete constitutive assignment, not a claim that both directional interval families became aligned under the original averaging law.

## Changed input and unchanged evolution

On the existing Cartesian grid, each directional interval is classified at its own midpoint. The coefficient is `f=0` if `abs(midpoint)<=H0/2` and `f=1` in the strict exterior. Thus points exactly on `w=±40` belong to the brane. Tangential intervals centered at those nodes receive `f_x=0`; normal intervals have midpoints at `±38,±42` around the faces. No intermediate fraction is supplied.

The nodal U inertia, directional reference inertia `I_b f`, positive spring energy `C[(1-f)g²+f(g-theta)²]/2`, Cartesian gradients, exact midpoint flux partition, uniform modal launch and time stepping retain the earlier definitions. The same fraction is used consistently in spring coupling, reference inertia, initial eigenproblem and evolution. Reference coordinates with zero coefficient have no energy or force contribution.

All scalar parameters remain those of the zero-width uniform comparison: `(Nx,Nw,dt_nominal)=(768,241,120)`, `H0=80`, the same domain and Gaussian packet envelope, launch position, detectors and observation window. The newly selected eigenmode belongs to the binary operator; no target speed or transmission is imposed.

The tie convention changes directional material measures. The producer emits both brane and bulk coefficient measures along each normal interval family, their full two-dimensional measures, the original interval-average measures and every face tie. These are discrete quadrature measures, not a new fitted continuum thickness. The control therefore tests the binary assignment as a whole, including that finite-grid directional measure change.

## Producing closure

- `binary_uniform.py` is a new source copied from the preserved `../../graded_width_sweep.py`, with explicit binary coefficient calls and provenance/geometry diagnostics. It pins that parent source's SHA256 and does not modify or execute the old preparation.
- `binary_diagnostics.py` supplies the binary midpoint rule and a `BinaryGuide` subclass of the pinned `optics_diagnostics.CartesianGuide`. It rebuilds all coefficient-dependent reference inertias and placement matrices after changing the fractions.
- `binary_modal.py` supplies the new class to the unchanged `modal_uniform.py` implementation in its own Python process. It reconstructs **only** the new binary preparation and appends hashes for its wrapper and complete dependency closure.
- `configs/binary_uniform.json` and `configs/binary_modal.json` are explicit inputs. Outputs are `results/binary_uniform.json` and `results/binary_modal_results.json`. A completed PDE has a `rows[test=completed]` record; a completed modal output has top-level `status=completed` and `/cases/width_0_binary/status=completed`.

The binary modal result retains a full carrier spectrum, selected U/reference profiles, spatial and midpoint temporal group velocities, actual-packet frequencies/weights, original-PDE comparison residuals, longitudinal energy histories and the same transition-band diagnostics. Pure phases are excluded from a transition band, so an empty band is reported as an empty mask rather than physical evidence that every continuum phase boundary is harmless.

## Completed outcome and interpretation

The PDE, modal diagnostic and stored-profile reduction completed. The binary carrier frequency is `0.0007643970365946856`, with spatial group speed `0.4283304459370539` and midpoint temporal group speed `0.42743135549143285`. Its detector fraction at `t=515997.9293866092` is `0.6311615153991442`, compared with `0.3140637750048405` for the unchanged interval-averaged zero-width case. The final binary right-region energy is `0.9999999999990289`; reduced detector collection therefore remains a finite-window transport effect, not an absorption measurement.

The emitted tangential and normal brane measures are `84.0` and `80.0`; the interval-average comparison has `80.0` in both directions. Every critical-band mask is empty under the stated exclusion of pure phases. The normal profile remains broad, with U peak/center `1.0009680021283835`. These results establish the behavior of the declared binary assignment, including its face-tie quadrature. They do not demonstrate a continuum limit, unchanged-law alignment, irreversible damping or equality with the fitted-sharp solver. [RESULTS.md](RESULTS.md#completed-binary-constitutive-assignment-control) gives conservation, reconstruction discrepancies and exact output selectors.

## Guarded execution

Root coordinates each shared admission. Both jobs use 2 GiB memory caps, zero swap and no deadlines. The modal job depends on a completed PDE output and does not replay any of the five previous width preparations. From the paper directory:

```sh
python3 scripts/s11c_guarded_run.py --pool paper2-pass4-optics --memory-gib 2 \
  --log-directory _scratch/s11c/pass4-author-binary-uniform -- \
  python3 calculations/option_b/pass4/optics/binary_uniform.py \
  --input calculations/option_b/pass4/optics/configs/binary_uniform.json \
  --output calculations/option_b/pass4/optics/results/binary_uniform.json

python3 scripts/s11c_guarded_run.py --pool paper2-pass4-optics --memory-gib 2 \
  --log-directory _scratch/s11c/pass4-author-binary-modal -- \
  python3 calculations/option_b/pass4/optics/binary_modal.py \
  --input calculations/option_b/pass4/optics/configs/binary_modal.json \
  --output calculations/option_b/pass4/optics/results/binary_modal_results.json
```

These are provenance commands for the completed producers, not steps in standalone manuscript reproduction. The producers refuse existing outputs. Raw geometry, conservation and observation diagnostics precede validity guards. Geometry guards check the supplied binary assignment; they do not assert a physics outcome. There is no transmission, speed, absorption or matching target. No automatic retry is provided. Completion and interpretation follow the actual output, not the author authorization.
