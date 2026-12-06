# Model M Stage M1b Pilot: Round 2 audit

I worked read-only against `b41113d9…`. I opened no `*_preregistration_*` file. My scripts are in `/var/projects/_review_scratch/model-m-m1b-r2-claude/`: `verify_hashes.py`, `receipts.py`, `myflux.py` and `tables.py`.

**Bottom line:** all three Round 1 blocking findings are closed, and every number I checked matches. Two new sentences claim more than the data shows, so the clearance excludes them.

## 1. Git, manifests, preservation, guards, Wolfram, asserts and links

- **Git:** `HEAD = b41113d943c1201bbb0d64b2040c28c22e3c0d88`, and the tracked and cached diffs are empty.
- **Hashes of the four control files** (each matches its `.sha256` sidecar):
  - revised manifest `9ab91ebf…`
  - Round 1 manifest `36d04669…`
  - M1b.1 manifest `43c3838c…`
  - verbatim Round 1 review `467d1013…`
- **Payload hashes:** all 772 of 772 entries in the revised manifest exist and re-hash correctly, with 0 mismatches.
- **Round 1 payloads:** all 732 are preserved. 728 are unchanged in place. The 4 replaced files (report, methods, PNG, `figure.py`) match their `round1_archive/` copies byte for byte.
- **M1b.1 payloads:** all 99 are preserved. 95 are in place and 4 are archived. The figure-script alias points at the Round 1 archive, which is correct because that file did not change between M1b.1 and Round 1.
- **Coverage:** every Round 1 and M1b.1 path appears in the revised inventory. There are 40 new entries: the flux, figure and seal receipts, `flux.json`, `sector_modes.{csv,json}`, the archives, the Round 1 manifest and sidecar, the Round 1 review, `flux.py` and `reseal.py`.
- **Guard receipts (33):**
  - All have `limitsVerified=true`, `memory.swap.max=0`, every sampled `memory.swap.current=0`, and both deadlines `null`.
  - Exit codes: 31 exited 0. The two exit-1 runs (`multilevel`, `mass-refinement`) are the ones Round 1 already found disclosed.
  - The three new receipts (`flux`, `figure`, `seal`) have a 2 GiB cap, empty stderr and exit 0.
- **Wolfram:** there were no new runs. The single Wolfram run has 0 `::` lines and its stdout records `messages "0"`.
- **Asserts:** I parsed all 23 Stage M1b `.py` tools plus the archived `figure.py` and found 0 `assert` nodes. `reseal.py` writes the constant `python_asserts=0`, but its line 149 check enforces it first, so the number is backed by a check.
- **Links:** 65 report links, 0 broken.

## 2. Round 1 blocking findings

**B1 is closed.** The headline now reads "M1b.3 is non-diagnostic of interacting chiral two-leaflet survival." The main report and the methods "[DERIVED — mass interpretation]" paragraph both give the two causes:
- The additive mass shift: estimates near −0.4 in the core and −2.6 in the exterior, so the interior mass −u is at or above the core estimate for every tested u.
- The finite-torus Polyakov holonomy, plus the trapped flux on the hot history.

The old "fails this quenched test" wording, the pooled ±0.12 table and the "light mode split" sentence are gone.

No Round 1 referee scratch numbers were imported. The only grep hit (0.087) is the authors' own long-hot P(w/a=+3) entry. The −0.4 and −2.6 values come from the authors' `mass_refinement.json`. The holonomy floors come from their own `flux.py`. I checked the floors' lower-bound argument: the cross terms between the sine part and the w-operator cancel, so D†D ≥ Σ sin²p holds, and dropping flux directions only lowers the bound. The quoted floors match `flux.json`: 0.224, 0.175, and 0.428/0.337.

**B2 is closed.** I read `flux.py` line by line:
- The axis map (`4−mu`) matches the site order in `mc.cpp`.
- The plaquette orientation is right.
- The branch-integer telescoping is right.
- `series.bin` columns `2::4` are the Polyakov correlators.
- The prediction uses the majority winding.

I then wrote my own count (`myflux.py`), using transposed axes and a separate plaquette expression. It agrees plane for plane:
- **Short hot:** +1 in (t,y) on 108 of 108 core planes in both snapshots.
- **Long hot:** −1 in (t,z) on 108 of 108 core planes in both snapshots, plus one isolated (t,y) plane at snapshot 159.
- **Cold slabs:** zero persistent winding, with one isolated −1 (t,x) plane in long cold snapshot 79.
- **Hot Coulomb control:** a partial +1 (t,y) sheet covering 176 of 576 planes at snapshot 31 (layers 4–9) and 142 of 576 at snapshot 63 (layers 4–7), plus one core (t,x) plane at 63.

As a separate check, the phase of the Polyakov loop winds once along y and z in the corresponding hot histories.

The formula −ln[(2+cos(2πR/6))/3]/6 gives 0.03039, 0.11552 and 0.18310. The measured long-history shifts are 0.0306(6), 0.1161(5) and 0.1839(7); the short-history shifts are 0.0291(8), 0.1158(7) and 0.1832(12). The largest residual is 1.58σ, so the "within 1.6 conditional standard errors" claim is correct.

Cold and hot are now reported per configuration, and the methods say plainly that between-history spreads "cannot serve as sampling errors". I checked every value in both sector tables against `sector_modes.csv` and against the original `singular/*profile.json` files. Long cold snapshot 159 at u = 0.2 gives σ = 0.37013 and long hot 159 gives 0.70237, matching Round 1. The hot 6⁴×16 linear-fit preference is now attributed to the trapped sector, and no flux assignment is claimed for geometries without stored links.

**B3 is closed.** Both reports state:
- the literal gate Pᵢₙ−Pₒᵤₜ > 0 failed;
- the archived disposition was "partial; signed Wilson pressure gate failed", which I confirmed in the `43c3838c…` manifest;
- the orchestrator's Δf clarification came after the result was sealed ("The clarification followed the measurement");
- `M1B_LOCK_HEAD` did not change.

## 3. Round 1 non-blocking notes

All five are addressed:
1. The scalar β outside now reads "about 4 × 10⁻¹⁰".
2. The registration spreads now read −0.272/−0.283 at H = 5.5, +0.157/+0.160 at 6, and +0.235/+0.235 at 6.5. The values at 6 match the anchor forces, and the figure's Panel F agrees with the others.
3. The hot Coulomb control now carries a partial-flux caveat.
4. Panel E now offsets the exterior and confined markers by ∓0.065, and both are visible.
5. Panels H and I now separate cold 0 from hot −1, dotted for snapshot 79 and solid for 159. The values I read off Panel I match the table.

## Blocking findings

None.

## Non-blocking notes

1. **A new causal claim the data contradicts** (methods, mass interpretation): "The long hot flux sector lifts the observed gap further."
   - The short hot slab carries the same unit flux, yet its σ at u = 0.2 is 0.374/0.413, against 0.369/0.357 for short cold — almost no lift.
   - The long-hot excess lines up with the holonomy floors instead: 0.428/0.337 against 0.175/0.224 for long cold.
   - The main report's wording ("also carries trapped flux and has a further elevated gap") is merely correlational and is acceptable. The methods sentence should say "is measured in the trapped sector".
2. **The main report states one sentence more strongly than the methods support.** "This preparation supplies no renormalized sign-changing wall" should be hedged like the methods' "no resolved … sign reversal". Three reasons:
   - The core proxy moves toward zero with volume: −0.86 on 4⁵, −0.41 on 6⁵.
   - The 6⁵ minimum gap is 0.46, with a between-start spread of ±0.10.
   - The exterior −2.6 is the deepest common scan point, not a located minimum: on 4⁵ the gap is still falling at −3.0.
   
   None of this changes the non-diagnostic verdict.
3. "An independent sum … agrees within 3 × 10⁻¹⁵" describes an algebraic identity. That residual is zero by construction, so it checks the integer bookkeeping and adds no independent evidence.
4. The Panel H sector labels ("cold, 0", "hot, −1") are typed strings, not read from `flux.json`. They are correct but do not name the (t,z) plane.
5. `reseal.py --publish`, which writes the final manifest, runs outside the guard; only `--audit` is guarded. My independent re-hash covers the published result.

## Scope of clearance

**Cleared:**
- Git state, all 772 payload hashes, preservation of the Round 1 (732) and M1b.1 (99) payloads, the 33 receipts, Wolfram, assert and link hygiene.
- B1: the non-diagnostic framing.
- B2: the flux census, the analytic shift, sector separation, and the per-configuration tables.
- B3: the disclosure of the sign-gate clarification.
- All five Round 1 non-blocking notes, and the revised figure.

**Excluded from clearance (wording only):**
- The methods' causal claim that flux lifts the long-hot gap (note 1).
- The main report's unhedged "supplies no renormalized sign-changing wall" (note 2).

VERDICT: SCOPED CLEAR
