# Tier-1 Sprint 17A — Round 4 final physics audit

**The sole Round 3 blocking finding is resolved. No physics or mathematical regressions were identified.**

Audited the supplied script and JSON against the prior Round 3 report and guarded `s17a_r4` execution records at repository HEAD `f44b88065`. Both artifacts remain untracked. This was an analytical audit with independent arithmetic checks against saved results, without replaying the completed solver run.

## 1. Gate 2C — SCHA convergence

| Requirement | Finding | Script lines |
|---|---|---|
| Initialize counters before evaluations | Verified | 1093 |
| Record every SCHA evaluation | Verified | 1113–1114 |
| Raise immediately upon nonconvergence | Verified | 1115–1116 |
| Increment converged count only after success | Verified | 1117 |
| Cover coherent and incoherent scans | Verified | 1137–1141 |
| Cover all five sharp endpoints | Verified | 1153–1159 |
| Cover every Nelder–Mead objective evaluation | Verified | 1165–1169 |
| Cover final optimized profiles | Verified | 1171–1173 |
| Require positive, equal counts for passage | Verified | 1193–1206 |
| Persist convergence evidence | Verified | 1237–1238 |

The convergence check resides inside the shared evaluator. Consequently, an unsuccessful SCHA solve cannot supply its fallback energy to the optimizer, endpoint comparison or scan.

**Saved JSON, lines 621–625**

| Evaluation category | Calls |
|---|---:|
| Scan evaluations | 14 |
| Sharp endpoints | 5 |
| Nelder–Mead objective evaluations, inferred | 220 |
| Final optimized profiles | 4 |
| **Total calls** | **243** |
| **Converged calls** | **243** |
| **Nonconverged calls** | **0** |

`all_scha_converged == true`

All four optimizations retain successful termination, converged final profiles and zero sharpness deviation. Independent reconstruction of all five sharp endpoint energies agrees within `3.552713678800501e-15`. The midpoint relay variance remains exactly `0.0274658203125`.

## 2. Regression assessment

| Gate | Assessment |
|---|---|
| 1A | Contact resummation, hard-core projection, Wilson attraction and 1,020-state direct calibration remain consistent. |
| 1B–1E | Conditional shell and dimer bounds, relay normalization, warped BVP constraints and partial step tensions remain consistent. |
| 2A | Five conditional positive lower-bound rows remain correctly distinguished from ten positive diagnostic comparisons. |
| 2B | Loaded direct-wall margin `0.7665348421176984` and L=32 threshold margin `4.383490611324015%` remain consistent. |
| 2C | Convergence-accounting defect resolved. Restricted sharp-interface conclusions supported. |
| 3A | Matching-boundary calibrations, composite tensions and both nucleation geometries remain consistent. |
| 3B | Defect signs, parity conservation, derived same-sign bias and tunneling suppression remain consistent. |
| 4 | All seven calibration and negative controls pass. |

## 3. Script and result consistency

- Guarded run `s17a_r4` completed with exit code `0` and zero stderr bytes.
- The final script's formatted summary reconstructed from the JSON matches the saved execution stdout exactly.
- Round 3 and Round 4 numerical summary lines agree.
- All five gate-group pass flags are `true`.
- `all_pass == true`.
- Python AST `Assert` statement count is **0**.

**No remaining blocking findings within the requested audit scope.**

**Scope:** Clearance covers the Sprint 17A implemented physics, mathematics, saved numerical evidence and Gate 2C convergence guarantee under the stated finite-size, conditional-bound, variational and effective-Hamiltonian assumptions. It does not establish unrestricted thermodynamic stability or global interface optimality beyond the tested preparations.

VERDICT: CLEARED