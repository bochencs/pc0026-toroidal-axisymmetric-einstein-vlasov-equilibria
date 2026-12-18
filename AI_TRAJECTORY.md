# AI Trajectory Summary — PC-26

- **Problem:** PC-26 (*Existence of strongly nonspherical axisymmetric Einstein–Vlasov equilibria*)
- **Models used:** GPT-6 series (xhigh)
- **Redacted chronological trace:** `trace/session_trace.jsonl` (215 UTC events, `2026-12-18T07:42:18.383Z` to `2026-12-18T07:59:56.302Z`)

## Workflow Summary

1. **Derivation (`PROOF.md`):** Constructed a nondegenerate Lane–Emden index-4 radial seed, proved $O(\sqrt{\varepsilon})$ $L^4$ stability of both source and potential derivative under a smooth low-$|L_z|$ exclusion cutoff to invert the Newtonian equation and obtain a single closed solid torus strictly off the symmetry axis, continued at fixed cutoff to the full four-dimensional static axisymmetric Einstein–Vlasov system with elementary flatness and contracted-Bianchi gauge removal, and proved geodesic completeness, horizonlessness, asymptotic flatness, and diffeomorphism-invariant separation from all spherical profiles.
2. **Formal & Exact Companion Checks (`PC0026.lean`, `verify_pc0026.py`):** Formalized eight particle-threshold, Pohozaev, and higher-mode lemmas in Lean 4.35.0 (`-DwarningAsError=true`) and verified 6,000 exact rational velocity tests, 64 rational metric jets (1,024 Ricci and 256 divergence components), and negative controls offline.
3. **Independent Verification & Audit:** An independent clean-context review audited all five pressure tests (Lane–Emden seed & kernel elimination, singular $L^4$ cutoff estimate & single-torus topology, relativistic continuation & axis regularity & Bianchi gauge removal, global geometry & topological separation, and literature audit), ran independent numerical/algebraic verification with negative controls, re-compiled `PC0026.lean` (all 8 axiom reports clean), and confirmed zero fatal or substantive gaps.

## Verification Scope Disclosure

`PC0026.lean` mechanizes the eight particle-cutoff, Pohozaev, and higher-mode radial comparison lemmas; `verify_pc0026.py` performs finite exact rational velocity and metric-jet diagnostics. The global elliptic inversion, moving-boundary regularity, Bianchi gauge elimination, causal geometry, and separation proofs reside in `PROOF.md`.
