# PC-26: Static Massive Axisymmetric Einstein–Vlasov Equilibria with Compact Solid-Torus Support

Complete affirmative resolution of **PC-26** ([OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000026)): we construct globally regular, horizonless, geodesically complete, globally hyperbolic, asymptotically flat, static ($J = 0$) axially symmetric solutions of the four-dimensional Einstein–Vlasov system for unit-rest-mass particles whose spatial matter density has **compact single-solid-torus support strictly disjoint from the symmetry axis**, containing an open vacuum cylinder around the entire symmetry axis and separated from every continuous radial profile by at least half its own peak in uniform norm (even after arbitrary smooth spatial diffeomorphisms).

## Proof Architecture (`PROOF.md`)

1. **Radial Newtonian Seed & Kernel Elimination (`PROOF.md` §1, `PC0026.lean`):** Establishes the Lane–Emden index-4 radial reference equilibrium with finite first zero (via Pohozaev) and eliminates every invariant kernel mode (scaling via decay, dipole via evenness/inversion, and all higher modes $\ell \ge 2$ via comparison with the positive translation profile).
2. **Low-Angular-Momentum Exclusion & Single-Torus Meridian Topology (`PROOF.md` §§2–3, `PC0026.lean`):** Smoothly excludes particles with small axial angular momentum $|L_z| \le \varepsilon$, emptying an open vacuum cylinder around the axis while changing BOTH the Newtonian source and its potential derivative by only $O(\sqrt{\varepsilon})$ in $L^4$. Fredholm inversion of the Newtonian potential map ($L^4 \to C^1$) yields a smooth nondegenerate toroidal seed whose meridional support is proved via a compact regular-level isotopy to be a single closed disk strictly bounded away from $\rho = 0$ (no detached components).
3. **Relativistic Continuation, Axis Regularity & Contracted Bianchi Gauge Removal (`PROOF.md` §§4–6):** Holding the angular-momentum cutoff $\varepsilon > 0$ fixed, smooth weighted elliptic inversion continues the toroidal seed into the coupled four-dimensional static axisymmetric Einstein–Vlasov system for small relativistic parameter, preserving elementary flatness on the entire symmetry axis, eliminating the gauge residual globally via $\nabla_\mu T^{\mu\nu} = 0$ and the contracted Bianchi identity, and proving asymptotic flatness, absence of horizons, geodesic completeness, and access to future null infinity from every event.
4. **Far-From-Spherical Quantitative & Topological Separation (`PROOF.md` §7):** A loop of density maxima winds around the vacuum axis and therefore cannot lie inside any simply connected component of a spherical superlevel set missing the axis, enforcing an order-one uniform separation ($\ge \frac{1}{2}$ peak energy density, particle density, and spacetime scalar curvature) from every continuous radial profile even up to arbitrary smooth spatial relabeling.

**Explicit scope note:** The constructed toroidal equilibria can have weak gravitational fields and narrow central holes; no claim is made for a uniform macroscopic hole fraction, large compactness, or separation in every averaged metric norm.

## Verification Artifacts

| File | Role |
|---|---|
| `PROOF.md` | Complete self-contained mathematical proof (§1–§7) |
| `PC0026.lean` | Lean 4.35.0 / Mathlib formalization of 8 core particle-threshold, Pohozaev, radial-slope, and higher-mode exclusion lemmas; compiles with `-DwarningAsError=true` and only standard axioms (`propext`, `Classical.choice`, `Quot.sound`) |
| `verify_pc0026.py` | Self-contained offline Python script (standard library only) checking 8 symbolic Laurent-polynomial identities, 6,000 exact rational velocity tests (2,216 admissible, 185 on the excluded boundary), 64 rational metric jets covering 1,024 Ricci and 256 trace-adjusted divergence components, and 524 negative controls |
| `check_lean.sh` | Reproducible Lean 4.35.0 verification entrypoint |
| `outputs/verification_output.txt` | Captured verification outputs from Lean 4.35.0 and `verify_pc0026.py` |
| `trace/session_trace.jsonl` | Redacted 215-event chronological UTC session trajectory |
| `AI_TRAJECTORY.md` | Overview of the AI-assisted derivation and independent verification workflow |
| `SHA256SUMS.txt` | Cryptographic checksums of all package files |

> **Formalization scope note:** Although `PC-26` carries `has_checker: true` in the index, `PC0026.lean` formalizes eight core particle-threshold, Pohozaev, and higher-mode radial comparison lemmas rather than a `Challenge.lean`/`Solution.lean` comparator against the full PDE/elliptic-inversion/global-spacetime theorem. The complete existence, regularity, Bianchi, and topological proofs reside in `PROOF.md`.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc0026.py
shasum -a 256 -c SHA256SUMS.txt
```

## License

Code is released under Apache-2.0 (`LICENSE`); mathematical text and data are made available under CC BY 4.0.
