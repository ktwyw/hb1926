# Stratified Validation Report — `hb1926` (`v1.0.0`)

Generated deterministically by [`docs/validate.py`](validate.py). Every solver in [`hb1926`](../hb1926/) is verified across three independent tiers:

1. **Tier 1 — Exact Analytical Identities & Numerical Grid Convergence:** Closed-form Herschel–Bulkley capillary theory tested against Hagen–Poiseuille (`tau_y = 0, m = 1`), Buckingham–Reiner (`tau_y > 0, m = 1`), Dryden's 1926 Eq. (9a) (`tau_y = 0, m = 1/n`), 64-point Gauss–Legendre radial quadrature, and second-order $O(h^2)$ radial ODE refinement (`N = 32, 128, 512`).
2. **Tier 2 — Synthetic Inverse Parameter & Shear-Rate Recovery:** Multi-capillary nonlinear parameter recovery of $(\tau_y, K_{\mathrm{HB}}, m)$ across wide (`B3`) and narrow (`B2`) tubes and model-free Weissenberg–Rabinowitsch wall shear-rate reconstruction.
3. **Tier 3 — 1926 Primary-Source Cross-Verification:** Complete consistency audit of Herschel & Bulkley's printed Tables II, III (`113` flow–pressure points), and IV (`22` fitted rows), Dryden's $(L/d)^{n-1}$ aspect-ratio collapse (`O1, O2, B3, B2`, including `< 0.6 %` spread across `O1/O2/B3` at $c \approx 0.59\%$ and $13.70\% \to 0.90\%$ / $3.46\%$ reduction on `B3` vs `B2` at $c \approx 0.69\%$), and the ASTM Closure $R = OE/OF$ ratios.

| Tier | Verification Gate | Metric | Observed | Pass Criterion | Status |
|:--:|:--|:--|:--|:--|:--:|
| 1 | Hagen-Poiseuille limit (`tau_y = 0, m = 1`) | rel. error | `2.95e-16` | `< 1.0e-14` | **PASS** |
| 1 | Buckingham-Reiner limit (`tau_y > 0, m = 1`) | rel. error | `1.40e-16` | `< 1.0e-14` | **PASS** |
| 1 | Dryden (1926) Eq. (9a) power-law identity (`tau_y = 0, m = 1/n`) | rel. error | `1.91e-16` | `< 1.0e-13` | **PASS** |
| 1 | Closed-form HB flow vs 64-pt Gauss-Legendre radial integral | rel. error | `6.48e-15` | `< 1.0e-13` | **PASS** |
| 1 | Radial midpoint ODE grid convergence (`N = 32, 128, 512`) | observed order p | `1.999, 1.999` | `p in [1.95, 2.05]` | **PASS** |
| 2 | Multi-capillary inverse recovery of `(tau_y, K_HB, m)` (`B3 + B2`) | max rel. param error | `2.23e-14` | `< 1.0e-7` | **PASS** |
| 2 | Model-free PCHIP Weissenberg-Rabinowitsch wall shear-rate recovery | max interior rel. error | `0.006 %` | `< 0.25 %` | **PASS** |
| 3 | Table II printed `d^4/l` vs `d^4 / l` from `d, l` (4 viscometers) | max rel. discrepancy | `0.88 %` | `< 1.0 %` | **PASS** |
| 3 | Table III (`113` points) median Eq. (12) `I` vs Table IV printed `I` | max series discrepancy | `2.27 %` | `< 2.5 %` | **PASS** |
| 3 | Dryden `(L/d)^(n-1)` correction on `B3` vs `B2` at `c ≈ 0.69 %` | `|ΔI|/I` -> `|ΔK_PL|/K_PL` | `13.70 % -> 3.46 %` | `reduced > 3.5x (< 4 %)` | **PASS** |
| 3 | ASTM Authors' Closure `R = OE/OF` on `B2` (`1.004 %, 1.19 %`) | recomputed vs `0.10, 0.07` | `0.093, 0.074` | `|ΔR| <= 0.015` | **PASS** |

**Summary:** `11 / 11` validation gates passed (`0.59 %` three-capillary Dryden $K_{\mathrm{PL}}$ spread = `0.51 %`).
