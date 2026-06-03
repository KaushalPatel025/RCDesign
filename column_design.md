# RC Column Design — Theory & Function Reference

## Problem Statement

Find the minimum-cost rectangular RC column cross-section `(bc, dc, Asi)` such that the applied factored loads `(Pu, Mu)` lie inside the P-M interaction envelope, subject to IS 456:2000 reinforcement limits.

---

## P-M Interaction Curve

The neutral axis depth ratio `Xu/D` is swept from 0.01 to 50. For each position the section forces are integrated using the IS 456 parabolic-rectangular stress block.

### Case 1: Xu ≤ D (partial compression)

The extreme fibre reaches the limiting concrete strain of 0.0035.

```
ε_si = 0.0035 × (Xu − D/2 + y_i) / Xu

Stress-block area factor:   a    = 0.362 × Xu/D
Centroid of stress block:   x̄   = 0.416 × Xu

Cc = a · fck · bc · D
```

### Case 2: Xu > D (full section in compression)

The limiting strain condition changes; both concrete and steel are in compression.

```
ε_si = 0.002 × [1 + (y_i − D/14) / (Xu − 3D/7)]

g    = 16 / (7·Xu/D − 3)²
a    = 0.447 × (1 − 4g/21)
x̄   = (0.5 − 8g/49) × D / (1 − 4g/21)
```

### Section forces

```
Pu = Cc + ΣAsi·(fsi − fci)
Mu = Cc·(D/2 − x̄) + ΣAsi·(fsi − fci)·yi
```

---

## Steel Stress-Strain Model

Bilinear curves per IS 456:2000 for Fe250, Fe415, Fe500. Interpolated from lookup tables stored in `_STEEL_DATA`.

---

## Concrete Stress Model

IS 456 parabolic-rectangular:

```
fci = 0          ,  εsi < 0
fci = 0.447·fck × [2(ε/0.002) − (ε/0.002)²]  ,  0 ≤ ε < 0.002
fci = 0.447·fck  ,  ε ≥ 0.002
```

---

## Optimization Formulation

**Decision variables:** `x = [bc, dc, Asi_1, ..., Asi_(n/2)]`

Reinforcement is symmetric, so only half the layers are free variables.

**Objective:**
```
minimize  cost(x) = (bc·dc / 10⁶)·cost_conc + (ΣAsi·ρ_s / 10⁶)·cost_steel
```
where `ρ_s = 7850 kg/m³`.

**Constraints:**

| Constraint | IS 456 Reference | Implementation |
|---|---|---|
| P-M safety | IS 456 Annex B | `constraint_strength` |
| pt ≥ 0.8% | cl. 26.5.3.1 | `constraint_pt_min` |
| pt ≤ 4.0% | cl. 26.5.3.1 | `constraint_pt_max` |
| Outer layer bar count | cl. 26.5.2 | `constraint_outerlayer_rebar_maxarea` |
| Layer geometry | — | `constraint_layer_feasibility` |

**Solver:** SLSQP via `scipy.optimize.minimize`

---

## Function Reference

### `PMinteraction(bc, dc, fck, fy, Asi, yi)`
Returns `(Pu, Mu, e)` arrays for the full interaction curve.

### `column_geom(x, n_layers, cfg)`
Unpacks `x` into `(bc, dc, Asi, yi)`. Enforces symmetric steel layout.

### `safety_check(bc, dc, fck, fy, Asi, yi, Pu_applied, Mu_applied)`
Returns positive margin (safe) or negative (unsafe).

### `cost(x, n_layers, cost_conc, cost_steel, cfg)`
Returns total cost per metre height.

### `constraint_strength / pt_min / pt_max / outerlayer / layer_feasibility`
SLSQP-compatible inequality constraints; each returns a value ≥ 0 when satisfied.

### `max_rebar_layers(dc, cfg, min_spacing=32)`
Returns the maximum even number of layers that physically fit in the cross-section.
