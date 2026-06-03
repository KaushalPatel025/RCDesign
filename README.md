# Structural Design Optimization

A growing collection of **cost and performance optimization algorithms for structural engineering problems**, implemented in Python following Indian Standard (IS) code provisions.

Each algorithm lives in its own folder under `algorithms/` with a self-contained utility module and example notebook.

---

## Algorithms

| # | Algorithm | Code | Status |
|---|-----------|------|--------|
| 1 | [RC Column Design under P-M Loading](algorithms/column_design/) | IS 456:2000 | ✅ Available |
| 2 | RC Beam Design | IS 456:2000 | 🔜 Coming soon |
| 3 | Footing Design | IS 456:2000 | 🔜 Coming soon |

---

## Repository Structure

```
structural-design-optimization/
├── README.md
├── requirements.txt
├── algorithms/
│   ├── column_design/
│   │   ├── __init__.py
│   │   ├── utility.py        ← Core functions (P-M interaction, constraints, cost)
│   │   └── example.ipynb     ← Runnable example with inputs and plots
│   └── <next_algorithm>/
│       ├── __init__.py
│       ├── utility.py
│       └── example.ipynb
└── docs/
    └── column_design.md      ← Theory and function reference
```

Each algorithm folder is fully self-contained — you can copy any single folder and it will run independently.

---

## Quickstart

### 1. Clone and install

```bash
git clone https://github.com/<your-username>/structural-design-optimization.git
cd structural-design-optimization
pip install -r requirements.txt
```

### 2. Run an example

```bash
cd algorithms/column_design
jupyter notebook example.ipynb
```

---

## RC Column Design — Overview

Finds the **minimum-cost rectangular RC column** satisfying P-M interaction under combined axial load and bending.

```python
from algorithms.column_design.utility import PMinteraction, column_geom

# Define geometry
bc, dc = 300, 450          # mm
Asi = [1256.6, 1256.6]     # mm² per layer
yi  = [-189.5, 189.5]      # mm from centroid

Pu, Mu, e = PMinteraction(bc, dc, fck=25, fy=415, Asi=Asi, yi=yi)
```

See [`algorithms/column_design/`](algorithms/column_design/) for the full example.

---

## Contributing

To add a new algorithm:

1. Create a new folder: `algorithms/<your_algorithm>/`
2. Add `__init__.py`, `utility.py`, and `example.ipynb`
3. Follow the same function conventions (objective, constraints, geometry unpacker)
4. Add a row to the table above and a doc page under `docs/`

---

## Requirements

- Python 3.8+
- numpy
- scipy
- matplotlib

---

## License

MIT
