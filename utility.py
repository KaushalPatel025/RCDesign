"""
RC Column Design Optimization Utilities
========================================
Cost-optimal rectangular RC column design under combined axial load (Pu)
and uniaxial bending moment (Mu), per IS 456:2000.

Functions
---------
PMinteraction       : Compute full P-M interaction curve
column_geom         : Unpack optimization vector into column dimensions & steel
safety_check        : Check if (Pu, Mu) point lies inside interaction curve
cost                : Objective — total cost per unit column height (m)
constraint_strength : P-M safety constraint for optimizer
constraint_pt_min   : Minimum reinforcement ratio >= 0.8%
constraint_pt_max   : Maximum reinforcement ratio <= 4%
constraint_outerlayer_rebar_maxarea : Bar count / spacing feasibility in outer layer
constraint_layer_feasibility        : Geometric feasibility of layer layout
max_rebar_layers    : Maximum even number of feasible rebar layers for given section
"""

import numpy as np


# ---------------------------------------------------------------------------
# Steel stress-strain data (IS 456:2000 bilinear curves)
# ---------------------------------------------------------------------------

_STEEL_DATA = {
    250: {
        "strain": np.array([0, 0.000869565, 0.000924, 0.000978, 0.001033,
                            0.00106, 0.001087, 1]),
        "stress": np.array([0, 173.91, 184.78, 195.65, 206.52,
                            211.96, 217.39, 217.5]),
    },
    415: {
        "strain": np.array([0, 0.00144, 0.00163, 0.00192, 0.00241,
                            0.00276, 0.00380, 1]),
        "stress": np.array([0, 288.7, 306.74, 324.78, 342.83,
                            351.85, 360.87, 361.1]),
    },
    500: {
        "strain": np.array([0, 0.00174, 0.00195, 0.00226, 0.00277,
                            0.00312, 0.00417, 1]),
        "stress": np.array([0, 347.83, 369.57, 391.30, 413.04,
                            423.91, 434.78, 435]),
    },
}


def _get_steel_curves(fy):
    if fy not in _STEEL_DATA:
        raise ValueError(f"fy must be one of {list(_STEEL_DATA.keys())}, got {fy}")
    return _STEEL_DATA[fy]["strain"], _STEEL_DATA[fy]["stress"]


def _concrete_stress(esi, fck):
    """IS 456 parabolic-rectangular concrete stress at strain esi (scalar or array)."""
    esi = np.asarray(esi)
    fci = np.where(
        esi < 0, 0.0,
        np.where(
            esi >= 0.002, 0.447 * fck,
            0.447 * fck * (2 * (esi / 0.002) - (esi / 0.002) ** 2),
        ),
    )
    return fci


# ---------------------------------------------------------------------------
# Core: P-M Interaction Curve
# ---------------------------------------------------------------------------

def PMinteraction(bc, dc, fck, fy, Asi, yi):
    """
    Compute the P-M interaction curve for a rectangular RC column (IS 456:2000).

    Parameters
    ----------
    bc  : float  — column width (mm), axis parallel to NA
    dc  : float  — column depth (mm)
    fck : float  — characteristic concrete compressive strength (MPa)
    fy  : int    — steel yield strength (MPa): 250, 415, or 500
    Asi : array  — steel area in each layer (mm²), shape (n_layers,)
    yi  : array  — distance of each layer from centroidal axis (mm)

    Returns
    -------
    Pu  : ndarray — axial capacity values (N)
    Mu  : ndarray — moment capacity values (N·mm)
    e   : ndarray — eccentricity = Mu / Pu (mm)
    """
    Asi = np.asarray(Asi)
    yi  = np.asarray(yi)
    strain, stress = _get_steel_curves(fy)

    XuD = np.append(np.linspace(0.01, 5, 500), 50)
    Pu, Mu, e = [], [], []

    for i in XuD:
        Xu = i * dc

        # Steel strains at each layer
        if i <= 1:
            esi = 0.0035 * ((Xu - dc / 2 + yi) / Xu)
        else:
            esi = 0.002 * (1 + (yi - dc / 14) / (Xu - (3 / 7) * dc))

        fsi = np.interp(np.abs(esi), strain, stress) * np.sign(esi)
        fci = _concrete_stress(esi, fck)

        # Stress-block parameters
        if i <= 1:
            a    = 0.362 * Xu / dc
            xbar = 0.416 * Xu
        else:
            g    = 16 / ((7 * Xu / dc - 3) ** 2)
            a    = 0.447 * (1 - 4 * g / 21)
            xbar = (0.5 - 8 * g / 49) * (dc / (1 - 4 * g / 21))

        Cc = a * fck * bc * dc
        Cs = np.sum((fsi - fci) * Asi)
        C  = Cc + Cs

        Mc = Cc * (0.5 * dc - xbar)
        Ms = np.sum((fsi - fci) * Asi * yi)

        Pu.append(C)
        Mu.append(Mc + Ms)
        e.append((Mc + Ms) / C)

    Pu = np.array(Pu)
    Mu = np.array(Mu)
    e  = np.array(e)
    return Pu, Mu, e


# ---------------------------------------------------------------------------
# Geometry helper
# ---------------------------------------------------------------------------

def column_geom(x, n_layers, cfg):
    """
    Unpack the SLSQP optimization vector into column dimensions and steel layout.

    x layout:  [bc, dc, Asi_layer_1, ..., Asi_layer_(n/2)]
    Reinforcement is symmetric about the centroidal axis.

    Parameters
    ----------
    x        : array-like — optimization variable vector
    n_layers : int        — total number of rebar layers (must be even)
    cfg      : dict       — configuration with keys: cover, tie_dia, d_max

    Returns
    -------
    bc  : float   — column width (mm)
    dc  : float   — column depth (mm)
    Asi : ndarray — steel area per layer (mm²), full symmetric array
    yi  : ndarray — layer positions from centroid (mm)
    """
    bc  = x[0]
    dc  = x[1]
    Asi_half = np.array(x[2:2 + int(n_layers / 2)])
    Asi = np.concatenate([Asi_half, Asi_half[::-1]])

    deff = dc - 2 * cfg['cover'] - 2 * cfg['tie_dia'] - cfg['d_max']
    yi   = np.linspace(-deff / 2, deff / 2, n_layers)

    return bc, dc, Asi, yi


def max_rebar_layers(dc, cfg, min_spacing=32.0):
    """
    Maximum even number of feasible rebar layers for a given column depth.

    Parameters
    ----------
    dc          : float — column depth (mm)
    cfg         : dict  — configuration with keys: cover, tie_dia, d_max
    min_spacing : float — minimum clear spacing between layers (mm), default 32

    Returns
    -------
    int — maximum even number of layers (minimum 2)
    """
    clear_depth  = dc - 2 * cfg['cover'] - 2 * cfg['tie_dia']
    n_layers_max = int(clear_depth // (cfg['d_max'] + min_spacing))
    if n_layers_max % 2 != 0:
        n_layers_max -= 1
    return max(n_layers_max, 2)


# ---------------------------------------------------------------------------
# Safety check
# ---------------------------------------------------------------------------

def safety_check(bc, dc, fck, fy, Asi, yi, Pu_applied, Mu_applied):
    """
    Check whether an applied (Pu, Mu) point lies inside the P-M interaction curve.

    Returns
    -------
    float
        Positive  → safe (margin = M_capacity - Mu_applied)
        Negative  → unsafe or Pu outside curve bounds
    """
    Pu, Mu, _ = PMinteraction(bc, dc, fck, fy, Asi, yi)

    if Pu_applied < Pu.min() or Pu_applied > Pu.max():
        return -1.0

    M_max = np.interp(Pu_applied, Pu, Mu)
    return M_max - Mu_applied


# ---------------------------------------------------------------------------
# Objective function
# ---------------------------------------------------------------------------

def cost(x, n_layers, cost_conc, cost_steel, cfg):
    """
    Total material cost per unit column height (m).

    Cost = concrete volume cost  +  steel mass cost
         = (bc·dc / 10⁶) · cost_conc  +  (ΣAsi · 7850 / 10⁶) · cost_steel

    Parameters
    ----------
    x          : array-like — optimization variable vector
    n_layers   : int        — number of rebar layers
    cost_conc  : float      — cost of concrete per m³ (₹ or any currency)
    cost_steel : float      — cost of steel per kg
    cfg        : dict       — configuration dict

    Returns
    -------
    float — total cost per metre height
    """
    bc, dc, Asi, _ = column_geom(x, n_layers, cfg)
    steel_area = np.sum(Asi)
    return (bc * dc / 1e6) * cost_conc + (steel_area * 7850 / 1e6) * cost_steel


# ---------------------------------------------------------------------------
# Constraints for SLSQP
# ---------------------------------------------------------------------------

def constraint_strength(x, n_layers, fck, fy, Pu_applied, Mu_applied, cfg):
    """P-M safety constraint: returns positive if design is safe."""
    bc, dc, Asi, yi = column_geom(x, n_layers, cfg)
    return safety_check(bc, dc, fck, fy, Asi, yi, Pu_applied, Mu_applied)


def constraint_pt_min(x, n_layers, cfg):
    """Reinforcement ratio >= 0.8% (IS 456 cl. 26.5.3.1)."""
    bc, dc, Asi, _ = column_geom(x, n_layers, cfg)
    return np.sum(Asi) / (bc * dc) - 0.008


def constraint_pt_max(x, n_layers, cfg):
    """Reinforcement ratio <= 4% (IS 456 cl. 26.5.3.1)."""
    bc, dc, Asi, _ = column_geom(x, n_layers, cfg)
    return 0.04 - np.sum(Asi) / (bc * dc)


def constraint_outerlayer_rebar_maxarea(x, n_layers, cfg, spacing_rule=None):
    """
    Outer-layer bar area must not exceed the maximum area that can be physically
    accommodated across the column width respecting minimum clear spacing.
    """
    if spacing_rule is None:
        spacing_rule = lambda d: max(25.0, d)

    bc, dc, Asi, _ = column_geom(x, n_layers, cfg)
    avail = bc - 2.0 * cfg['cover'] - 2.0 * cfg['tie_dia']
    if avail <= 0:
        return -1.0

    d       = cfg['d_max']
    spacing = spacing_rule(d)
    N_max   = int((avail + spacing) // (d + spacing))
    N_max   = max(N_max, 0)

    outer_layer_maxarea = N_max * (np.pi / 4.0) * d ** 2
    return outer_layer_maxarea - Asi[0]


def constraint_layer_feasibility(x, n_layers, cfg):
    """
    Total depth required for all layers (including spacing) must fit within
    the clear depth of the section.
    """
    bc, dc, Asi, _ = column_geom(x, n_layers, cfg)
    clear_depth = dc - 2 * cfg['cover'] - 2 * cfg['tie_dia']
    s_min       = max(cfg['d_max'], 25)
    d_req       = (n_layers - 1) * s_min + n_layers * cfg['d_max']
    return clear_depth - d_req
