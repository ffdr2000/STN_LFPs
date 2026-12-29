"""
electrodes.py - recording electrodes.

Every electrode is described by a small dict (a "spec") and turned into rows
of a mapping matrix M (mV/nA) for one neuron, so that the potential is
V(t) = M @ I(t), with I(t) the transmembrane currents of the neuron's
compartments. The LFP of the population is the sum over neurons.

Electrode specs
---------------
Point electrodes (potential at a point, line-source approximation, 0.3 S/m;
the electrode used in the main analyses of the paper):

    {"type": "point", "xyz": [[x, y, z], ...], "names": ["p0", ...]}       # um

Cylindrical contacts: potential averaged over the contact surface in a
homogeneous medium (isolates the effect of contact size, without the lead):

    {"type": "cylinder", "axis_xy": (0, 0), "tip_z": 0, "radius": 635,
     "contacts": [(z_start, z_end), ...],   # um above tip_z; default: Medtronic 3389
     "spacing_um": 50, "solid": True, "names": [...]}

    solid=True: the lead body (radius, from tip_z upward) displaces tissue,
    so neurons crossing it are re-oriented or excluded (see "scenes" below);
    solid=False: virtual surface in intact tissue.

Finite element lead fields (electrode_fem.py), including the insulating
body, the conductors and, for the DBS lead, the encapsulation layer:

    {"type": "fem", "file": "leadfield_dbs3389.npz", "contacts": ["C0", "C1", ...],
     "axis_xy": (0, 0), "tip_z": 0}
    {"type": "fem", "file": "leadfield_fhc.npz", "contacts": ["tip", "cannula"], ...}

    A contact may also be a pair ("C1", "C2") for a differential signal.
    Relative file names are looked up in the leadfields/ folder.

Scenes
------
A neuron's transmembrane currents do not depend on where it is or how it is
oriented, so one simulation can be recorded under several tissue geometries.
Electrodes that coexist physically share a "scene" (spec key "scene",
default "default"). For example, scene "no_lead" holds the intraoperative
microelectrode in intact tissue and scene "lead" the implanted DBS lead.
In each scene, a neuron whose processes cross an electrode is re-oriented
(new random rotation around its soma, same activity) until it fits; if its
soma lies inside the electrode it is excluded from that scene's rows.
Row names are prefixed with "<scene>:" unless the scene is "default".
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LEADFIELD_DIR = os.path.join(HERE, "leadfields")
SIGMA = 0.3                                     # S/m

# Medtronic 3389 contacts, um above the tip: C0, C1, C2, C3
DBS3389_CONTACTS_UM = [(1500, 3000), (3500, 5000), (5500, 7000), (7500, 9000)]
DBS3389_RADIUS_UM = 635.0

_LEADFIELDS = {}


def leadfield_path(name):
    """Absolute path of a lead-field file (relative names: leadfields/ folder)."""
    return name if os.path.isabs(name) or os.path.exists(name) else os.path.join(LEADFIELD_DIR, name)


def load_leadfield(name):
    """LeadField object, cached per process."""
    path = leadfield_path(name)
    if path not in _LEADFIELDS:
        import electrode_fem
        _LEADFIELDS[path] = electrode_fem.LeadField(path)
    return _LEADFIELDS[path]


class MatrixProbe:
    """Minimal LFPy probe: a fixed mapping matrix applied at every time step
    during the simulation (the transmembrane currents are never stored)."""

    def __init__(self, M):
        self.M = np.asarray(M)
        self.data = None

    def get_transformation_matrix(self):
        return self.M


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------
def overlaps(cell, spec):
    """True if any compartment of the cell lies inside this electrode."""
    t = spec["type"]
    if t == "point":
        return False
    x0, y0 = spec.get("axis_xy", (0.0, 0.0))
    z0 = spec.get("tip_z", 0.0)
    if t == "cylinder":
        if not spec.get("solid", True):
            return False
        a = spec.get("radius", DBS3389_RADIUS_UM)
        r = np.hypot(cell.x - x0, cell.y - y0)
        return bool(np.any((r < a) & (cell.z > z0)))
    lf = load_leadfield(spec["file"])
    s = np.linspace(0, 1, 5)
    X = cell.x[:, :1] + (cell.x[:, 1:] - cell.x[:, :1]) * s
    Y = cell.y[:, :1] + (cell.y[:, 1:] - cell.y[:, :1]) * s
    Z = cell.z[:, :1] + (cell.z[:, 1:] - cell.z[:, :1]) * s
    return bool(np.any(lf.inside(np.hypot(X - x0, Y - y0) * 1e-3, (Z - z0) * 1e-3)))


def displaced_position(pos, specs):
    """Sensitivity variant: tissue pushed outward by the lead instead of
    removed. If a spec of the scene has "displace_tissue": True, a soma
    above the lead tip at distance r from the axis is moved radially to
    r' = sqrt(r^2 + a^2) (a = lead radius). This maps the whole tissue,
    including the lead's volume, onto the region outside the lead, keeping
    the number of neurons and a uniform density. Returns pos itself (same
    object) if no spec asks for it."""
    for sp_ in specs:
        if sp_.get("displace_tissue"):
            x0, y0 = sp_.get("axis_xy", (0.0, 0.0))
            z0 = sp_.get("tip_z", 0.0)
            a = sp_.get("radius", DBS3389_RADIUS_UM)
            dx, dy = pos[0] - x0, pos[1] - y0
            r = np.hypot(dx, dy)
            if pos[2] <= z0:
                return pos
            r_new = np.sqrt(r ** 2 + a ** 2)
            if r == 0:
                return (x0 + r_new, y0, pos[2])
            return (x0 + dx * r_new / r, y0 + dy * r_new / r, pos[2])
    return pos


def reorient_to_avoid(cell, specs, cell_index, seed, pos, max_tries=200):
    """If the neuron's processes cross an electrode of this scene, draw new
    random orientations (same soma position, same activity) until they do
    not. Returns (rotation used or None, number of tries); None with 0
    tries means no overlap (or soma inside an electrode: no orientation can
    fit, and the neuron stays excluded)."""
    if not any(overlaps(cell, sp_) for sp_ in specs):
        return None, 0
    sx, sy, sz = cell.x[0].mean(), cell.y[0].mean(), cell.z[0].mean()
    for sp_ in specs:
        if sp_["type"] == "point" or (sp_["type"] == "cylinder" and not sp_.get("solid", True)):
            continue
        x0, y0 = sp_.get("axis_xy", (0.0, 0.0))
        z0 = sp_.get("tip_z", 0.0)
        rs, zs = np.hypot(sx - x0, sy - y0), sz - z0
        if sp_["type"] == "cylinder":
            if rs < sp_.get("radius", DBS3389_RADIUS_UM) and zs > 0:
                return None, 0
        elif load_leadfield(sp_["file"]).inside(np.array([rs * 1e-3]), np.array([zs * 1e-3]))[0]:
            return None, 0
    rng = np.random.default_rng(np.random.SeedSequence([seed, cell_index, 777]))
    for k in range(1, max_tries + 1):
        rot = rng.uniform(0, 2 * np.pi, 3)
        cell.set_pos(0, 0, 0)
        cell.set_rotation(x=rot[0], y=rot[1], z=rot[2])   # composes with the current rotation
        cell.set_pos(*pos)
        if not any(overlaps(cell, sp_) for sp_ in specs):
            return rot, k
    return None, max_tries


# ---------------------------------------------------------------------------
# Mapping rows
# ---------------------------------------------------------------------------
def electrode_rows(cell, spec):
    """Mapping rows (n_rows x n_segments, mV/nA), row names, and a flag that
    is True if the neuron lies (partly) inside the electrode."""
    import LFPy
    t = spec["type"]
    if t == "point":
        xyz = np.atleast_2d(spec["xyz"]).astype(float)
        el = LFPy.RecExtElectrode(cell, sigma=SIGMA, x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2],
                                  method="linesource")
        names = spec.get("names", [f"p{i}" for i in range(len(xyz))])
        return el.get_transformation_matrix(), names, False
    x0, y0 = spec.get("axis_xy", (0.0, 0.0))
    z0 = spec.get("tip_z", 0.0)
    if t == "cylinder":
        a = spec.get("radius", DBS3389_RADIUS_UM)
        nphi, nz = spec.get("n_phi", 36), spec.get("n_z", 11)
        sp_um = spec.get("spacing_um")       # sample the surface at least this densely
        if sp_um:
            nphi = max(nphi, int(np.ceil(2 * np.pi * a / sp_um)))
        ph = np.linspace(0, 2 * np.pi, nphi, endpoint=False)
        rows, names = [], []
        cnames = spec.get("names")
        for k, (za, zb) in enumerate(spec.get("contacts", DBS3389_CONTACTS_UM)):
            nz_k = max(nz, int(np.ceil((zb - za) / sp_um)) + 1) if sp_um else nz
            PH, ZZ = np.meshgrid(ph, z0 + np.linspace(za, zb, nz_k))
            el = LFPy.RecExtElectrode(cell, sigma=SIGMA, x=(x0 + a * np.cos(PH)).ravel(),
                                      y=(y0 + a * np.sin(PH)).ravel(), z=ZZ.ravel(),
                                      method="linesource")
            rows.append(el.get_transformation_matrix().mean(0))
            names.append(cnames[k] if cnames else f"cyl{k}")
        return np.array(rows), names, overlaps(cell, spec)
    if t == "fem":
        import electrode_fem
        lf = load_leadfield(spec["file"])
        contacts = spec.get("contacts", lf.names)
        M, inside = electrode_fem.transfer_matrix(cell, lf, contacts, x0, y0, z0)
        names = [c if isinstance(c, str) else f"{c[0]}-{c[1]}" for c in contacts]
        return M, names, inside
    raise ValueError(f"unknown electrode type {t!r}")


def spec_row_names(spec):
    """Row names a spec will produce (without the scene prefix)."""
    t = spec["type"]
    if t == "point":
        return spec.get("names", [f"p{i}" for i in range(len(np.atleast_2d(spec["xyz"])))])
    if t == "cylinder":
        n = len(spec.get("contacts", DBS3389_CONTACTS_UM))
        return spec.get("names") or [f"cyl{k}" for k in range(n)]
    contacts = spec.get("contacts") or load_leadfield(spec["file"]).names
    return [c if isinstance(c, str) else f"{c[0]}-{c[1]}" for c in contacts]


def point_electrodes(preset):
    """Point-electrode sets used for the 600-um sphere:
      "center": one electrode at the centre of the population
      "seven":  the centre and six points 300 um away along +-x, +-y, +-z
                (beta runs of Fig. 4A-D)
      "linear": 32 contacts along the z axis, z = -800 ... 750 um in 50-um
                steps (depth profiles; Fig. 4E-H uses the five contacts at
                z = -400, -200, 0, 200, 400 um)
    """
    if preset == "center":
        xyz, names = [[0.0, 0.0, 0.0]], ["center"]
    elif preset == "seven":
        xyz = [[0, 0, 0], [300, 0, 0], [-300, 0, 0], [0, 300, 0], [0, -300, 0], [0, 0, 300], [0, 0, -300]]
        names = ["center", "x+300", "x-300", "y+300", "y-300", "z+300", "z-300"]
    elif preset == "linear":
        z = np.arange(-800, 800, 50)
        xyz, names = [[0.0, 0.0, float(zz)] for zz in z], [f"z{zz:g}" for zz in z]
    else:
        raise ValueError(f"unknown preset {preset!r} (center, seven, linear)")
    return {"type": "point", "xyz": np.array(xyz, float), "names": names}
