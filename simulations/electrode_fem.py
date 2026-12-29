"""
electrode_fem.py - finite element lead fields of the DBS lead and of the
intraoperative microelectrode, following the recording model of Lempka &
McIntyre (2013, PLoS One 8:e59839) and Maling et al. (2018, J Neurophysiol
120:1932).

Reciprocity: the potential recorded by a contact (relative to a ground at
infinity) is  V = sum_k T(x_k) I_k,  where I_k are the transmembrane currents
of the neuron compartments at positions x_k and T(x) is the potential at x per
unit current injected through the contact, with the other conductors
floating. T is computed once per contact on an axisymmetric (r, z) mesh,
stored in an .npz file, and interpolated at the neuron compartments
(transfer_matrix()).

Geometry (mm; z along the electrode axis, z = 0 at the distal tip):

  DBS lead, Medtronic 3389: diameter 1.27 mm, hemispherical insulating tip,
  four ring contacts 1.5 mm tall separated by 0.5 mm, the distal contact
  starting 1.5 mm from the tip (C0 1.5-3.0, C1 3.5-5.0, C2 5.5-7.0,
  C3 7.5-9.0), insulating body above.

  FHC-type microelectrode: shaft diameter 0.125 mm; exposed conical tip
  0.05 mm long (base radius 8 um, ~1,250 um^2), insulated taper to the full
  shaft radius with a 16 deg tip angle (taper length 0.39 mm); guide cannula
  of outer diameter 0.56 mm starting 10 mm above the tip, whose lowest 1 mm
  (side and bottom face) is exposed and serves as the reference
  (microelectrode signal = tip - cannula).

  Tissue: 0.3 S/m (as in the point-electrode model). Encapsulation: a 0.1-mm
  layer at 0.032 S/m around the chronically implanted DBS lead (Lempka &
  McIntyre 2013). The intraoperative microelectrode has no encapsulation.
  Outer boundary: grounded sphere of radius 50 mm. Contacts and cannula are
  equipotential conductors; contacts that are not recording float (zero net
  current).

The repository ships the two lead fields used in the paper
(leadfields/leadfield_dbs3389.npz, leadfields/leadfield_fhc.npz). Rebuilding
them needs two extra packages, `triangle` (meshing) and `scikit-fem`:

    python electrode_fem.py dbs3389      # -> leadfield_dbs3389.npz (with encapsulation)
    python electrode_fem.py fhc          # -> leadfield_fhc.npz     (no encapsulation)

Only LeadField and transfer_matrix() are needed to run simulations; they use
numpy and matplotlib only.
"""
import numpy as np

SIGMA = 0.3            # tissue conductivity, S/m
SIGMA_LAYER = 0.032    # encapsulation conductivity, S/m
LAYER = 0.1            # encapsulation thickness, mm
R_OUT = 50.0           # radius of the grounded outer boundary, mm


# ---------------------------------------------------------------------------
# Geometry: boundary of the electrode in the (r, z) half-plane, with labels
# (-1 = insulator, k = conductor k) and target mesh sizes per segment
# ---------------------------------------------------------------------------
def _arc(c, rad, th0, th1, n):
    th = np.linspace(th0, th1, n)
    return np.c_[c[0] + rad * np.cos(th), c[1] + rad * np.sin(th)]


def geometry_dbs3389(n_arc=40):
    a = 0.635
    zc = 1.5 + 3.75                                   # middle of the contact array
    z_top = zc + np.sqrt(R_OUT ** 2 - a ** 2)
    tip = _arc((0.0, a), a, -np.pi / 2, 0.0, n_arc)   # apex (0, 0) -> (a, a)
    zs = [1.5, 3.0, 3.5, 5.0, 5.5, 7.0, 7.5, 9.0]     # contact edges
    side = np.array([[a, z] for z in zs + [z_top]])
    poly = np.vstack([tip, side])
    lab = np.full(len(poly) - 1, -1)
    for k in range(4):                                # segment zs[2k] -> zs[2k+1]
        lab[n_arc + 2 * k] = k
    hseg = np.full(len(poly) - 1, 0.01)
    hseg[-1] = 0.02
    return dict(name="dbs3389", poly=poly, lab=lab, names=["C0", "C1", "C2", "C3"], zc=zc,
                hseg=hseg, hmin=0.01, grow=0.12, hmax=4.0, radius=a, z_range=(0.0, z_top),
                encapsulation=True)


def geometry_fhc(n_tip=12, taper=None):
    rt, ht = 0.008, 0.05                    # exposed cone: base radius, height
    rs, zcan, rc = 0.0625, 10.0, 0.28       # shaft radius, cannula start, cannula radius
    if taper is None:                       # 16 deg full tip angle
        taper = (rs - rt) / np.tan(np.deg2rad(8.0))
    zc = 0.0
    z_top = zc + np.sqrt(R_OUT ** 2 - rc ** 2)
    cone = np.c_[np.linspace(0, rt, n_tip), np.linspace(0, ht, n_tip)]
    poly = np.vstack([cone, [[rs, ht + taper], [rs, zcan], [rc, zcan], [rc, zcan + 1.0], [rc, z_top]]])
    lab = np.full(len(poly) - 1, -1)
    lab[:n_tip - 1] = 0                     # exposed tip
    i_can = n_tip - 1 + 2                   # bottom face of the cannula
    lab[i_can] = 1
    lab[i_can + 1] = 1                      # exposed side of the cannula
    hseg = np.full(len(poly) - 1, 0.005)    # insulated shaft
    hseg[:n_tip - 1] = 0.0008               # exposed tip
    hseg[n_tip - 1] = 0.002                 # taper next to the tip
    hseg[i_can:] = 0.02                     # cannula
    return dict(name="fhc", poly=poly, lab=lab, names=["tip", "cannula"], zc=zc, hseg=hseg,
                hmin=0.0008, grow=0.12, hmax=4.0, radius=rs, z_range=(0.0, z_top),
                encapsulation=False)


# ---------------------------------------------------------------------------
# Mesh
# ---------------------------------------------------------------------------
def _seg_dist(P, A, B):
    """Distance of points P (n, 2) to segments A -> B (m, 2); returns (n,) and argmin."""
    AB = B - A
    L2 = np.maximum((AB ** 2).sum(1), 1e-30)
    d = np.full(len(P), np.inf)
    arg = np.zeros(len(P), int)
    for j in range(len(A)):
        t = np.clip(((P - A[j]) @ AB[j]) / L2[j], 0, 1)
        dj = np.hypot(*(P - (A[j] + t[:, None] * AB[j])).T)
        m = dj < d
        d[m], arg[m] = dj[m], j
    return d, arg


def build_mesh(g, n_outer=240, max_iter=12, verbose=True):
    """Triangular mesh of the (r, z) domain between the electrode and the
    outer sphere, refined near the electrode (size hseg + grow * distance)."""
    import triangle as tr
    poly, zc = g["poly"], g["zc"]
    th_top = np.arctan2(poly[-1, 1] - zc, poly[-1, 0])
    outer = _arc((0.0, zc), R_OUT, th_top, -np.pi / 2, n_outer)[1:-1]
    verts = np.vstack([[[0.0, zc - R_OUT]], poly, outer])
    n = len(verts)
    segs = np.c_[np.arange(n), (np.arange(n) + 1) % n]
    A, B = poly[:-1], poly[1:]
    hseg = g["hseg"]

    def size(P):
        h = np.full(len(P), g["hmax"])
        AB = B - A
        L2 = np.maximum((AB ** 2).sum(1), 1e-30)
        for j in range(len(A)):
            tt = np.clip(((P - A[j]) @ AB[j]) / L2[j], 0, 1)
            dj = np.hypot(*(P - (A[j] + tt[:, None] * AB[j])).T)
            h = np.minimum(h, hseg[j] + g["grow"] * dj)
        return h

    T = tr.triangulate(dict(vertices=verts, segments=segs), "pq30a%f" % (g["hmax"] ** 2))
    for it in range(max_iter):
        P, t = T["vertices"], T["triangles"]
        cen = P[t].mean(1)
        e1, e2 = P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]
        area = 0.5 * np.abs(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])
        target = 0.433 * size(cen) ** 2
        frac = np.mean(area > 1.5 * target)
        if verbose:
            print(f"  mesh iteration {it}: {len(t)} triangles, {frac:.3%} too large")
        if frac < 1e-4:
            break
        T["triangle_max_area"] = np.minimum(area, target)[:, None]
        T = tr.triangulate(T, "rpq30a")
    return T["vertices"], T["triangles"]


# ---------------------------------------------------------------------------
# Solve
# ---------------------------------------------------------------------------
def solve_lead_fields(g, P, t, encapsulation=None, verbose=True):
    """Return {contact name: nodal transfer field T (Ohm)} for unit current
    through each conductor in turn (others floating, ground at R_OUT)."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    import skfem
    from skfem.helpers import dot, grad

    if encapsulation is None:
        encapsulation = g["encapsulation"]
    mesh = skfem.MeshTri(P.T.copy(), t.T.copy())
    basis = skfem.Basis(mesh, skfem.ElementTriP1())
    cen = P[t].mean(1)
    dcen, _ = _seg_dist(cen, g["poly"][:-1], g["poly"][1:])
    sig = np.where(dcen < LAYER, SIGMA_LAYER, SIGMA) if encapsulation else np.full(len(t), SIGMA)
    sig_f = basis.with_element(skfem.ElementTriP0()).interpolate(sig)

    @skfem.BilinearForm
    def a(u, v, w):                      # axisymmetric Laplacian: weight r
        return w.s * dot(grad(u), grad(v)) * w.x[0]

    K = a.assemble(basis, s=sig_f).tocsr()
    bf = mesh.boundary_facets()
    fn = mesh.facets[:, bf]
    mid = 0.5 * (P[fn[0]] + P[fn[1]])
    d, arg = _seg_dist(mid, g["poly"][:-1], g["poly"][1:])
    on_el = d < g["hmin"] * 0.05
    lab = np.where(on_el, g["lab"][arg], -2)
    outer = (np.hypot(mid[:, 0], mid[:, 1] - g["zc"]) > R_OUT * 0.995) & ~on_el
    cond_nodes = {k: np.unique(fn[:, lab == k]) for k in range(len(g["names"]))}
    outer_nodes = np.unique(fn[:, outer])
    nN = P.shape[0]
    out = {}
    for rec in range(len(g["names"])):
        # each floating conductor becomes a single unknown
        idx = np.arange(nN)
        nxt = nN
        for k, nodes in cond_nodes.items():
            if k != rec:
                idx[nodes] = nxt
                nxt += 1
        uniq, inv = np.unique(idx, return_inverse=True)
        Pm = sp.csr_matrix((np.ones(nN), (np.arange(nN), inv)), shape=(nN, len(uniq)))
        Kr = (Pm.T @ K @ Pm).tocsr()
        phi_r = np.zeros(len(uniq))
        D = np.zeros(len(uniq), bool)
        D[inv[cond_nodes[rec]]] = True
        phi_r[inv[cond_nodes[rec]]] = 1.0          # recording conductor at 1 V
        D[inv[outer_nodes]] = True                 # ground
        F = ~D
        phi_r[F] = spla.spsolve(Kr[F][:, F].tocsc(), -Kr[F][:, D] @ phi_r[D])
        phi = Pm @ phi_r
        I = 2 * np.pi * (K @ phi)[cond_nodes[rec]].sum() * 1e-3   # injected current (A); mm -> m
        out[g["names"][rec]] = phi / I
        if verbose:
            fl = {g["names"][k]: round(float(phi[cond_nodes[k][0]]), 4) for k in cond_nodes if k != rec}
            print(f"  {g['names'][rec]}: access resistance {1 / I:.1f} Ohm, floating conductors at {fl} V")
    return out


def build_and_save(which, path, encapsulation=None, verbose=True):
    """Build the mesh, solve all contacts and save the lead field to path.
    which: "dbs3389" or "fhc"; encapsulation: None = default of the geometry
    (DBS lead: yes; microelectrode: no)."""
    g = geometry_dbs3389() if which == "dbs3389" else geometry_fhc()
    enc = g["encapsulation"] if encapsulation is None else encapsulation
    P, t = build_mesh(g, verbose=verbose)
    fields = solve_lead_fields(g, P, t, encapsulation=enc, verbose=verbose)
    np.savez_compressed(path, P=P, t=t, poly=g["poly"], names=np.array(g["names"]),
                        radius=g["radius"], z_range=np.array(g["z_range"]), encapsulation=enc,
                        **{f"T_{k}": v for k, v in fields.items()})
    return path


# ---------------------------------------------------------------------------
# Use with neurons
# ---------------------------------------------------------------------------
class LeadField:
    """Stored transfer fields, interpolated linearly on the mesh. The
    electrode axis is parallel to the model z axis, through (x0, y0), with
    the tip at z0 and the shaft pointing to +z."""

    def __init__(self, path):
        import matplotlib.tri as mtri
        z = np.load(path, allow_pickle=True)
        self.P, self.t, self.poly = z["P"], z["t"], z["poly"]
        self.names = list(z["names"])
        tri = mtri.Triangulation(self.P[:, 0], self.P[:, 1], self.t)
        self.interp = {n: mtri.LinearTriInterpolator(tri, z[f"T_{n}"]) for n in self.names}
        self._finder = tri.get_trifinder()

    def T(self, name, r_mm, z_mm):
        """Transfer field (Ohm) at cylindrical coordinates (mm); NaN inside the electrode."""
        return np.asarray(self.interp[name](r_mm, z_mm).filled(np.nan))

    def inside(self, r_mm, z_mm):
        """True for points inside the electrode (outside the meshed tissue)."""
        return self._finder(r_mm, z_mm) < 0


def transfer_matrix(cell, lf, contacts, x0=0.0, y0=0.0, z0=0.0, n_sub=5):
    """Mapping matrix (n_contacts x n_segments, mV/nA) for an LFPy cell.

    T is averaged over n_sub points along each segment (similar to the
    line-source approximation of the point electrodes). contacts: names, or
    (name_plus, name_minus) tuples for differential signals (bipolar
    montages, or microelectrode tip referenced to the cannula).
    Returns (M, inside), inside = True if any sample point lies inside the
    electrode (such a neuron is excluded from that electrode's signal)."""
    s = (np.arange(n_sub) + 0.5) / n_sub
    X = cell.x[:, :1] + (cell.x[:, 1:] - cell.x[:, :1]) * s
    Y = cell.y[:, :1] + (cell.y[:, 1:] - cell.y[:, :1]) * s
    Z = cell.z[:, :1] + (cell.z[:, 1:] - cell.z[:, :1]) * s
    r = np.hypot(X - x0, Y - y0) * 1e-3
    z = (Z - z0) * 1e-3
    rows, inside = [], False
    for c in contacts:
        Tv = lf.T(c[0], r, z) - lf.T(c[1], r, z) if isinstance(c, (tuple, list)) else lf.T(c, r, z)
        if np.any(np.isnan(Tv)):
            inside = True
            Tv = np.nan_to_num(Tv)
        rows.append(Tv.mean(1) * 1e-6)          # Ohm -> mV/nA
    return np.array(rows), inside


if __name__ == "__main__":
    import sys
    which = sys.argv[1] if len(sys.argv) > 1 else "dbs3389"
    if which not in ("dbs3389", "fhc"):
        sys.exit("usage: python electrode_fem.py [dbs3389|fhc]")
    print("saved", build_and_save(which, f"leadfield_{which}.npz"))
