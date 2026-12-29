"""
stn_model.py - simulation of one STN neuron and of its contribution to the
extracellular potential.

Model (Methods 4.1-4.2 of the paper; Supplementary Table S1):
  * Multicompartment STN projection neuron (Miocinovic et al. 2006; axon
    removed), files n17_full9_fem_type1RD_Gillies_mod.hoc and
    remove_axon_complete.hoc in Single_neuron_model/.
  * 883 pallidal GABA-A synapses (Exp2Syn, rise 1.1 ms, decay 7.8 ms,
    E = -80 mV, 0.28 nS) on soma and dendrites within 100 um of the soma, and
    2,207 cortical AMPA synapses (rise 0.1 ms, decay 3 ms, E = 0 mV, 15 nS) on
    the more distal dendrites; sites drawn in proportion to membrane area.
  * Random orientation (three rotation angles uniform in [0, 2*pi)) and
    initial potential uniform in [-70, -50] mV.
  * Afferent spike trains from inputs.py.
  * Extracellular potential computed during the simulation from the
    transmembrane currents (electrodes.py).

Computational choices (they do not change the results):
  * All synapses of one type on the same compartment share one Exp2Syn fed
    by the merged spike trains (Exp2Syn is linear and all synapses of a type
    have the same kinetics, reversal potential and weight), which reduces
    ~3,090 point processes to ~290.
  * The electrode mapping is applied at every time step (LFPy probe), so
    transmembrane currents are never stored.

Random numbers: each neuron has three independent streams derived from
(seed, neuron index): geometry (initial potential, rotation, synapse
sites), excitatory inputs and inhibitory inputs. A neuron's activity
therefore depends only on its index and on the input parameters, not on its
position or on the other neurons, so the same neuron can be placed elsewhere
(e.g. shuffled positions) or simulated under different input conditions
with everything else unchanged.

Configuration: a dict `cfg`; see population.default_config() for all keys.
"""
from os.path import join

import numpy as np

import electrodes
import inputs

CELL_FILE = "n17_full9_fem_type1RD_Gillies_mod.hoc"
REMOVE_AXON_FILE = "remove_axon_complete.hoc"

SYN_EXC = dict(e=0.0, weight=0.015, tau1=0.1, tau2=3.0)       # weight in uS (15 nS)
SYN_INH = dict(e=-80.0, weight=0.00028, tau1=1.1, tau2=7.8)   # 0.28 nS
PERISOMATIC_UM = 100.0          # inhibitory synapses within this distance of the soma
SPIKE_THRESHOLD_MV = -10.0      # somatic spikes: upward crossings

_LOADED = set()


# ---------------------------------------------------------------------------
# Cell and synapses
# ---------------------------------------------------------------------------
def load_mechanisms(model_folder):
    """Load the compiled NEURON mechanisms once per process."""
    import neuron
    if model_folder not in _LOADED:
        neuron.load_mechanisms(model_folder)
        _LOADED.add(model_folder)


def make_cell(model_folder, dt, tstop, v_init, tstart=-100.0):
    """LFPy cell of the STN neuron (soma at the origin, before rotation)."""
    import LFPy
    load_mechanisms(model_folder)
    return LFPy.Cell(morphology=join(model_folder, CELL_FILE), passive=False, nsegs_method=None,
                     dt=dt, tstart=tstart, tstop=tstop, v_init=v_init, pt3d=True,
                     extracellular=False,   # only needed to apply extracellular stimulation
                     custom_code=[join(model_folder, REMOVE_AXON_FILE)])


def synapse_targets(cell):
    """Candidate compartments: soma and dendrites within 100 um of the soma
    for inhibitory synapses, the remaining dendrites for excitatory ones."""
    exc, inh = [], []
    for i in range(cell.totnsegs):
        name = cell.get_idx_name(i)[1]
        if not (("dend" in name) or ("soma" in name)):
            continue
        (inh if cell.get_intersegment_distance(0, i) < PERISOMATIC_UM else exc).append(i)
    return exc, inh


def add_synapses(cell, idxs, trains, par):
    """One Exp2Syn per compartment, fed by the merged spike trains of all
    synapses of this type on that compartment."""
    import LFPy
    syns = []
    idxs = np.asarray(idxs)
    for idx in np.unique(idxs):
        members = np.nonzero(idxs == idx)[0]
        st = np.sort(np.concatenate([np.asarray(trains[m], float) for m in members]))
        s = LFPy.Synapse(cell, idx=int(idx), syntype="Exp2Syn", **par)
        s.set_spike_times(st)
        syns.append(s)
    return syns


# ---------------------------------------------------------------------------
# Random draws of one neuron
# ---------------------------------------------------------------------------
def _streams(cell_index, cfg):
    ss = np.random.SeedSequence([cfg.get("seed", 0), cell_index])
    return [np.random.default_rng(s) for s in ss.spawn(3)]       # geometry, exc, inh


def afferent_trains(cell_index, cfg, g_exc=None, g_inh=None):
    """Input spike trains (lists of arrays, ms) of one neuron: (exc, inh)."""
    if g_exc is None:
        _, g_exc, g_inh = _streams(cell_index, cfg)
    tstop = cfg["tstop"]
    if cfg["mode"] == "async":
        T = tstop + 1000
        exc = inputs.poisson_trains(g_exc, inputs.N_EXC_SYN, cfg["rate_exc"], cfg["c_exc"], T)
        inh = inputs.poisson_trains(g_inh, inputs.N_INH_SYN, cfg["rate_inh"], cfg["c_inh"], T)
        return exc, inh
    if cfg["mode"] != "oscillatory":
        raise ValueError("cfg['mode'] must be 'async' or 'oscillatory'")
    d_e = cfg["offset_exc"][cell_index]
    d_i = cfg.get("offset_inh", cfg["offset_exc"])[cell_index]
    rate_dt = cfg.get("rate_dt", 1.0)
    env, track = cfg.get("envelope"), cfg.get("phase_track")
    r_e = inputs.modulated_rate(cfg["freq"], cfg["rate_exc"], cfg["amp_exc"], tstop, rate_dt, d_e,
                                0.0, env, track)
    r_i = inputs.modulated_rate(cfg["freq"], cfg["rate_inh"], cfg["amp_inh"], tstop, rate_dt, d_i,
                                cfg["phase_inh"], env, track)
    exc = inputs.modulated_trains(g_exc, inputs.N_EXC_SYN, r_e, cfg["c_exc"], tstop)
    inh = inputs.modulated_trains(g_inh, inputs.N_INH_SYN, r_i, cfg["c_inh"], tstop)
    return exc, inh


def draw_neuron(cell_index, cfg):
    """Build the cell and draw everything that is random about one neuron.
    Returns (cell, rotation, exc_sites, inh_sites, exc_trains, inh_trains)."""
    g_geo, g_exc, g_inh = _streams(cell_index, cfg)
    cell = make_cell(cfg["model_folder"], cfg["dt"], cfg["tstop"], g_geo.uniform(-70, -50))
    exc_t, inh_t = synapse_targets(cell)
    w_e = cell.area[exc_t] / cell.area[exc_t].sum()
    w_i = cell.area[inh_t] / cell.area[inh_t].sum()
    rot = list(g_geo.uniform(0, 2 * np.pi, 3))
    exc_sites = g_geo.choice(exc_t, inputs.N_EXC_SYN, replace=True, p=w_e)
    inh_sites = g_geo.choice(inh_t, inputs.N_INH_SYN, replace=True, p=w_i)
    exc, inh = afferent_trains(cell_index, cfg, g_exc, g_inh)
    return cell, rot, exc_sites, inh_sites, exc, inh


# ---------------------------------------------------------------------------
# Simulation of one neuron
# ---------------------------------------------------------------------------
def _decimate(x, q, axis=-1):
    from scipy.signal import decimate
    return decimate(x, q, ftype="fir", zero_phase=True, axis=axis)


def simulate_neuron(cell_index, position, cfg):
    """Simulate one STN neuron with its soma at `position` (um).

    Returns a dict:
      lfp            (n_rows x n_t) this neuron's contribution to every electrode row, uV
      row_names      names of the rows
      inside_rows    True for rows of electrodes the neuron could not be fitted around
      spikes         somatic spike times (ms)
      vsoma          somatic membrane potential (mV), decimated by cfg["vm_decimate"]
      isyn_exc/inh   total excitatory / inhibitory synaptic current (nA; NEURON
                     convention: inward negative), decimated like vsoma
      lfp_single     optional copy of lfp decimated like vsoma (float32), for the
                     rows in cfg["keep_single_rows"]
      rotation, exc_sites, inh_sites, n_reorient, scene_rot
    """
    import neuron

    dt = cfg["dt"]
    cell, rot, exc_sites, inh_sites, exc, inh = draw_neuron(cell_index, cfg)
    cell.set_rotation(x=rot[0], y=rot[1], z=rot[2])
    cell.set_pos(*position)
    syn_e = add_synapses(cell, exc_sites, exc, SYN_EXC)
    syn_i = add_synapses(cell, inh_sites, inh, SYN_INH)
    del exc, inh

    # --- electrode rows, scene by scene -----------------------------------
    specs = cfg.get("electrodes")
    if specs is None:
        specs = [{"type": "point", "xyz": cfg["electrode_xyz"]}]
    snap = (cell.x.copy(), cell.y.copy(), cell.z.copy(), np.array(cell.somapos, float).copy())

    def restore():
        cell.x, cell.y, cell.z = snap[0].copy(), snap[1].copy(), snap[2].copy()
        cell.somapos = snap[3].copy()

    scenes = []
    for sp_ in specs:
        if sp_.get("scene", "default") not in scenes:
            scenes.append(sp_.get("scene", "default"))
    rows, row_names, inside_rows, n_reorient, scene_rot = [], [], [], {}, {}
    for si, sc in enumerate(scenes):
        restore()
        sc_specs = [sp_ for sp_ in specs if sp_.get("scene", "default") == sc]
        pos_sc = electrodes.displaced_position(position, sc_specs)
        if pos_sc is not position:
            cell.set_pos(*pos_sc)
        n_reorient[sc], scene_rot[sc] = 0, np.full(3, np.nan)
        if cfg.get("reorient_near_electrodes", True):
            r_, n_reorient[sc] = electrodes.reorient_to_avoid(
                cell, sc_specs, cell_index, cfg.get("seed", 0) * 100 + si, pos_sc)
            if r_ is not None:
                scene_rot[sc] = np.asarray(r_, float)
        prefix = "" if sc == "default" else sc + ":"
        for sp_ in sc_specs:
            M_, names_, inside_ = electrodes.electrode_rows(cell, sp_)
            rows.append(M_)
            row_names += [prefix + nm for nm in names_]
            inside_rows += [inside_] * len(names_)
    restore()
    inside_rows = np.array(inside_rows, bool)
    probe = electrodes.MatrixProbe(np.vstack(rows))

    # --- run ---------------------------------------------------------------
    neuron.h.cvode.cache_efficient(1)
    _, secname, x = cell.get_idx_name(0)          # compartment 0 = soma[0]
    sec0 = [s for s in cell.allseclist if s.name() == secname][0]
    vrec = neuron.h.Vector()
    vrec.record(sec0(x)._ref_v, dt)
    irec = {}
    if cfg.get("save_isyn", True):
        for key, group in (("exc", syn_e), ("inh", syn_i)):
            irec[key] = []
            for s_ in group:
                v_ = neuron.h.Vector()
                v_.record(cell._hoc_synlist[s_.hocidx]._ref_i, dt)
                irec[key].append(v_)
    cell.simulate(probes=[probe], rec_imem=False, rec_vmem=False)
    lfp = probe.data * 1000.0                      # mV -> uV
    nt = len(cell.tvec)
    vsoma = np.asarray(vrec)[-nt:].copy()
    isyn = {k: np.sum([np.asarray(v_)[-nt:] for v_ in vs], axis=0) for k, vs in irec.items()}

    up = np.nonzero((vsoma[1:] > SPIKE_THRESHOLD_MV) & (vsoma[:-1] <= SPIKE_THRESHOLD_MV))[0] + 1
    spikes = cell.tvec[up].copy()
    q = int(cfg.get("vm_decimate", 1))
    if q > 1:
        vsoma = _decimate(vsoma, q)
        isyn = {k: _decimate(v_, q) for k, v_ in isyn.items()}

    lfp_single, sel = None, None
    if cfg.get("keep_single_lfp", False):
        sel = cfg.get("keep_single_rows")
        if sel is not None:
            sel = [row_names.index(r) if isinstance(r, str) else int(r) for r in sel]
        ls = np.asarray(lfp) if sel is None else np.asarray(lfp)[sel]
        lfp_single = (_decimate(ls, q) if q > 1 else ls).astype(np.float32)
        sel = list(range(len(lfp))) if sel is None else sel
    out = dict(lfp=np.asarray(lfp), row_names=row_names, inside_rows=inside_rows,
               spikes=spikes, vsoma=vsoma, isyn_exc=isyn.get("exc"), isyn_inh=isyn.get("inh"),
               lfp_single=lfp_single, lfp_single_rows=sel,
               rotation=np.array(rot), exc_sites=np.asarray(exc_sites), inh_sites=np.asarray(inh_sites),
               n_reorient=n_reorient, scene_rot=scene_rot)
    del syn_e, syn_i, probe, cell
    return out


def synapse_sites(cell_index, cfg):
    """Compartment indices of a neuron's excitatory and inhibitory synapses,
    rebuilt from its seed (they are not stored in the output files)."""
    cell, _, exc_sites, inh_sites, _, _ = draw_neuron(cell_index, cfg)
    del cell
    return np.asarray(exc_sites), np.asarray(inh_sites)
