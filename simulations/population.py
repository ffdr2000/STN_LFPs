"""
population.py - STN populations: neuron positions, configuration, parallel
simulation with results streamed to disk, and loading of the results.

Output folder of run_population()
---------------------------------
  cfg.json               configuration (large arrays omitted)
  positions.npy          soma positions (n x 3, um), written by the run scripts
  lfp_sum.npy            population LFP, one row per electrode row (n_rows x n_t, uV),
                         at the simulation time step, t = 0 ... tstop
  lfp_rows.json          names of the rows of lfp_sum.npy
  excluded_neurons.json  [[neuron index, [rows]], ...]: neurons that could not be
                         fitted around an electrode, left out of those rows
  chunk_00000.npz, ...   per-neuron results, ~200 neurons per file:
      idx          neuron indices
      spikes       somatic spike times (ms; object array)
      vsoma        somatic potential (mV, float32, n x n_t_dec)
      isyn_exc     total excitatory synaptic current (nA, inward negative)
      isyn_inh     total inhibitory synaptic current (nA)
      lfp_part     sum of this chunk's LFP contributions (uV)
      rotation     rotation angles (rad); scene_rot / n_reorient: re-orientation
                   near electrodes, per scene
      lfp_single   (optional) each neuron's own contribution to selected rows
                   (float32), lfp_single_rows = their row indices
  vsoma, isyn_* and lfp_single are sampled at 1 / (dt * vm_decimate), 2 kHz by
  default, after zero-phase FIR decimation.

Runs are restartable: rerunning the same command skips the neurons already
stored in chunk files.
"""
import glob
import json
import os
from os.path import join

import numpy as np

import inputs
import stn_model

DENSITY_PER_MM3 = 6000.0        # human STN (Zwirner et al. 2017)
SPHERE_RADIUS_UM = 600.0        # microelectrode population (convergence: Suppl. Fig. S2)


def default_config(model_folder, **overrides):
    """Configuration of a simulation, with the values of the paper.

    Keys
      model_folder  folder with the compiled mechanisms and the .hoc files
      dt, tstop     time step and duration (ms); dt = 2^-4 ms in the revision runs
      seed          seed of every neuron's random streams
      mode          "async" (Poisson inputs) or "oscillatory" (modulated inputs)
      rate_exc, rate_inh   nu_ctx and nu_pall (spikes/s)
      c_exc, c_inh  input synchrony within each neuron
      -- oscillatory mode only --
      freq          modulation frequency (Hz)
      amp_exc, amp_inh     modulation amplitudes A_ctx, A_pall (spikes/s)
      phase_inh     pallidal phase relative to cortical (rad)
      offset_exc, offset_inh   per-neuron time offsets (ms), arrays indexed by
                    neuron index (inputs.gaussian_offsets_ms / plv_offsets_ms)
      rate_dt       grid step of the modulated rates (ms)
      envelope      optional burst envelope on the rate grid (inputs.burst_envelope)
      phase_track   optional (grid_ms, theta) for burst-to-burst frequency changes
      -- recording --
      electrodes    list of electrode specs (electrodes.py); or electrode_xyz
                    (n x 3 um) for point electrodes
      reorient_near_electrodes   re-orient neurons crossing an electrode (True)
      exclude_overlapping        leave neurons that cannot be fitted out of that
                                 electrode's rows (True)
      -- outputs --
      vm_decimate   decimation factor of vsoma / isyn / lfp_single (2 kHz default)
      save_isyn     record total synaptic currents (True)
      keep_single_lfp, keep_single_rows   store each neuron's own LFP contribution
                    (all rows if keep_single_rows is None)
    """
    dt = overrides.pop("dt", 2.0 ** -4)
    cfg = dict(model_folder=model_folder, dt=dt, tstop=2000.0, seed=1, mode="async",
               rate_exc=inputs.RATE_EXC, rate_inh=inputs.RATE_INH,
               c_exc=inputs.SYNCHRONY, c_inh=inputs.SYNCHRONY,
               electrode_xyz=np.array([[0.0, 0.0, 0.0]]),
               reorient_near_electrodes=True, exclude_overlapping=True,
               vm_decimate=int(round(1 / dt / 2)), save_isyn=True,
               keep_single_lfp=False, keep_single_rows=None)
    cfg.update(overrides)
    return cfg


def oscillatory_config(cfg, freq, amp_exc, amp_inh, phase_inh, offset_exc, offset_inh=None,
                       rate_dt=1.0, envelope=None, phase_track=None):
    """Return a copy of cfg with modulated inputs (see inputs.py)."""
    cfg = dict(cfg, mode="oscillatory", freq=float(freq), amp_exc=float(amp_exc),
               amp_inh=float(amp_inh), phase_inh=float(phase_inh),
               offset_exc=np.asarray(offset_exc, float),
               offset_inh=np.asarray(offset_exc if offset_inh is None else offset_inh, float),
               rate_dt=float(rate_dt))
    if envelope is not None:
        cfg["envelope"] = np.asarray(envelope, float)
    if phase_track is not None:
        cfg["phase_track"] = phase_track
    return cfg


# ---------------------------------------------------------------------------
# Positions
# ---------------------------------------------------------------------------
def n_neurons_sphere(radius_um=SPHERE_RADIUS_UM, density=DENSITY_PER_MM3):
    """Number of neurons in a sphere (5,428 for the 600-um sphere)."""
    return int(density * 4 / 3 * np.pi * (radius_um * 1e-3) ** 3)


def positions_uniform_sphere(n, radius_um, rng, center=(0.0, 0.0, 0.0)):
    """n somata uniformly distributed in a sphere (um).

    Note: the original scripts (lfp_computation.py, lfp_beta.py) drew the
    polar angle uniformly in [0, pi], which concentrates neurons along the z
    axis; here it is arccos(U(-1, 1)), which is uniform in volume."""
    r = radius_um * np.cbrt(rng.random(n))
    th = rng.uniform(0, 2 * np.pi, n)
    ph = np.arccos(rng.uniform(-1, 1, n))
    return np.asarray(center) + np.c_[r * np.sin(ph) * np.cos(th),
                                      r * np.sin(ph) * np.sin(th),
                                      r * np.cos(ph)]


def positions_around_lead(density_per_mm3, r_max_um, z_min_um, z_max_um, rng, axis_xy=(0.0, 0.0)):
    """Somata uniformly distributed in a cylinder of radius r_max_um around
    the electrode axis, from z_min_um to z_max_um. Neurons that intersect an
    electrode are handled per scene by stn_model.simulate_neuron()."""
    vol = np.pi * (r_max_um * 1e-3) ** 2 * (z_max_um - z_min_um) * 1e-3
    n = int(round(density_per_mm3 * vol))
    r = r_max_um * np.sqrt(rng.random(n))
    th = rng.uniform(0, 2 * np.pi, n)
    z = rng.uniform(z_min_um, z_max_um, n)
    return np.c_[axis_xy[0] + r * np.cos(th), axis_xy[1] + r * np.sin(th), z]


# ---------------------------------------------------------------------------
# Parallel driver
# ---------------------------------------------------------------------------
def elapsed(t0):
    """Time since t0 (time.time()) as text, in minutes or hours."""
    import time
    s = time.time() - t0
    return f"{s / 60:.1f} min" if s < 7200 else f"{s / 3600:.1f} h"


_CFG = None


def _init_worker(cfg):
    global _CFG
    _CFG = cfg
    os.environ["OMP_NUM_THREADS"] = "1"


def _worker(args):
    i, pos = args
    return i, stn_model.simulate_neuron(i, pos, _CFG)


def _obj_array(items):
    a = np.empty(len(items), dtype=object)
    for k, x in enumerate(items):
        a[k] = x
    return a


def _jsonable(v):
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, np.generic):
        return v.item()
    if isinstance(v, dict):
        return {k: _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    return v


def _json_cfg(cfg):
    """cfg without the large per-neuron / per-time-step arrays (saved as .npy)."""
    skip = ("envelope", "phase_track", "offset_exc", "offset_inh")
    return {k: _jsonable(v) for k, v in cfg.items() if k not in skip}


def run_population(positions, cfg, out_dir, n_workers=8, chunk=200, maxtasksperchild=50):
    """Simulate all neurons in parallel and stream the results to out_dir
    (format in the module docstring). Neuron i is simulated with soma at
    positions[i]. Returns the population LFP (n_rows x n_t, uV)."""
    import multiprocessing as mp
    os.makedirs(out_dir, exist_ok=True)
    total, buf, excluded, row_names = None, [], [], []

    done, k = set(), 0                              # resume from finished chunks
    for fn in sorted(glob.glob(join(out_dir, "chunk_*.npz"))):
        z = np.load(fn, allow_pickle=True)
        if "lfp_part" not in z.files:
            continue
        done.update(int(i) for i in z["idx"])
        total = z["lfp_part"].astype(float) if total is None else total + z["lfp_part"]
        excluded += [tuple(e) for e in z["excluded"].tolist()]
        row_names = list(z["row_names"])
        k = max(k, int(os.path.basename(fn)[6:11]) + 1)
    if done:
        print(f"  resuming: {len(done)} neurons already done in {out_dir}", flush=True)

    with open(join(out_dir, "cfg.json"), "w") as f:
        json.dump(_json_cfg(cfg), f, indent=1, default=str)
    for key in ("envelope", "offset_exc", "offset_inh"):
        if cfg.get(key) is not None:
            np.save(join(out_dir, f"{key}.npy"), np.asarray(cfg[key]))

    part = [0]

    def flush(buf, k):
        if not buf:
            return
        r0 = buf[0][1]
        extra = {}
        if r0["isyn_exc"] is not None:
            extra["isyn_exc"] = np.array([b[1]["isyn_exc"].astype(np.float32) for b in buf])
            extra["isyn_inh"] = np.array([b[1]["isyn_inh"].astype(np.float32) for b in buf])
        if r0["lfp_single"] is not None:
            extra["lfp_single"] = np.array([b[1]["lfp_single"] for b in buf])
            extra["lfp_single_rows"] = np.array(r0["lfp_single_rows"])
        exc = [e for b in buf for e in b[2]]
        np.savez_compressed(
            join(out_dir, f"chunk_{k:05d}.npz"),
            idx=np.array([b[0] for b in buf]),
            spikes=_obj_array([b[1]["spikes"] for b in buf]),
            vsoma=np.array([b[1]["vsoma"].astype(np.float32) for b in buf]),
            rotation=np.array([b[1]["rotation"] for b in buf]),
            n_reorient=_obj_array([b[1]["n_reorient"] for b in buf]),
            scene_rot=_obj_array([b[1]["scene_rot"] for b in buf]),
            lfp_part=part[0], row_names=np.array(r0["row_names"]),
            excluded=_obj_array(exc) if exc else np.empty(0, dtype=object), **extra)

    todo = [(i, p) for i, p in enumerate(positions) if i not in done]
    if todo:
        ctx = mp.get_context("fork" if "fork" in mp.get_all_start_methods() else "spawn")
        with ctx.Pool(n_workers, initializer=_init_worker, initargs=(cfg,),
                      maxtasksperchild=maxtasksperchild) as pool:
            for n_done, (i, res) in enumerate(pool.imap_unordered(_worker, iter(todo)), 1):
                row_names = res["row_names"]
                lfp_i = res.pop("lfp")
                exc_i = []
                if res["inside_rows"].any() and cfg.get("exclude_overlapping", True):
                    exc_i = [(i, np.nonzero(res["inside_rows"])[0].tolist())]
                    lfp_i = lfp_i * (~res["inside_rows"])[:, None]
                excluded += exc_i
                total = lfp_i.copy() if total is None else total + lfp_i
                part[0] = part[0] + lfp_i
                buf.append((i, res, exc_i))
                if len(buf) >= chunk:
                    flush(buf, k)
                    k, buf, part[0] = k + 1, [], 0
                if n_done % 100 == 0:
                    print(f"  {n_done}/{len(todo)} neurons", flush=True)
        flush(buf, k)
    np.save(join(out_dir, "lfp_sum.npy"), total)
    with open(join(out_dir, "excluded_neurons.json"), "w") as f:
        json.dump(sorted([[int(e[0]), list(map(int, e[1]))] for e in excluded]), f)
    with open(join(out_dir, "lfp_rows.json"), "w") as f:
        json.dump([str(r) for r in row_names], f)
    return total


# ---------------------------------------------------------------------------
# Loading results
# ---------------------------------------------------------------------------
def load_lfp(out_dir):
    """Population LFP: (lfp (n_rows x n_t, uV), row names, time (ms))."""
    lfp = np.load(join(out_dir, "lfp_sum.npy"))
    rows = json.load(open(join(out_dir, "lfp_rows.json")))
    cfg = json.load(open(join(out_dir, "cfg.json")))
    return lfp, rows, np.arange(lfp.shape[-1]) * cfg["dt"]


def row(lfp, rows, name):
    """One row of the population LFP by name, e.g. "lead:C1"."""
    return lfp[rows.index(name)]


def bipolar(lfp, rows, plus, minus):
    """Bipolar derivation, e.g. bipolar(lfp, rows, "lead:C1", "lead:C2")."""
    return row(lfp, rows, plus) - row(lfp, rows, minus)


def iter_chunks(out_dir):
    """Yield the per-neuron chunk files (np.load objects) in order."""
    for fn in sorted(glob.glob(join(out_dir, "chunk_*.npz"))):
        yield np.load(fn, allow_pickle=True)


def population_sums(out_dir):
    """Population sums of the somatic potential and of the total excitatory
    and inhibitory synaptic currents (2 kHz), and the spike times of every
    neuron. Returns dict(vsoma, isyn_exc, isyn_inh, spikes={index: times})."""
    out = dict(vsoma=0.0, isyn_exc=0.0, isyn_inh=0.0, spikes={})
    for z in iter_chunks(out_dir):
        for key in ("vsoma", "isyn_exc", "isyn_inh"):
            if key in z.files:
                out[key] = out[key] + z[key].astype(float).sum(0)
        out["spikes"].update({int(i): np.asarray(s) for i, s in zip(z["idx"], z["spikes"])})
    return out
