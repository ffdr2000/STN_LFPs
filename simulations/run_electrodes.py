"""
run_electrodes.py - the same STN activity recorded by an intraoperative
microelectrode and by an implanted DBS lead (Fig. 6, Section 2.6).

Geometry (um): DBS lead (Medtronic 3389) along the z axis with its tip at
z = 0; contacts C0 1500-3000, C1 3500-5000, C2 5500-7000, C3 7500-9000.
Neurons (6,000/mm^3) fill a cylinder of radius 1,235 um (lead radius
+ 600 um) from z = 900 to 7,600 um (contacts C0-C2 plus 600 um):
192,624 neurons. C3 is only partly covered by the population and should not
be analysed.

Every neuron is simulated once; its currents are recorded in two tissue
geometries ("scenes", see electrodes.py):
  no_lead   intraoperative recording along the planned trajectory, intact tissue
              no_lead:tip, no_lead:cannula   FHC microelectrode (finite elements,
                                             no encapsulation), tip at the centre of
                                             C1 (z = 4250 um); recorded signal =
                                             tip - cannula
              no_lead:pC0 ... pC3            point electrodes at the contact centres
  lead      chronically implanted DBS lead: neurons crossing it are re-oriented,
            somata inside it are excluded
              lead:C0 ... lead:C3            monopolar contacts (finite elements,
                                             100-um encapsulation layer); bipolar
                                             montages are differences of rows, e.g.
                                             population.bipolar(lfp, rows, "lead:C1", "lead:C2")
              lead:cyl0 ... lead:cyl3        potential averaged over the contact surfaces
                                             in a homogeneous medium (no conductors)

With --extras, further recordings are added (sensitivity analyses):
  no_lead:cyl0..3                 contact surfaces averaged in intact tissue (no lead)
  no_lead:size_r<r>_h<h>          contact-size series at C1 in intact tissue
                                  (radius 25-400 um at h = 1500 um; height 100-3000 um
                                  at r = 635 um)
  lead_displaced:...              as "lead", but tissue pushed outward by the lead
                                  instead of removed (same number of neurons)

Conditions:
  async   asynchronous inputs (as run_async.py)
  beta    beta inputs with the fitted parameters (as run_beta.py), stationary by
          default (--beta-mode burst for bursts)

The full population takes ~12-17 s per neuron per 2 s simulated, i.e. ~1.5
days per condition on 22 cores. --keep-single stores every neuron's contribution
(needed for per-neuron analyses such as spatial reach or focal synchrony;
~90 GB per condition).

Examples (from the simulations/ folder):
  python run_electrodes.py --conditions async --workers 22 --out out_electrodes
  python run_electrodes.py --conditions beta --workers 22 --out out_electrodes
  python run_electrodes.py --estimate                        # neuron count and run time only
  python run_electrodes.py --conditions async --n 20 --tstop 300 --out test_electrodes   # quick test
"""
import argparse
import json
import os
import time

import numpy as np

import electrodes
import inputs
import population

HERE = os.path.dirname(os.path.abspath(__file__))
LEAD = dict(axis_xy=(0.0, 0.0), tip_z=0.0)
MICRO_TIP_Z = 4250.0                          # centre of contact C1
R_MAX, Z_MIN, Z_MAX = 1235.0, 900.0, 7600.0   # population cylinder (um)
SIZES = [(25, 1500), (62.5, 1500), (125, 1500), (250, 1500), (400, 1500),
         (635, 100), (635, 500), (635, 3000)]  # (radius, height) um of the size series


def electrode_specs(extras=False):
    """Electrode specs of the two (three with extras) recording scenes."""
    specs = [
        # scene "no_lead": intact tissue, intraoperative microelectrode
        {"scene": "no_lead", "type": "fem", "file": "leadfield_fhc.npz", "contacts": ["tip", "cannula"],
         "axis_xy": (0.0, 0.0), "tip_z": MICRO_TIP_Z},
        {"scene": "no_lead", "type": "point", "names": ["pC0", "pC1", "pC2", "pC3"],
         "xyz": [[0, 0, 2250], [0, 0, 4250], [0, 0, 6250], [0, 0, 8250]]},
    ]
    if extras:
        specs.append(dict({"scene": "no_lead", "type": "cylinder", "solid": False, "spacing_um": 50.0}, **LEAD))
        specs += [{"scene": "no_lead", "type": "cylinder", "solid": False, "radius": float(r),
                   "contacts": [(MICRO_TIP_Z - h / 2, MICRO_TIP_Z + h / 2)], "names": [f"size_r{r:g}_h{h:g}"],
                   "spacing_um": 50.0, **LEAD} for r, h in SIZES]
    # scene "lead": DBS lead implanted. The solid cylinder (contact surfaces
    # averaged, rows lead:cyl0..3) also defines, together with the finite
    # element geometry, the volume that neurons must avoid, as in the paper runs.
    specs.append(dict({"scene": "lead", "type": "cylinder", "spacing_um": 50.0}, **LEAD))
    specs.append(dict({"scene": "lead", "type": "fem", "file": "leadfield_dbs3389.npz",
                       "contacts": ["C0", "C1", "C2", "C3"]}, **LEAD))
    if extras:
        specs.append(dict({"scene": "lead_displaced", "type": "cylinder", "displace_tissue": True,
                           "spacing_um": 50.0}, **LEAD))
        specs.append(dict({"scene": "lead_displaced", "type": "fem", "file": "leadfield_dbs3389.npz",
                           "contacts": ["C0", "C1", "C2", "C3"], "displace_tissue": True}, **LEAD))
    return specs


def single_rows(specs):
    """Rows whose per-neuron contributions are stored: all but the size series."""
    names = [sp_["scene"] + ":" + nm for sp_ in specs for nm in electrodes.spec_row_names(sp_)]
    return [nm for nm in names if ":size_" not in nm]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default=os.path.join(HERE, "..", "Single_neuron_model"))
    ap.add_argument("--out", default="out_electrodes")
    ap.add_argument("--workers", type=int, default=22)
    ap.add_argument("--conditions", nargs="+", choices=["async", "beta"], default=["async"])
    ap.add_argument("--tstop", type=float, default=2000.0, help="duration (ms)")
    ap.add_argument("--dt", type=int, default=4, help="time step 2^-dt ms")
    ap.add_argument("--beta-mode", choices=["stationary", "burst"], default="stationary")
    ap.add_argument("--amp-exc", type=float, default=inputs.BETA_AMP_EXC, help="A_ctx, spikes/s")
    ap.add_argument("--amp-inh", type=float, default=inputs.BETA_AMP_INH, help="A_pall, spikes/s")
    ap.add_argument("--dphi", type=float, default=inputs.BETA_DPHI, help="pallidal phase, rad")
    ap.add_argument("--env-seed", type=int, default=7, help="burst envelope seed")
    ap.add_argument("--extras", action="store_true", help="add the sensitivity recordings (see above)")
    ap.add_argument("--keep-single", action="store_true", help="store each neuron's contribution (large)")
    ap.add_argument("--seed", type=int, default=1, help="seed of the neurons' random streams")
    ap.add_argument("--n", type=int, default=None,
                    help="testing: simulate only the n neurons closest to contact C1, just outside the lead")
    ap.add_argument("--estimate", action="store_true", help="print neuron count and run time, then exit")
    ap.add_argument("--sec-per-neuron", type=float, default=12.0, help="for --estimate (2 s simulated)")
    a = ap.parse_args()

    pos = population.positions_around_lead(population.DENSITY_PER_MM3, R_MAX, Z_MIN, Z_MAX,
                                           np.random.default_rng(12345))
    if a.n:   # neurons near a ring 1 mm from the axis, level with C1: seen by the lead and the microelectrode
        d = np.abs(pos[:, 2] - MICRO_TIP_Z) + np.abs(np.hypot(pos[:, 0], pos[:, 1]) - 1000.0)
        pos = pos[np.argsort(d)][:a.n]
    n = len(pos)
    hours = n * a.sec_per_neuron * a.tstop / 2000.0 * 1.15 / a.workers / 3600
    print(f"{n} neurons per condition; ~{hours:.1f} h per condition with {a.workers} workers")
    if a.estimate:
        return

    specs = electrode_specs(a.extras)
    base = population.default_config(
        os.path.abspath(a.model), dt=2.0 ** -a.dt, tstop=a.tstop, seed=a.seed, electrodes=specs,
        keep_single_lfp=a.keep_single, keep_single_rows=single_rows(specs) if a.keep_single else None)
    os.makedirs(a.out, exist_ok=True)
    np.save(os.path.join(a.out, "positions.npy"), pos)
    for cond in a.conditions:
        if cond == "async":
            out, cfg = os.path.join(a.out, "async"), base
        else:
            out = os.path.join(a.out, f"beta_{a.beta_mode}")
            off_e, off_i = inputs.gaussian_offsets_ms(n, seed=2023)
            env = None
            if a.beta_mode == "burst":
                env, _ = inputs.burst_envelope(a.tstop, 0.1, np.random.default_rng(a.env_seed))
            cfg = population.oscillatory_config(base, inputs.BETA_FREQ, a.amp_exc, a.amp_inh, a.dphi,
                                                off_e, off_i, rate_dt=0.1, envelope=env)
            os.makedirs(out, exist_ok=True)
            json.dump(dict(mode=a.beta_mode, amp_exc=a.amp_exc, amp_inh=a.amp_inh, dphi=a.dphi,
                           env_seed=a.env_seed), open(os.path.join(out, "beta_params.json"), "w"), indent=1)
        if os.path.exists(os.path.join(out, "lfp_sum.npy")):
            print(f"{cond}: done, skipping")
            continue
        t0 = time.time()
        print(f"{cond}: started {time.strftime('%Y-%m-%d %H:%M')} -> {out}", flush=True)
        population.run_population(pos, cfg, out, n_workers=a.workers,
                                  maxtasksperchild=400)   # lead fields are loaded once per worker
        np.save(os.path.join(out, "positions.npy"), pos)
        exc = json.load(open(os.path.join(out, "excluded_neurons.json")))
        rows = json.load(open(os.path.join(out, "lfp_rows.json")))
        per_row = {}
        for _, rr in exc:
            for k in rr:
                per_row[rows[k]] = per_row.get(rows[k], 0) + 1
        print(f"{cond}: finished in {population.elapsed(t0)}; neurons excluded per row: {per_row}",
              flush=True)


if __name__ == "__main__":
    main()
