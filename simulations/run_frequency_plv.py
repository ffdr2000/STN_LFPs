"""
run_frequency_plv.py - oscillatory inputs at any frequency and with any
degree of phase alignment across neurons (Fig. 4E-H).

Same population and neurons as run_async.py (same --seed). For each
frequency f and phase-locking value PLV, all afferents of neuron k fire with
    nu_ctx(t)  = 3.5 + A_ctx  * sin(2*pi*f*t + phi_k)
    nu_pall(t) = 33  + A_pall * sin(2*pi*f*t + phi_k + dphi)
with the amplitudes and E-I phase fitted at beta (A_ctx = 1.5, A_pall = 7.5
spikes/s, dphi = -3*pi/4), kept fixed across frequencies. The phases phi_k
are wrapped-normal with PLV = exp(-sigma^2 / 2) (PLV = 1: identical phases;
PLV = 0: uniform phases), the same for the cortical and pallidal inputs of a
neuron. The same random numbers are used for every condition (only sigma
changes). Within-neuron synchrony c = 0.05 as in the asynchronous model.

Recording: 32-contact linear probe (z = -800 ... 750 um); with --keep-single
the neurons' own contributions are stored for the contacts at
z = -400, -200, 0, 200, 400 um (used for the coherent fraction of LFP power).

Duration: 4 s below 20 Hz, 2 s otherwise (at least ~20 cycles).

  --ei-lag-ms L       sensitivity variant: fixed cortico-pallidal delay L (ms)
                      instead of a fixed phase, dphi = -2*pi*f*L
                      (16.3 ms = -3*pi/4 at 23 Hz)

Examples (from the simulations/ folder):
  python run_frequency_plv.py --out out_freq_plv --workers 8          # full grid, 30 conditions
  python run_frequency_plv.py --freqs 20 --plvs 1 0.2 --out out_freq_plv
  python run_frequency_plv.py --freqs 5 30 70 --plvs 1 0.2 --ei-lag-ms 16.3 --out out_freq_plv
  python run_frequency_plv.py --freqs 20 --plvs 1 --n 8 --tstop 300 --out test_freq   # quick test
Each condition is written to <out>/f<freq>_plv<PLV>[_lag<L>]; finished conditions are skipped.
"""
import argparse
import os
import time

import numpy as np

import electrodes
import inputs
import population

HERE = os.path.dirname(os.path.abspath(__file__))
FREQS = [5, 10, 20, 30, 70, 100]
PLVS = [1.0, 0.5, 0.2, 0.1, 0.0]
SINGLE_ROWS = ["z-400", "z-200", "z0", "z200", "z400"]


def duration_ms(freq):
    return 4000.0 if freq < 20 else 2000.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default=os.path.join(HERE, "..", "Single_neuron_model"))
    ap.add_argument("--out", default="out_freq_plv")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--freqs", type=float, nargs="+", default=FREQS, help="Hz")
    ap.add_argument("--plvs", type=float, nargs="+", default=PLVS)
    ap.add_argument("--amp-exc", type=float, default=inputs.BETA_AMP_EXC, help="A_ctx, spikes/s")
    ap.add_argument("--amp-inh", type=float, default=inputs.BETA_AMP_INH, help="A_pall, spikes/s")
    ap.add_argument("--dphi", type=float, default=inputs.BETA_DPHI, help="pallidal phase, rad")
    ap.add_argument("--ei-lag-ms", type=float, default=None, help="fixed E-I delay instead of fixed phase")
    ap.add_argument("--tstop", type=float, default=None,
                    help="duration (ms); default 4000 below 20 Hz, 2000 otherwise")
    ap.add_argument("--dt", type=int, default=4, help="time step 2^-dt ms")
    ap.add_argument("--keep-single", action="store_true",
                    help="store each neuron's own contribution at z = -400 ... 400 um")
    ap.add_argument("--seed", type=int, default=1, help="seed of the neurons' random streams")
    ap.add_argument("--n", type=int, default=None, help="simulate only the first n neurons (testing)")
    a = ap.parse_args()

    n = population.n_neurons_sphere()
    pos = population.positions_uniform_sphere(n, population.SPHERE_RADIUS_UM, np.random.default_rng(12345))
    if a.n:
        pos = pos[:a.n]
    base = population.default_config(
        os.path.abspath(a.model), dt=2.0 ** -a.dt, seed=a.seed,
        electrodes=[electrodes.point_electrodes("linear")],
        keep_single_lfp=a.keep_single, keep_single_rows=SINGLE_ROWS)

    todo = [(f, p) for f in a.freqs for p in a.plvs]
    for k, (f, plv) in enumerate(todo, 1):
        name = f"f{f:g}_plv{plv:g}" + ("" if a.ei_lag_ms is None else f"_lag{a.ei_lag_ms:g}")
        out = os.path.join(a.out, name)
        if os.path.exists(os.path.join(out, "lfp_sum.npy")):
            print(f"[{k}/{len(todo)}] {name}: done, skipping", flush=True)
            continue
        offsets, _ = inputs.plv_offsets_ms(n, f, plv, seed=2024)
        dphi = a.dphi if a.ei_lag_ms is None else -2 * np.pi * f * a.ei_lag_ms / 1000.0
        cfg = dict(base, tstop=a.tstop or duration_ms(f))
        cfg = population.oscillatory_config(cfg, f, a.amp_exc, a.amp_inh, dphi, offsets, offsets, rate_dt=0.1)
        cfg["plv"] = plv
        t0 = time.time()
        print(f"[{k}/{len(todo)}] {name}: {len(pos)} neurons, {cfg['tstop']:g} ms, "
              f"started {time.strftime('%H:%M')}", flush=True)
        population.run_population(pos, cfg, out, n_workers=a.workers)
        np.save(os.path.join(out, "positions.npy"), pos)
        print(f"    finished in {population.elapsed(t0)}", flush=True)


if __name__ == "__main__":
    main()
