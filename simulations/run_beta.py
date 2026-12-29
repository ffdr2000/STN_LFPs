"""
run_beta.py - STN population with beta-modulated inputs (Fig. 4A-D).

Same population and neurons as run_async.py (same --seed), with cortical
and pallidal input rates modulated at 23 Hz:
    nu_ctx(t)  = 3.5 + A_ctx  * e(t) * sin(2*pi*23*(t + d_k))
    nu_pall(t) = 33  + A_pall * e(t) * sin(2*pi*23*(t + d_k') + dphi)
with the parameters fitted to the patients' spike-triggered LFP and spectrum
(A_ctx = 1.5, A_pall = 7.5 spikes/s, dphi = -3*pi/4). The time offsets
d_k, d_k' of each neuron's cortical and pallidal inputs are independent
Gaussian draws with SD 6.25 ms (input-phase PLV ~0.67 at 23 Hz).

  --mode stationary   continuous oscillation, e(t) = 1 (2 s in the paper)
  --mode burst        the same modulation gated by one population-wide burst
                      envelope e(t): Poisson onsets (~1 burst/s), log-normal
                      durations (median 180 ms), 20-ms ramps, matching the beta
                      bursts of the recordings (4 s in the paper; seeds 1-3 with
                      --env-seed 7-9). --freq-sd 2 draws a new frequency for each
                      burst from N(23, 2) Hz.

Examples (from the simulations/ folder):
  python run_beta.py --mode stationary --out out_beta_stationary --workers 8
  python run_beta.py --mode burst --tstop 4000 --out out_beta_burst --workers 8
  python run_beta.py --mode stationary --out test_beta --n 8 --tstop 300     # quick test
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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default=os.path.join(HERE, "..", "Single_neuron_model"))
    ap.add_argument("--out", default=None, help="output folder (default out_beta_<mode>)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--mode", choices=["stationary", "burst"], default="stationary")
    ap.add_argument("--tstop", type=float, default=None, help="ms (default 2000 stationary, 4000 burst)")
    ap.add_argument("--dt", type=int, default=4, help="time step 2^-dt ms")
    ap.add_argument("--freq", type=float, default=inputs.BETA_FREQ, help="Hz")
    ap.add_argument("--amp-exc", type=float, default=inputs.BETA_AMP_EXC, help="A_ctx, spikes/s")
    ap.add_argument("--amp-inh", type=float, default=inputs.BETA_AMP_INH, help="A_pall, spikes/s")
    ap.add_argument("--dphi", type=float, default=inputs.BETA_DPHI, help="pallidal phase, rad")
    ap.add_argument("--offset-sd", type=float, default=inputs.BETA_OFFSET_SD_MS,
                    help="SD of the per-neuron time offsets (ms)")
    ap.add_argument("--freq-sd", type=float, default=0.0, help="burst mode: SD of the per-burst frequency (Hz)")
    ap.add_argument("--env-seed", type=int, default=7, help="burst mode: seed of the burst envelope")
    ap.add_argument("--rate-dt", type=float, default=1.0, help="grid step of the input rates (ms)")
    ap.add_argument("--electrodes", choices=["center", "seven", "linear"], default="seven")
    ap.add_argument("--keep-single", action="store_true", help="store each neuron's own LFP contribution")
    ap.add_argument("--seed", type=int, default=1, help="seed of the neurons' random streams")
    ap.add_argument("--n", type=int, default=None, help="simulate only the first n neurons (testing)")
    a = ap.parse_args()
    tstop = a.tstop or (2000.0 if a.mode == "stationary" else 4000.0)
    out = a.out or f"out_beta_{a.mode}"

    n = population.n_neurons_sphere()
    pos = population.positions_uniform_sphere(n, population.SPHERE_RADIUS_UM, np.random.default_rng(12345))
    off_e, off_i = inputs.gaussian_offsets_ms(n, a.offset_sd, seed=2023)
    if a.n:
        pos = pos[:a.n]

    env, track, freqs, bursts = None, None, None, None
    if a.mode == "burst":
        env, bursts = inputs.burst_envelope(tstop, a.rate_dt, np.random.default_rng(a.env_seed))
        if a.freq_sd > 0:
            g, th, freqs = inputs.burst_phase_track(tstop, bursts, np.random.default_rng(a.env_seed + 1000),
                                                    f0=a.freq, f_sd=a.freq_sd)
            track = (g, th)
        print(f"burst envelope: {len(bursts)} bursts, duty cycle {env.mean():.2f}", flush=True)

    cfg = population.default_config(
        os.path.abspath(a.model), dt=2.0 ** -a.dt, tstop=tstop, seed=a.seed,
        electrodes=[electrodes.point_electrodes(a.electrodes)], keep_single_lfp=a.keep_single)
    cfg = population.oscillatory_config(cfg, a.freq, a.amp_exc, a.amp_inh, a.dphi, off_e, off_i,
                                        rate_dt=a.rate_dt, envelope=env, phase_track=track)
    os.makedirs(out, exist_ok=True)
    json.dump(dict(mode=a.mode, freq=a.freq, amp_exc=a.amp_exc, amp_inh=a.amp_inh, dphi=a.dphi,
                   offset_sd_ms=a.offset_sd, offset_seed=2023, env_seed=a.env_seed, freq_sd=a.freq_sd,
                   bursts_ms=bursts, burst_freqs=None if freqs is None else [float(f) for f in freqs]),
              open(os.path.join(out, "beta_params.json"), "w"), indent=1)
    t0 = time.time()
    print(f"{len(pos)} neurons, {a.mode} beta ({a.freq:g} Hz, A_ctx {a.amp_exc:g}, A_pall {a.amp_inh:g}, "
          f"dphi {a.dphi:.3f} rad) -> {out}", flush=True)
    population.run_population(pos, cfg, out, n_workers=a.workers)
    np.save(os.path.join(out, "positions.npy"), pos)
    print(f"done in {population.elapsed(t0)}")


if __name__ == "__main__":
    main()
