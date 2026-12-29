"""
run_async.py - STN population with asynchronous (non-oscillatory) inputs.

5,428 neurons (6,000 neurons/mm^3) uniformly distributed in a sphere of
600 um radius, Poisson inputs at nu_ctx = 3.5 and nu_pall = 33 spikes/s with
input synchrony c within each neuron (default 0.05, the value fitted to the
patients' spectrum; Fig. 2C-D sweeps c = 0, 0.05, 0.1). This is also the
asynchronous reference for run_beta.py and run_frequency_plv.py: with the
same --seed the neurons, positions and synapses are identical, and only the
inputs differ.

Examples (from the simulations/ folder):
  python run_async.py --out out_async --workers 8
  python run_async.py --out out_async_c0 --synchrony 0
  python run_async.py --out out_async_perm --electrodes linear --permute 1   # same activity, shuffled positions (Fig. 3D)
  python run_async.py --out test_async --n 8 --tstop 300                     # quick test
"""
import argparse
import os
import time

import numpy as np

import electrodes
import population

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", default=os.path.join(HERE, "..", "Single_neuron_model"),
                    help="folder with the compiled mechanisms (run nrnivmodl there first)")
    ap.add_argument("--out", default="out_async")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--synchrony", type=float, default=0.05, help="input synchrony c (both input types)")
    ap.add_argument("--tstop", type=float, default=2000.0, help="duration (ms)")
    ap.add_argument("--dt", type=int, default=4, help="time step 2^-dt ms (default 4: 0.0625 ms)")
    ap.add_argument("--electrodes", choices=["center", "seven", "linear"], default="seven")
    ap.add_argument("--keep-single", action="store_true",
                    help="store each neuron's own LFP contribution (needed for per-neuron analyses)")
    ap.add_argument("--permute", type=int, default=0, help="seed for shuffling the positions (0 = none)")
    ap.add_argument("--seed", type=int, default=1, help="seed of the neurons' random streams")
    ap.add_argument("--n", type=int, default=None, help="simulate only the first n neurons (testing)")
    a = ap.parse_args()

    n = population.n_neurons_sphere()
    pos = population.positions_uniform_sphere(n, population.SPHERE_RADIUS_UM, np.random.default_rng(12345))
    if a.permute:
        pos = pos[np.random.default_rng(a.permute).permutation(n)]
    if a.n:
        pos = pos[:a.n]
    cfg = population.default_config(
        os.path.abspath(a.model), dt=2.0 ** -a.dt, tstop=a.tstop, seed=a.seed,
        c_exc=a.synchrony, c_inh=a.synchrony, electrodes=[electrodes.point_electrodes(a.electrodes)],
        keep_single_lfp=a.keep_single)
    t0 = time.time()
    print(f"{len(pos)} neurons, asynchronous inputs, c = {a.synchrony} -> {a.out}", flush=True)
    population.run_population(pos, cfg, a.out, n_workers=a.workers)
    np.save(os.path.join(a.out, "positions.npy"), pos)
    print(f"done in {population.elapsed(t0)}")


if __name__ == "__main__":
    main()
