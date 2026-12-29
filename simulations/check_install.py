"""
check_install.py - checks that the model is compiled and the code works.

Simulates one STN neuron for 500 ms near the DBS lead, recorded by a point
electrode, the microelectrode and the DBS lead, then simulates the same
neuron at another position and checks that its spike times are unchanged
(its random streams depend only on its index). Takes ~10-20 s.

    python check_install.py [--model ../Single_neuron_model]
"""
import argparse
import os
import time

import numpy as np

import population
import run_electrodes
import stn_model

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default=os.path.join(HERE, "..", "Single_neuron_model"))
    a = ap.parse_args()
    cfg = population.default_config(os.path.abspath(a.model), tstop=500.0,
                                    electrodes=run_electrodes.electrode_specs())
    t0 = time.time()
    pos = (900.0, 0.0, 4250.0)                       # 900 um from the lead axis, level with C1
    o = stn_model.simulate_neuron(0, pos, cfg)
    rate = np.sum(o["spikes"] > 100) / 0.4
    print(f"simulated 500 ms in {time.time() - t0:.1f} s: {len(o['spikes'])} spikes "
          f"({rate:.0f} spikes/s after 100 ms)")
    for name, x in zip(o["row_names"], o["lfp"]):
        print(f"  {name:18s} SD {np.std(x[1600:]) * 1000:8.2f} nV")   # single neuron: nV range
    o2 = stn_model.simulate_neuron(0, (-200.0, 300.0, 3000.0), dict(cfg, electrode_xyz=[[0, 0, 0]],
                                                                     electrodes=None))
    # position changes the activity only through rounding of the 3D geometry
    same = np.array_equal(o["spikes"], o2["spikes"])
    ok = len(o["spikes"]) > 0 and np.all(np.isfinite(o["lfp"])) and same
    print(f"same neuron at another position: spike times identical: {same}, "
          f"max somatic potential difference {np.max(np.abs(o['vsoma'] - o2['vsoma'])):.1e} mV")
    print("OK" if ok else "PROBLEM: see above")


if __name__ == "__main__":
    main()
