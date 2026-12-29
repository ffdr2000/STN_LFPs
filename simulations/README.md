# STN population simulations: inputs and recording electrodes

This folder contains the simulation code of the revised manuscript: populations
of multicompartment STN neurons driven by asynchronous or oscillatory inputs,
recorded by point electrodes, by an intraoperative microelectrode and by an
implanted DBS lead.

The model is the one of the original scripts in the repository root
(`lfp_computation.py`, `lfp_beta.py`). See [Differences from the original
scripts](#differences-from-the-original-scripts) for what changed.

## Contents

| File | What it does |
| --- | --- |
| `inputs.py` | Afferent spike trains: Poisson inputs with within-neuron synchrony c, oscillatory rate modulation, burst envelopes, per-neuron phase offsets (PLV) |
| `stn_model.py` | One STN neuron: morphology, synapses, simulation, and its contribution to every electrode |
| `electrodes.py` | Electrode models (point, contact-surface average, finite element lead fields) and recording "scenes" |
| `electrode_fem.py` | Finite element lead fields of the DBS lead and of the microelectrode, and their interpolation at the neuron compartments |
| `population.py` | Neuron positions, the configuration with all parameters, the parallel driver that writes results to disk, and functions to load results |
| `leadfields/` | Precomputed lead fields: Medtronic 3389 DBS lead (with encapsulation) and FHC microelectrode (no encapsulation) |
| `run_async.py` | Asynchronous inputs, any input synchrony |
| `run_beta.py` | Fitted beta inputs, continuous or in bursts |
| `run_frequency_plv.py` | Oscillatory inputs at any frequency and any phase alignment across neurons |
| `run_electrodes.py` | Microelectrode and DBS lead recording the same activity |
| `check_install.py` | Checks that the model is compiled and the code runs (one neuron, ~15 s) |

| Script | Figures |
| --- | --- |
| `run_async.py` | Asynchronous reference for all comparisons (same neurons as the other 600-µm runs) |
| `run_beta.py` | Fig. 4A–D (stationary and burst beta) |
| `run_frequency_plv.py` | Fig. 4E–H (frequency × PLV grid) |
| `run_electrodes.py` | Fig. 6 and the supplementary figure on bipolar montages |

## Installation

Requirements: Python ≥ 3.9, [NEURON](https://nrn.readthedocs.io) ≥ 8.2,
[LFPy](https://lfpy.readthedocs.io) ≥ 2.3, numpy, scipy, matplotlib. The
simulations of the paper were run with NEURON 8.2.6 / LFPy 2.3.5 and with
NEURON 9.0.2 / LFPy 2.3.9.

```bash
pip install -r requirements.txt
cd ../Single_neuron_model && nrnivmodl && cd ../simulations   # compile the ion channels and synapses
```

Run the scripts from this folder. By default they look for the compiled model
in `../Single_neuron_model`; use `--model` to point elsewhere.

Rebuilding the lead fields (not needed to run simulations) also requires
`triangle` and `scikit-fem` (`pip install triangle scikit-fem`):

```bash
python electrode_fem.py dbs3389   # -> leadfield_dbs3389.npz
python electrode_fem.py fhc       # -> leadfield_fhc.npz
```

## Quick test

```bash
python check_install.py
```

Each script accepts `--n` (number of neurons) and `--tstop` (ms). A few
neurons for a few hundred milliseconds run in about a minute:

```bash
python run_async.py --n 4 --tstop 300 --workers 4 --out test_async
python run_beta.py --mode burst --n 4 --tstop 1500 --workers 4 --out test_burst
python run_frequency_plv.py --freqs 20 --plvs 0.5 --n 4 --tstop 300 --workers 4 --out test_freq
python run_electrodes.py --conditions async --n 4 --tstop 300 --workers 4 --out test_electrodes
```

```python
import population
lfp, rows, t = population.load_lfp("test_electrodes/async")       # uV, row names, ms
c1_c2 = population.bipolar(lfp, rows, "lead:C1", "lead:C2")
micro = population.bipolar(lfp, rows, "no_lead:tip", "no_lead:cannula")
```

## The model in brief

All parameters, their sources and the species they come from are listed in
Supplementary Table S1.

- **Neuron.** Multicompartment STN projection neuron (Miocinovic et al., 2006),
  axon removed. 883 pallidal GABA-A synapses on the soma and on dendrites
  within 100 µm of it, and 2,207 cortical AMPA synapses on the distal
  dendrites, all modelled as `Exp2Syn`:

  | Synapse | Rise | Decay | Reversal | Conductance |
  | --- | --- | --- | --- | --- |
  | Pallidal (GABA-A) | 1.1 ms | 7.8 ms | −80 mV | 0.28 nS |
  | Cortical (AMPA) | 0.1 ms | 3 ms | 0 mV | 15 nS |

  Each neuron has a random orientation. There are no connections between STN
  neurons.
- **Inputs** (`inputs.py`). Every afferent fires as a Poisson process,
  cortical afferents at ν_ctx = 3.5 spikes/s and pallidal afferents at
  ν_pall = 33 spikes/s.
  - **Input synchrony c** (default 0.05) is generated with a shared-parent
    process. Each neuron and input type gets a parent train at rate ν/c, from
    which every afferent keeps each spike with probability c. This correlates
    the afferents of one neuron, but not those of different neurons.
  - **Oscillatory inputs** modulate the rates as ν + A·e(t)·sin(2πf(t + d_k)),
    with the pallidal modulation shifted by Δφ. Fitted beta values: f = 23 Hz,
    A_ctx = 1.5 and A_pall = 7.5 spikes/s, Δφ = −3π/4.
    - The spread of the per-neuron time offsets d_k sets the phase alignment
      across neurons (PLV).
    - e(t) is 1 for a continuous oscillation, or a population-wide burst
      envelope (about 1 burst/s, median duration 180 ms).
- **Population** (`population.py`). 6,000 neurons/mm³, uniformly placed:
  - **Microelectrode analyses:** 5,428 neurons in a sphere of 600 µm radius.
  - **DBS lead:** 192,624 neurons in a cylinder of 1,235 µm radius around the
    lead.
- **Extracellular potential** (`electrodes.py`). Computed from the
  transmembrane currents of every compartment in a homogeneous medium
  (0.3 S/m).
  - **Point electrodes** use the line-source approximation.
  - **The microelectrode** (FHC; signal = tip − cannula) and **the DBS lead**
    (Medtronic 3389; 100-µm encapsulation layer at 0.032 S/m) use finite
    element lead fields, following Lempka & McIntyre (2013).
  - **Neurons crossing the lead** are re-oriented around their soma. Neurons
    whose soma lies inside it are excluded.

## Configuration

Everything that defines a run is in one dictionary, built by
`population.default_config()`; the docstring lists every key. Modulated
inputs are added with `population.oscillatory_config()`. To run your own
condition from Python:

```python
import numpy as np, electrodes, inputs, population

n = population.n_neurons_sphere()                                   # 5,428
pos = population.positions_uniform_sphere(n, 600, np.random.default_rng(12345))
cfg = population.default_config("../Single_neuron_model", tstop=2000,
                                electrodes=[electrodes.point_electrodes("center")])
offsets, _ = inputs.plv_offsets_ms(n, freq=10, plv=0.5)
cfg = population.oscillatory_config(cfg, freq=10, amp_exc=1.5, amp_inh=7.5,
                                    phase_inh=-3 * np.pi / 4, offset_exc=offsets, rate_dt=0.1)
population.run_population(pos, cfg, "out_10Hz_plv05", n_workers=8)
```

**Reproducibility.** Each neuron draws its initial potential, orientation,
synapse sites and input spike trains from random streams seeded by
(`seed`, neuron index), so none of these depends on its position or on the
other neurons:

- runs with the same `seed` contain the same neurons, so conditions differ
  only in what was changed;
- shuffled positions (`run_async.py --permute`) give the same activity at
  different places.

Position affects the simulated activity only through floating-point rounding
of the neuron's 3D geometry in NEURON. In our tests, spike times were
identical and the somatic potential differed by less than 0.05 mV.

## Output

Each run writes a folder with the population LFP (`lfp_sum.npy`, µV, one row
per electrode, names in `lfp_rows.json`), the configuration (`cfg.json`), the
soma positions, and per-neuron results in `chunk_*.npz` files:

- spike times;
- somatic potential;
- total excitatory and inhibitory synaptic currents;
- optionally (`--keep-single`), each neuron's own contribution to the LFP.

The format is described at the top of `population.py`. Runs can be
interrupted and restarted with the same command; finished neurons are not
simulated again.

## Run time

About 6–9 s of CPU time per simulated second per neuron (dt = 2⁻⁴ ms).

| Run | Neurons | Simulated time | Time on 22 cores |
| --- | --- | --- | --- |
| 600-µm population | 5,428 | 2 s | ~1 h |
| Frequency × PLV grid (30 conditions, 2–4 s each) | 5,428 each | 2–4 s | ~2 days |
| DBS lead population, per condition | 192,624 | 2 s | ~1.5 days |

`run_electrodes.py --estimate` prints the estimate for the DBS lead
population. With `--keep-single`, a DBS-lead condition needs about 90 GB of
disk.

## Differences from the original scripts

- **Neuron placement.** `generate_random_positions_in_sphere()` in the
  original scripts drew the polar angle uniformly, which concentrates neurons
  along the z axis. Positions are now uniform in volume.
- **Merged synapses.** Synapses of the same type on the same compartment
  share one `Exp2Syn` fed by the merged spike trains. Because `Exp2Syn` is
  linear, the conductance is identical.
- **No stored currents.** The LFP is computed during the simulation, so the
  transmembrane currents are never stored. This uses about 4 times less
  memory per neuron.
- **Per-neuron random streams** replace the global random state (see
  Reproducibility).
- **Beta inputs** use the parameters of the revised fit (A_ctx = 1.5,
  A_pall = 7.5 spikes/s, Δφ = −3π/4; previously 3, 7.5 and −π/2), and can be
  delivered in bursts.
- **The microelectrode lead field** has no encapsulation layer, which only
  forms around chronic implants. In the paper runs, the layer-free field was
  applied to the neurons within 500 µm of the tip and to farther neurons whose
  dendrites reach it. This code applies it to all neurons, so its
  microelectrode signal can differ slightly from the published one.
