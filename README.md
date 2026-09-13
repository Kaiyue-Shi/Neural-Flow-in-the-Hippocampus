# Neural-Flow-in-the-Hippocampus

Code and data for:

> K. Shi and C. W. Lynn, "Irreversible Behavior Drives Neural Flows in the Hippocampus" (2026).

## Abstract

In the brain, neural activity undergoes directed flows between states, thus breaking time-reversal
symmetry. At the same time, animals also exhibit irreversible flows between behavioral states. Yet
it remains unclear whether — and how — irreversibility in the brain relates to irreversibility in
behavior. Here, we explore this connection in the hippocampus, where neural activity encodes
physical location. We show that hippocampal irreversibility can be quantified using the time-delayed
cross-correlations between neurons. As a mouse moves along a virtual track, we find that physical
flows through the animal's environment generate neural flows through its cognitive map. Strikingly,
this neural irreversibility is explained by a minimal model with only three parameters: the average
velocity of the mouse, the variance in this velocity, and the resolution of the neural encoding.
Together, these results provide a mechanistic understanding of irreversibility in the hippocampus and
shed light on the links between symmetry breaking in the brain and behavior.

## Repository structure

```
.
├── data/            Raw neural recordings and trajectory
│   └── derived/     Outputs of code/si/determinePlaceCell.m (not raw data)
├── functions/        Shared MATLAB helper functions used across scripts
├── code/
│   ├── main/         Scripts (.m) reproducing the main text figures 1-5
│   └── si/           Scripts (.m) reproducing the supplementary figures S1-S5
└── figures/          Rendered output figures (PDF), organized to mirror code/
    ├── main/
    └── si/
```

### Data

`data/` contains the raw experimental inputs:

| File | Description |
| --- | --- |
| `spkt.mat` | Spike trains for all 1485 recorded neurons |
| `Traj.mat` | Mouse trajectory along the virtual circular track |

`data/derived/` contains outputs computed from the raw data by
[`code/si/determinePlaceCell.m`](code/si/determinePlaceCell.m) — **not** raw data:

| File | Variable | Description |
| --- | --- | --- |
| `cells.mat` | `cells`, a `(ncells, 1)` struct | Per-neuron firing statistics and place field info computed by `determinePlaceCell.m` |
| `isPlace.mat` | `isPlace`, a `(ncells, 1)` double | Indicator of which of the 1485 neurons pass the place-cell shuffle test (462 do) |

If you want to regenerate `data/derived/` from scratch, run `determinePlaceCell.m` (see Code below)
and save the resulting `cells` and `isPlace` variables to `data/derived/cells.mat` and
`data/derived/isPlace.mat`, respectively.

### Code

Each `.m` script under `code/` corresponds to one or more panels of a figure.
`code/si/determinePlaceCell.m` is the one exception — it does not produce a figure; instead it
classifies which neurons are place cells and computes their firing statistics, producing
`data/derived/cells.mat` and `data/derived/isPlace.mat` (see Data above), which several other scripts
load.

The three parameters of the model (see Abstract) are estimated from experimental data in two SI
scripts: the mean velocity `v` and diffusion coefficient `D` are estimated in
[`code/si/FigS5_v_D_estimation.m`](code/si/FigS5_v_D_estimation.m), and the place field width `sigma`
is estimated in [`code/si/determinePlaceCell.m`](code/si/determinePlaceCell.m).

Each script resolves `data/`, `data/derived/`, and `functions/` relative to its own file location
(via `mfilename`), so every script is self-contained and can be run directly, independently of any
other script or of MATLAB's current folder.

## Requirements

- MATLAB (no toolboxes beyond base MATLAB are required)

## Usage

```bash
git clone https://github.com/Kaiyue-Shi/Neural-Flow-in-the-Hippocampus.git
```

Open any script under `code/main/` or `code/si/` in MATLAB and run it.

## License

This project is released under the [MIT License](LICENSE).
