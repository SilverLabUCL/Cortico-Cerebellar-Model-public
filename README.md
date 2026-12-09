# Geometric determinants of time series learning and attractor stability in closed-loop circuits: simulation and analysis code

[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

C++ simulation code and MATLAB analysis scripts accompanying the manuscript
**"Geometric determinants of time series learning and attractor stability in closed-loop circuits"** by Alessandro Barri, Harsha Gurnani and R. Angus Silver (https://doi.org/10.64898/2026.11.10.765266).

---

## Contents

1. [Overview](#1-overview)
2. [Repository structure](#2-repository-structure)
3. [Requirements](#3-requirements)
4. [Compilation](#4-compilation)
5. [Running the program](#5-running-the-program)
6. [Test simulations](#6-test-simulations)
7. [Output files](#7-output-files)
8. [MATLAB workflow](#8-matlab-workflow)
9. [Reproducing the paper](#9-reproducing-the-paper)
10. [Data availability](#10-data-availability)
11. [Computational resources and runtime](#11-computational-resources-and-runtime)
12. [Reproducibility notes](#12-reproducibility-notes)
13. [Docker](#13-docker)
14. [Licence](#14-license)
15. [How to cite](#15-how-to-cite)
16. [Contact and acknowledgements](#16-contact-and-acknowledgements)

---

## 1. Overview

This repository provides the code for the two network architectures used in the paper: a cortical-like recurrent neural network (RNN) and a cortical-like recurrent neural network connected to a cerebellar-like feed-forward layer (RNN+FFL). The programmes allow to simulate and train the networks within the reservoir computing framework, and extract the geometrical measures introduced in the paper. 

For more details on the models, please consult the paper's Methods section.

The repository contains:

- two C++ programs that simulate RNN and RNN+FFL:
  - `RNN_only.cpp`
  - `RNN+FFL.cpp`
- MATLAB scripts that load the simulation output, compute statistics and generate the figures (`all_figures_release.m` documents the MATLAB commands used to create the paper figures),
- a text file (`figure_sim_commands.txt`) listing the console commands for the simulations of each figure in the paper,
- a Dockerfile that builds a ready-to-run environment with all dependencies.

The repository does not contain the raw simulation output of the paper. The processed data
behind each figure are available in the UCL Research Data Repository (see [Data availability](#10-data-availability)).

## 2. Repository structure

The C++ programs and the MATLAB scripts live in the same (top-level) folder.

```
REP/
├── RNN_only.cpp                  # simulation: RNN only
├── RNN+FFL.cpp                   # simulation: RNN + FFL
├── headers/                      # C++ header files (including json.hpp from nlohmann/json)
├── docs/
│   └── PARAMETERS.md             # command-line options and parameters
├── simulation_results/           # all output files (written by the programs)
├── read_simulations_release.m    # MATLAB: load simulation output into a struct
├── fig_activity_release.m        # MATLAB: plots for single simulations
├── fig_RNN_scan_release.m        # MATLAB: analysis + plots, RNN_only parameter sweeps
├── fig_RNN_FFL_scan_release.m    # MATLAB: analysis + plots, RNN+FFL parameter sweeps
├── fig_multi_scan_release.m      # MATLAB: analysis + plots combining several structs
├── fig_Wout_2S_1N_release.m      # MATLAB: recreates Extended Data Fig. 2
├── fig_multi_bars_release.m      # MATLAB: bar plots of Fig. 8
├── compare_measures_release.m    # MATLAB: linear regression plots of Extended Data Fig. 3
├── merge_structs.m               # MATLAB: merge structs from several simulation batches
├── all_figures_release.m         # MATLAB: documents the commands used to create the paper figures
├── findIntersect.m               # MATLAB: helper (stability margins from Floquet analysis)
├── figure_sim_commands.txt       # console commands for the simulations of each figure
├── Dockerfile
├── .dockerignore
├── LICENSE
└── README.md
```

`simulation_results/` contains a `.gitkeep` file so that the (otherwise empty) folder
exists after cloning.

## 3. Requirements

You can either install the dependencies yourself (this section) or use the provided
[Docker image](#13-docker), which contains everything except MATLAB.

### Tested environment

| Component                                                         | Version                                                              |
| ----------------------------------------------------------------- | -------------------------------------------------------------------- |
| Operating system                                                  | Ubuntu 24.04 (Windows is not supported)                              |
| Compiler                                                          | g++ 13.3.0                                                           |
| [Armadillo](https://arma.sourceforge.net/)                        | 14.4.0 (built from source)                                           |
| [GNU Scientific Library (GSL)](https://www.gnu.org/software/gsl/) | 2.8 (built from source)                                              |
| [Boost](https://www.boost.org/)                                   | 1.83.0 (components used: `program_options`, `version`)               |
| BLAS / LAPACK                                                     | pthread-enabled OpenBLAS (used for both, accessed through Armadillo) |
| OpenMP                                                            | provided by g++ (`-fopenmp`)                                         |
| [nlohmann/json](https://github.com/nlohmann/json)                 | 3.11.2 (bundled as `headers/json.hpp`, nothing to install)           |
| MATLAB                                                            | R2024b (24.2.0.3212159), Update 9                                    |
| MATLAB toolboxes                                                  | Statistics and Machine Learning Toolbox                              |

MATLAB scripts read the JSON output with `jsondecode`.

### Installing the dependencies

**Compiler, Boost and OpenBLAS/LAPACK** (Ubuntu 24.04 packages; the packaged Boost is 1.83.0):

```bash
sudo apt update
sudo apt install build-essential cmake curl xz-utils libboost-dev libboost-program-options-dev libopenblas-pthread-dev liblapack-dev
```

**GSL 2.8 and Armadillo 14.4.0** are built from source. Download the source tarballs from the
[GSL](https://www.gnu.org/software/gsl/) and [Armadillo](https://arma.sourceforge.net/download.html)
websites, then:

```bash
# GSL
tar xzf gsl-2.8.tar.gz && cd gsl-2.8
./configure --prefix=/usr/local && make -j && sudo make install
cd ..

# Armadillo
tar xf armadillo-14.4.0.tar.xz && cd armadillo-14.4.0
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/usr/local
cmake --build build -j && sudo cmake --install build
cd ..

sudo ldconfig
```

These are the same build steps as in the [`Dockerfile`](Dockerfile), which is the tested
reference for the whole installation.

## 4. Compilation

Compile from the repository root:

```bash
g++ -O3 -o RNN_only.out RNN_only.cpp -lgsl -lgslcblas -lm -larmadillo -lboost_program_options -fopenmp

g++ -O3 -o RNN+FFL.out RNN+FFL.cpp -lgsl -lgslcblas -lm -larmadillo -lboost_program_options -fopenmp
```

| Flag                      | Purpose                                                              |
| ------------------------- | -------------------------------------------------------------------- |
| `-O3`                     | highest standard optimisation level (important for simulation speed) |
| `-lgsl -lgslcblas -lm`    | link GSL, its CBLAS interface and the math library                   |
| `-larmadillo`             | link Armadillo (which uses OpenBLAS/LAPACK underneath)               |
| `-lboost_program_options` | link Boost.Program_options (command-line parsing)                    |
| `-fopenmp`                | enable OpenMP multithreading                                         |

Compiling both programs takes about 40 s in total. Before running either program, set the number of OpenMP threads (the paper simulations used 6):

```bash
export OMP_NUM_THREADS=6
```

## 5. Running the program

Both programs take their settings from the command line, parsed with [Boost.Program_options](https://www.boost.org/doc/libs/release/doc/html/program_options.html). The options used in the test simulations, plus `--ROwrite`, are:

| Option        | Meaning                                                                                                                                              | Values used here                                                                                                                                          |
| ------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--learnmode` | what the program does                                                                                                                                | `none` (single simulation), `scan_lambda` (parameter sweep over `lambda`); all modes are listed in [`docs/PARAMETERS.md`](docs/PARAMETERS.md#learn-modes) |
| `--Ncomp`     | number of frequency components of the target signal                                                                                                  | `3` (single simulation), `1` (sweep)                                                                                                                      |
| `--Nreal`     | number of network realisations (repetitions)                                                                                                         | `1`, `3`; the paper uses 50                                                                                                                               |
| `--seed`      | seed of the random number generator (results are deterministic for a given seed)                                                                     | `-1`                                                                                                                                                      |
| `--lambda`    | multiplier that scales the frequencies of the target signal                                                                                          | `10`                                                                                                                                                      |
| `--Floquet`   | compute Floquet multipliers (`ON`/`OFF`)                                                                                                             | `OFF`                                                                                                                                                     |
| `--ROwrite`   | in a parameter sweep, also write the test-phase readout activity files (`FFLoutput_test.dat`, `RNNoutput_test.dat`) into every `parameter_i/` folder | `ON` (not used in the tests)                                                                                                                              |

The full list of options, their defaults and descriptions is printed by:

```bash
./RNN_only.out --help
./RNN+FFL.out --help
```

All options, their defaults, their allowed values (including the numerical flags stored in `flags.json`) and all learn modes are described in [`docs/PARAMETERS.md`](docs/PARAMETERS.md).

Every run also writes a **log file**, `simulation_results/log_file.dat`, that accumulates a record of which stage of the program is currently executing. A new run overwrites the log file.

## 6. Test simulations

Run these from the repository root after compiling (and after `export OMP_NUM_THREADS=6`). All four commands print a console summary: key parameters, the names of the folders where output is saved, and the Armadillo and Boost versions in use.

| #   | Command                                                                                   | Runtime | What it produces                                                                    |
| --- | ----------------------------------------------------------------------------------------- | ------- | ----------------------------------------------------------------------------------- |
| 1   | `./RNN_only.out --learnmode none --Ncomp 3 --Nreal 1 --seed -1 --lambda 10 --Floquet OFF` | ~5 s    | A single RNN-only simulation like the one in **Fig. 3b-d**                          |
| 2   | `./RNN+FFL.out --learnmode none --Ncomp 3 --Nreal 1 --seed -1 --lambda 10 --Floquet OFF`  | ~5 s    | A single RNN+FFL simulation like the one in **Fig. 3f-h**                           |
| 3   | `./RNN_only.out --learnmode scan_lambda --Ncomp 1 --Nreal 3 --seed -1 --Floquet OFF`      | ~6 min  | RNN-only parameter sweep: a low-repetition (3 instead of 50) version of **Fig. 1d** |
| 4   | `./RNN+FFL.out --learnmode scan_lambda --Ncomp 1 --Nreal 3 --seed -1 --Floquet OFF`       | ~8 min  | RNN+FFL parameter sweep: a low-repetition (3 instead of 50) version of **Fig. 1d**  |

Runtimes are for the hardware described in [Section 11](#11-computational-resources-and-runtime).

**Note:** every call of a program overwrites the contents of `simulation_results/` from previous runs.

### What the output should look like

All output is written to `simulation_results/` (see [Output files](#7-output-files)).

- **Tests 1 and 2** (single simulations) write the general files (`parameters.json`,
  `flags.json`, the population firing-rate files, `log_file.dat`) and a subfolder `parameter_1/`. It contains, among others, the readout activity files and `weights_single_trial.json` with the network connectivity.
- **Tests 3 and 4** (sweeps) create, for each parameter set `i` of the sweep, a folder
  `parameter_i/` containing the same kind of files as in the single-simulation case, except that `weights_single_trial.json` is not written. The readout activity files are only written if `--ROwrite ON` is added to the command.

### Checking that a test worked

1. The console summary appears and reports the expected Armadillo (14.4.0) and Boost (1.83.0) versions.
2. The files and folders listed in [Output files](#7-output-files) exist and are non-empty.
3. Load the output in MATLAB with `read_simulations_release.m`, then plot it with
   `fig_activity_release.m` (tests 1 and 2, compare with Fig. 3b-d and 3f-h) or `fig_RNN_scan_release.m` / `fig_RNN_FFL_scan_release.m` (tests 3 and 4, compare with Fig. 1d, keeping in mind that only 3 repetitions are used). Example calls are given in [Section 8](#8-matlab-workflow).

## 7. Output files

All output is written to `simulation_results/`. Files with the extension `.json` are in JSON format (written with [nlohmann/json](https://github.com/nlohmann/json)); all other output files are plain text. **`simulation_results/`**

| File / folder                             | Format | Contents                                                                                                       |
| ----------------------------------------- | ------ | -------------------------------------------------------------------------------------------------------------- |
| `log_file.dat`                            | text   | log of the program's progress (overwritten by each run)                                                        |
| `parameters.json`                         | JSON   | all simulation parameters                                                                                      |
| `flags.json`                              | JSON   | all flags (the flag `learnflag` tells the MATLAB scripts whether the output is a single simulation or a sweep) |
| `nuRNN_test`, `nuRNN_openloop`            | text   | RNN population firing rates from the test phase and from an open-loop phase                                    |
| `nuFFL_test`, `nuFFL_openloop`            | text   | the same for the FFL population (written only by `RNN+FFL.out`)                                                |
| `parameter_1/` (`parameter_i/` in sweeps) |        | one folder per parameter set, see below                                                                        |

**`parameter_1/` (`parameter_i/`)**: for each network realisation (`Nreal`):

| File                                       | Format | Contents                                                                                                                                                                                                                              |
| ------------------------------------------ | ------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `targets.json`                             | JSON   | target signals                                                                                                                                                                                                                        |
| `stats.json`                               | JSON   | network firing-rate statistics                                                                                                                                                                                                        |
| `measures.json`                            | JSON   | network representational measures                                                                                                                                                                                                     |
| `RNNoutput_test.dat`, `FFLoutput_test.dat` | text   | test-phase readout neuron activity of the RNN (`RNNoutput_test.dat`) and of the FFL (`FFLoutput_test.dat`, written only by `RNN+FFL.out`). Written in single simulations; in sweeps only with `--ROwrite ON`                          |
| `weights_single_trial.json`                | JSON   | network connectivity (recurrent weights, readout weights, etc.) together with single-unit time constants, gains and thresholds, from a single trial. Written **only in single simulations** (`parameter_1/`), not in parameter sweeps |

Each new run overwrites all content from previous simulations in this folder.

## 8. MATLAB workflow

```
C++ programs  ->  files in simulation_results/  ->  read_simulations_release.m  ->  MATLAB struct
              ->  (optional) merge_structs.m: merge structs from several batches
              ->  fig_*_release.m (statistics over realisations + plots)
```

The MATLAB scripts are located in the same folder as the C++ programs. Run them with the repository root as the current folder. Requires MATLAB R2024b and the Statistics and Machine Learning Toolbox.

| Script                       | Purpose                                                                                                                                                                                                                                                                                                                          |
| ---------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `read_simulations_release.m` | Reads the simulation data from the output folder and puts everything into a MATLAB struct. It distinguishes a single simulation from a parameter sweep by evaluating the variable `learnflag` in `flags.json`; the struct has a slightly different layout in the two cases.                                                      |
| `fig_activity_release.m`     | Plots the output of a **single simulation** (e.g. test commands 1 and 2). Can plot principal-component modes and Fourier modes of the population activity. Reads the data from the struct.                                                                                                                                       |
| `fig_RNN_scan_release.m`     | Analyses and plots **RNN_only parameter sweeps** (e.g. test command 3). Averages measures extracted from the simulations over multiple realisations and plots, for example, average output errors, principal angles, norms and Floquet multipliers in multiple panels. Reads the struct created by `read_simulations_release.m`. |
| `fig_RNN_FFL_scan_release.m` | Same as `fig_RNN_scan_release.m`, for **RNN+FFL** sweeps (e.g. test command 4).                                                                                                                                                                                                                                                  |
| `fig_multi_scan_release.m`   | Data analysis and plotting from **several structs**, allowing multiple curves in the same panel.                                                                                                                                                                                                                                 |
| `fig_Wout_2S_1N_release.m`   | Recreates **Extended Data Fig. 2**. It is called in `all_figures_release.m` and needs no external input (no simulation output is required).                                                                                                                                                                                      |
| `fig_multi_bars_release.m`   | Generates the **bar plots in Fig. 8**.                                                                                                                                                                                                                                                                                           |
| `compare_measures_release.m` | Generates the **linear regression plots in Extended Data Fig. 3**.                                                                                                                                                                                                                                                               |
| `merge_structs.m`            | Merges two MATLAB structs containing **parameter sweeps**, for example from multiple batches (useful when long simulations have to be split up). It checks that the structs are compatible and updates `Nreal`, `Nreal_indv` and `RNseed` in `Sout.parameters`.                                                                  |
| `all_figures_release.m`      | Documents the **MATLAB commands that were used to create the paper figures** from the simulation structs. It needs the structs generated from the raw simulation data and is not meant to run out of the box (see [Section 9](#9-reproducing-the-paper)).                                                                        |
| `findIntersect.m`            | Helper routine used by the plotting scripts to find the stability margins obtained from the Floquet analysis.                                                                                                                                                                                                                    |

### Example calls

**Load the simulation output into a struct** (works for a single simulation or a parameter sweep; the struct is created in the MATLAB workspace):

```matlab
MAT_STRUCT = read_simulations_release('simulation_results/');
```

**Single simulation** (e.g. after test 1 or 2): plot the activity of the readout unit, the
activity of some example neurons in the RNN and the FFL, the principal component modes and, in this example, the first 6 Fourier modes:

```matlab
fig_activity_release(MAT_STRUCT, 'show output', 'show activity', 'show modes', 6);
```

**RNN_only parameter sweep** (e.g. after test 3): plot statistics of the sweep versus the sweep parameter. Here: RMSE, task-relevant vector norms and the sine product (as defined in the paper). `'RMSE log axis'` sets the y-axis of the RMSE panel to log scale and `[1e-3 1]` sets its y-axis limits. `'parameters'` adds a figure panel that lists the most important parameters of the simulation:

```matlab
fig_RNN_scan_release(MAT_STRUCT, 'RMSE log axis', [1e-3 1], 'RMSE', 'norms', 'sine product', 'parameters');
```

**RNN+FFL parameter sweep** (e.g. after test 4): same as above, for RNN+FFL data:

```matlab
fig_RNN_FFL_scan_release(MAT_STRUCT, 'RMSE log axis', [1e-3 1], 'RMSE', 'norms', 'sine product', 'parameters');
```

**Several parameter sweeps in the same panels** (here two structs, e.g. one from each program):

```matlab
fig_multi_scan_release('data', MAT_STRUCT_1, MAT_STRUCT_2, 'RMSE log axis', [1e-3 1], 'RMSE', 'norms', 'sine product');
```

**Merge two parameter sweeps** (for example from two simulation batches):

```matlab
Sout = merge_structs(S1, S2);
```

`S1` and `S2` are structs containing parameter sweeps and `Sout` combines both. The function checks that `S1` and `S2` are compatible and writes the appropriately updated fields `Nreal`, `Nreal_indv` and `RNseed` to `Sout.parameters`.

The exact calls used to create the paper figures, with all the options used there, are listed in `all_figures_release.m`.

## 9. Reproducing the paper

The paper figures were created in MATLAB from the simulation output. **`all_figures_release.m`** documents the MATLAB commands that were used for each figure. These commands require the MATLAB structs generated from the raw simulation data (see [Section 8](#8-matlab-workflow)), which are not archived, so the file documents the exact calls but cannot recreate the figures out of the box. The one exception is Supplementary Fig. 2: `fig_Wout_2S_1N_release.m` needs no external input and can be run directly.

The file **`figure_sim_commands.txt`** lists the console commands used for the simulations of each figure in the paper. If a long simulation was split into several batches, the resulting structs can be combined with `merge_structs.m`.

There are two ways to proceed:

- **(a) Use the processed data (fast).** Download the processed plain-text data from the UCL Research Data Repository ([Section 10](#10-data-availability)). The files contain the data shown in the figures and are described on the repository page; they can be plotted with any plotting tool. No C++ compilation and no MATLAB are needed.
- **(b) Rerun the simulations (slow).** Compile the programs (or use the Docker image), run the relevant commands from `figure_sim_commands.txt`, load the output with `read_simulations_release.m` (merging batches with `merge_structs.m` if needed), and run the corresponding commands from `all_figures_release.m`. Expect runtimes of up to several hours per figure
  ([Section 11](#11-computational-resources-and-runtime)).

## 10. Data availability

The processed data used to generate the figures are available in the UCL Research Data Repository at **https://doi.org/10.5522/04/35251489** (license: CC BY 4.0).

- **Contents:** the processed data underlying the figures, in plain-text format. The files and their layout are described on the repository page. Raw simulation output is *not* included, which is why `all_figures_release.m` documents the figure commands rather than running out of the box ([Section 9](#9-reproducing-the-paper)).
- **Random number seeds:** the data record also contains the random number seeds used for the simulations (`RNseed`) and the number of repetitions per seed (`Nreal_indv`).
- **Versions:** [TODO: state which version of the data record matches which code release (release tag), and which version DOI to cite for the exact data used in the paper]

## 11. Computational resources and runtime

The runtimes below were measured on a Lenovo ThinkPad P14s Gen 5 (Intel Core Ultra 7 155H, 22 threads, 32 GB RAM) under Ubuntu 24.04, using 6 OpenMP threads. Some of the simulations for the paper were run on other CPUs (same Ubuntu environment, 6 OpenMP threads), so runtimes on those machines can differ. 

| Task                                                                                                | Approximate runtime (ThinkPad P14s Gen 5) |
| --------------------------------------------------------------------------------------------------- | ----------------------------------------- |
| Compilation (both programs)                                                                         | ~40 s                                     |
| Test simulations 1 and 2                                                                            | ~5 s each                                 |
| Test simulation 3                                                                                   | ~6 min                                    |
| Test simulation 4                                                                                   | ~8 min                                    |
| Typical full parameter sweep (50 repetitions), RNN_only or RNN+FFL, **without** Floquet multipliers | ~1 hour                                   |
| Typical full parameter sweep (50 repetitions), RNN_only or RNN+FFL, **with** Floquet multipliers    | ~10 hours                                 |
| Fig. 8 (the most complex architecture, Fig. 8g, including Floquet multipliers)                      | ~50 hours                                 |

Disk space: small; the whole repository including the simulated data is typically smaller than 50 MB.

## 12. Reproducibility notes

- Results are deterministic given a random number seed (`--seed`).
- The random number seeds and the number of repetitions per seed used for the paper simulations are stored in the data record ([Section 10](#10-data-availability)) as `RNseed` and `Nreal_indv`. `merge_structs.m` keeps these fields (and `Nreal`) up to date when sweeps from several batches are merged.
- The simulation results obtained with the Docker image match those from the native Ubuntu 24.04 installation described in [Section 3](#3-requirements).

## 13. Docker

The [`Dockerfile`](Dockerfile) builds an image based on Ubuntu 24.04 with g++, Boost, OpenBLAS,
GSL 2.8 and Armadillo 14.4.0 (the last two built from source), and compiles both programs with the commands from [Section 4](#4-compilation). MATLAB is not included; run the MATLAB scripts on the host machine, on the output written by the container.
The image was tested on x86-64 Ubuntu 24.04; other architectures were not tested.

**Install Docker** following the [official instructions](https://docs.docker.com/engine/install/ubuntu/).

**Build the image** (from the repository root; takes a few minutes):

```bash
docker build -t rep .
```

**Run a simulation.** Mount a host folder as `simulation_results/` so that the output is
written to your machine (here `results/`; test simulation 1 as an example):

```bash
mkdir -p results
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$(pwd)/results:/rep/simulation_results" \
  rep ./RNN_only.out --learnmode none --Ncomp 3 --Nreal 1 --seed -1 --lambda 10 --Floquet OFF
```

- Use a different host folder for each run, since each run overwrites the contents of `simulation_results/`.
- `--user "$(id -u):$(id -g)"` makes the output files belong to your user instead of root.
- The default is 6 OpenMP threads; change it with `-e OMP_NUM_THREADS=N`.
- For an interactive shell inside the container, run `docker run --rm -it --user "$(id -u):$(id -g)" -v "$(pwd)/results:/rep/simulation_results" rep`.
- Rebuild the image after changing the source code.

**Analyse the output in MATLAB** on the host, for example:

```matlab
MAT_STRUCT = read_simulations_release('results/');
```

## 14. License

- **Code:** MIT (see [`LICENSE`](LICENSE)). The bundled `headers/json.hpp` is from
  [nlohmann/json](https://github.com/nlohmann/json) (MIT license).
- **Data in the UCL Research Data Repository:** CC BY 4.0.

## 15. How to cite

If you use this code or data, please cite the paper:

```bibtex
@article{[KEY],
  title   = {Geometric determinants of time series learning and attractor stability in closed-loop circuits},
  author  = {Barri, Alessandro and Gurnani, Harsha and Silver, R. Angus},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.11.10.765266}
}
```
