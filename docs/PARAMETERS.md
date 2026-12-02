# Command-line options and parameters

This document describes the most important command-line options of the two simulation programs
(`RNN_only.out` and `RNN+FFL.out`)..
The options are parsed with [Boost.Program_options](https://www.boost.org/doc/libs/release/doc/html/program_options.html).
The full list can be printed via `--help`:

```bash
./RNN_only.out --help
./RNN+FFL.out --help
```
## How the options are used

- Options are given as `--name value`, for example `--Nreal 3 --lambda 10`.
- String values are case sensitive (`ON`, not `on`). 
- The values used in a run are written to `parameters.json` in `simulation_results/`, and the numerical
  flags that the strings are translated into (see [Allowed values and flags](#allowed-values-and-flags))
  to `flags.json`.

## Options

### General options

| Option | Type | Default | Description |
|---|---|---|---|
| `--help` | – | – | Print the list of options and exit |
| `--seed` | int | `-1` | Random number seed. The default `-1` is a fixed seed: results are deterministic |
| `--Nreal` | int | `10` | Number of network realisations (repetitions); the paper uses 50 |
| `--noise` | string | `none` | Noise mode, see [Allowed values and flags](#allowed-values-and-flags) |
| `--Floquet` | string | `OFF` | Calculate Floquet multipliers (`ON`/`OFF`) |
| `--ROwrite` | string | `OFF` | Write the read-out unit output to file (`ON`/`OFF`); see [Output files](../README.md#7-output-files) |
| `--INT_delta_abs` | double | `1e-3` | Target absolute error of the numerical integration |
| `--INT_delta_rel` | double | `1e-3` | Target relative error of the numerical integration |

### Input / target signal options

| Option | Type | Default | Description |
|---|---|---|---|
| `--lambda` | double | `5` | Fundamental frequency of the signal (multiplier that scales the signal frequencies) |
| `--Ncomp` | int | `1` | Number of frequency components of the target signal |

### Learning and testing options

| Option | Type | Default | Description |
|---|---|---|---|
| `--learnmode` | string | `cerebellum` | Learn mode or parameter scan, see [Learn modes](#learn-modes) |
| `--LRule` | string | `LS` | Learning rule: `RLS`, `LS`, `RR`, `PINV` or `DELTA` |
| `--T_learn` | double | `10` | Length of the learning phase (number of periods) |
| `--T_test` | double | `20` | Length of the test phase (number of periods) |
| `--sigmaLS` | double | `1e-2` | Regularisation parameter for LS or RR learning |
| `--delta_eta` | double | `20.0` | Initial learning rate of the DELTA rule |

### RNN options

| Option | Type | Default | Description |
|---|---|---|---|
| `--Ncx` | int | `500` | Number of RNN units |
| `--g` | double | `0.9` | Recurrent weight gain |
| `--tau_mode` | string | `OFF` | Distribute the RNN time constants (`ON`/`OFF`) |
| `--tau_avrg` | double | `0.01` | Average time constant of the RNN units |
| `--tau_std` | double | `0.01` | Standard deviation of the RNN unit time constants |
| `--activation_function` | string | `tanh` | Activation function of the RNN units: `tanh` or `linear` |
| `--sigmaN` | double | `5e-3` | Standard deviation of the noise added to the RNN units |

### FFL options

| Option | Type | Default | Description |
|---|---|---|---|
| `--Ngc` | int | `500` | Number of GCs |
| `--sigmaNgc` | double | `5e-3` | Standard deviation of the noise added to the GCs (the default equals the default of `--sigmaN`, see the note below) |
| `--activation_function_GC` | string | `softplus` | Activation function of the GCs: `relu`, `tanh`, `softplus` or `linear` |
| `--taugc_mode` | string | `OFF` | GC time constants: `ON`, `OFF` or `HETERO` |
| `--GoC_mode` | string | `MFSD` | Golgi cell mode: `ON`, `OFF` or `MFSD` |
| `--Wgoc` | double | `0.75` | Average GoC to GC weight |
| `--sp_alpha` | double | `20` | Sharpness of the GC softplus function |
| `--fc_avrg` | double | `0.5` | Average GC coding level |

## Allowed values and flags

String options are translated into integer flags, which are stored in `flags.json`.
The MATLAB scripts use some of them (for example `learnflag` identifies a single simulation or a parameter
scan). Any other value than those listed makes the program stop with an error.

| Option | Flag variable | Allowed values (flag value) | Default |
|---|---|---|---|
| `--signaltype` | `signalflag` | `quadruple_sine` (0), `sine` (22), `cosine_fixed` (23), `zero_signal` (−1) | `cosine_fixed` |
| `--noise` | `noiseflag` | `none` (−1), `constant` (0), `proportional` (1) | `none` |
| `--LRule` | `LRflag` | `RLS` (0), `DELTA` (1), `LS` (2), `RR` (3), `PINV` (4) | `LS` |
| `--activation_function` | `actfuncflag` | `tanh` (0), `linear` (1) | `tanh` |
| `--activation_function_GC` | `actfuncflag_GC` | `relu` (0), `softplus` (1), `linear` (2), `tanh` (3) | `softplus` |
| `--GoC_mode` | `gocmodeflag` | `OFF` (0), `ON` (1), `MFSD` (3) | `MFSD` |
| `--tau_mode` | `taudistrbflag` | `OFF` (0), `ON` (1) | `OFF` |
| `--taugc_mode` | `taugcmodeflag` | `OFF` (0), `ON` (1), `HETERO` (2) | `OFF` |
| `--Floquet` | `floquetflag` | `OFF` (0), `ON` (1) | `OFF` |
| `--ROwrite` | `ROwriteflag` | `OFF` (0), `ON` (1) | `OFF` |
| `--learnmode` | `learnflag` | see [Learn modes](#learn-modes) | `cerebellum` |

## Learn modes

`--learnmode` selects either a single simulation or a parameter scan. In a scan, the swept parameter takes

| Value | `learnflag` | Description |
|---|---|---|
| `none` | 0 | Single simulation without learning; used for the test simulations 1 and 2 in the README |
| `cortex` | 1 | Single simulation with RNN learning |
| `cerebellum` | 2 | Single simulation with FFL learning  |
| `scan_Wgoc` | 106 | Scan over `--Wgoc` |
| `scan_Ncomp` | 107 | Scan over `--Ncomp` |
| `scan_sigAmp` | 108 | Scan over `--sigAmp` |
| `scan_lambda` | 109 | Scan over `--lambda` (used in test simulations 3 and 4) |
| `scan_Tlearn` | 110 | Scan over `--T_learn` |
| `scan_g` | 113 | Scan over `--g` |
| `scan_eta` | 114 | Scan over `--delta_eta` |
| `scan_sigmaLS` | 120 | Scan over `--sigmaLS` |
| `scan_fcoding` | 123 | Scan over the GC coding level (fc_avrg) |
| `scan_sp_alpha` | 124 | Scan over `--sp_alpha` |
| `scan_rho_Wfb12` | 128 | Scan over `--rho_Wfb12` |
| `scan_sigAmp_intf` | 129 | Scan over `--sigAmp_intf` |
| `scan_gain` | 131 | Scan over the GC gain `--sigAmp_intf`  |

## Parameters without a command-line option

Some parameters are set in the code and cannot be changed from the command line. 
They can be found in the files `headers/set_parameters_flags_v2.h` and `headers/set_parameters_flags_RNN_only_v2.h`.


