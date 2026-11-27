# KarstWeave

KarstWeave 0.2.0 is a desktop and command-line generator of three-dimensional karst conduit centerlines. It constructs a candidate graph, solves hydraulic flow across the graph, feeds dissolution-driven changes in effective throat radii back into the flow solution, and extracts centerlines using the final inlet–outlet flow partitioning.

This repository accompanies the manuscript *KarstWeave — A Three-Dimensional Karst Conduit Centerline Generator with Hydraulic Flow Partitioning and Dissolution Feedback*. All three manuscript cases run with the same calculation engine. The output geometry consists of centerline edges. The effective throat radii characterize flow and dissolution at the scale of the model.

## Install and launch

On 64-bit Windows, double-click `start_karstweave.bat` from the project folder. It looks for Python 3.11 or 3.12 with Tk, first through the Windows Python launcher and then on `PATH`. An existing Anaconda installation on `PATH` can provide Python. If neither version is available, install [Python 3.11](https://www.python.org/downloads/release/python-3119/) with Tcl/Tk and the Windows Python launcher.

On first launch, the script creates `.venv` and installs the pinned dependencies in `requirements.txt` from the configured package index. First-time installation requires internet access. Git excludes `.venv` and run results through `.gitignore`.

If you installed Python 3.11 from python.org and prefer a manual setup, open the project folder in PowerShell and run

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe app.py
```

Use the same interpreter for the command-line examples below. `python` assumes that environment is active. You can also call `./.venv/Scripts/python.exe` directly in PowerShell.

## Run an example in the desktop application

1. Launch `start_karstweave.bat`, then select **Load configuration** and choose a JSON file from `examples/`.
2. Select **Validate configuration**, then **Generate**. To compare the Case II reaction settings, load and run each of its two configuration files separately.
3. Open **Results** to review the run log and 3D preview. Select a realization and click **Open interactive 3D view** to explore its network in a browser. Desktop runs are saved to `runs/`.

## Reproduce the manuscript cases

From the project root, run

```text
python engine.py --version
python scripts/reproduce_cases.py --output runs/paper
```

The reproduction script runs the cases and checks the output files and numerical results against [`examples/benchmarks.json`](examples/benchmarks.json). Supply a new output directory for each run. Use `--case 1`, `--case 2` or `--case 3` to select a case, or repeat the flag to select several. Case 2 runs both reaction settings and checks the extraction threshold comparison in Figure 3 using the same final flow field.

| Manuscript | Input in `examples/` | Realizations and expected results |
| --- | --- | --- |
| §3.1 Case I | `case_01_config.json` | Six seeds, 2026111203–2026111208. Each network connects one inlet to one outlet and has 8–9 centerline edges. |
| §3.2 Case II, normal reaction | `case_02_active.json` | 92 centerline edges, 4 independent cycles and about 46.7% of total recharge discharged at outlet O1. |
| §3.2 Case II, near-zero reaction | `case_02_near_zero_reaction.json` | 65 centerline edges, 2 independent cycles and about 71.3% of total recharge discharged at outlet O1. |
| §3.3 Case III, Port del Comte | `case_03_port_del_comte.json` | Nine seeds, 2026111601–2026111609. The first realization has 52 centerline edges. All nine have 39–73 edges and one connected component each. |

To run an individual configuration without the benchmark comparison, use the same command-line entry described in the paper.

```text
python engine.py --config examples/case_01_config.json --output runs/case_01
```

The first Port del Comte realization is the representative network discussed in §3.3. The case configuration combines that realization and the eight additional seeds into one batch. The input grid and unit parameters are shared across the nine realizations.

## Inputs and outputs

`config/default.json` is loaded on desktop startup and provides the five-inlet, three-outlet example. Each case JSON records the domain in metres, boundary locations, random seed, and geology, hydraulic, reaction and centerline extraction settings. `app.py` and `engine.py` use the same calculation functions. `visualization.py` produces the preview and exports.

A completed run includes `project.json`. Each `realization_###/` directory contains the input `parameters.json`, `summary.json`, the numerical arrays in `network.npz`, `centerline_edges.csv`, `network_3d.png`, and `interactive_3d.html`. The HTML includes its visualization library so it can be opened locally. Use the NPZ arrays and summaries for numerical analysis and the CSV for importing centerline coordinates into other software.

Case III uses the bundled 100 m lithology grid. The ICGC source data, attribution, coordinate system, grid conversion and reuse terms are documented in [`data/README.md`](data/README.md). To regenerate this grid from the supplied source files or use the desktop's VTK converter, install the optional dependencies.

```text
python -m pip install -r requirements-vtk.txt
```

Geological inputs supported by the engine are analytic bedding and joint planes, a correlated random field, and a regular lithology grid. The Port del Comte example uses conceptual inlet and outlet locations and illustrative relative material parameters. Its centerlines describe simulated pathways for those inputs.

## Citation and archival

Use [`CITATION.cff`](CITATION.cff) for the software citation. The Port del Comte source data and derived grid have separate attribution with the data files. For a manuscript citation, identify the deposited software version and link to the public repository or its archived release.

## Licensing

KarstWeave software is licensed under the [MIT License](LICENSE). The Port del Comte source data and derived grid are available under CC BY 4.0, as documented in [`data/README.md`](data/README.md).
