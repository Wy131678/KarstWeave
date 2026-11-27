"""Run the paper cases with the desktop application's engine."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
RUN_FILES = (
    "parameters.json",
    "summary.json",
    "network.npz",
    "centerline_edges.csv",
    "network_3d.png",
    "interactive_3d.html",
)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def require_equal(actual, expected, label):
    if actual != expected:
        raise RuntimeError(f"{label}: expected {expected}, got {actual}")


def require_close(actual, expected, tolerance, label):
    if not math.isclose(actual, expected, rel_tol=0.0, abs_tol=tolerance):
        raise RuntimeError(
            f"{label}: expected {expected} within {tolerance}, got {actual}"
        )


def check_representative(summary, network, expected, label):
    # The first Port del Comte realization is the example shown in the paper.
    filtered = summary["geology_volume"]["filtered_candidate_edges"]
    require_equal(
        summary["candidate_edges"] + filtered,
        expected["unfiltered_candidate_edges"],
        f"{label} unfiltered candidate edges",
    )
    require_equal(
        summary["selected_edge_unit_counts"],
        expected["selected_edge_unit_counts"],
        f"{label} selected edges by geological unit",
    )
    for field in ("initial_volume_m3", "final_volume_m3"):
        require_close(summary[field], expected[field], 0.005, f"{label} {field}")
    indices = network["selected_edges"]
    for stage, median in zip(("initial", "final"), expected["selected_radius_median_mm"]):
        actual = float(np.median(network[f"{stage}_radius_m"][indices])) * 1000
        require_close(actual, median, 0.005, f"{label} {stage} median radius (mm)")


def check_extraction_thresholds(network, config, summary, expected, label):
    from engine import extract

    graph = {
        "xyz": network["xyz"],
        "pair": network["edge_nodes"],
        "chord": network["chord_length_m"],
        "inlets": network["inlet_nodes"],
        "outlets": network["outlet_nodes"],
    }
    shares = np.asarray(summary["final_shares"])
    options = config["extraction"].copy()
    for row in expected:
        options["minimum_outlet_share"] = row["threshold"]
        _, routes, topology = extract(graph, network["head_m"], network["flow_m3_s"], shares, options)
        context = f"{label} threshold {row['threshold']:.2f}"
        require_equal(len(routes), row["significant_routes"], f"{context} significant routes")
        require_equal(topology["edges"], row["edges"], f"{context} centerline edges")
        require_equal(topology["cycles"], row["cycles"], f"{context} independent cycles")


def check_case(output, expected, version):
    project = read_json(output / "project.json")
    edge_counts = expected["centerline_edges"]
    run_names = [f"realization_{i:03d}" for i in range(1, len(edge_counts) + 1)]
    require_equal(project["runs"], run_names, f"{output.name} project index")
    require_equal(project["realizations"], len(run_names), f"{output.name} run count")
    require_equal(project["software_version"], version, f"{output.name} version")
    lengths = []
    for i, run_name in enumerate(run_names):
        run_dir = output / run_name
        label = f"{output.name}/{run_name}"
        for file in RUN_FILES:
            path = run_dir / file
            if not path.is_file() or path.stat().st_size == 0:
                raise RuntimeError(f"{label}: missing or empty {file}")

        summary = read_json(run_dir / "summary.json")
        require_equal(summary["software_version"], version, f"{label} version")
        require_equal(summary["seed"], expected["first_seed"] + i, f"{label} seed")
        require_equal(summary["steps"], expected["steps"], f"{label} steps")
        require_equal(
            summary["candidate_edges"], expected["candidate_edges"][i],
            f"{label} candidate edges",
        )
        topology = summary["selected_network"]
        require_equal(topology["edges"], edge_counts[i], f"{label} centerline edges")
        require_equal(topology["components"], 1, f"{label} connected components")
        require_equal(topology["cycles"], expected["cycles"], f"{label} independent cycles")
        for field in ("initial_tree_edges", "final_tree_edges", "accepted_route_updates"):
            if field in expected:
                require_equal(summary[field], expected[field], f"{label} {field}")
        if "significant_routes" in expected:
            require_equal(
                len(summary["significant_routes"]), expected["significant_routes"],
                f"{label} significant routes",
            )

        recharge = expected["recharge_m3_s"]
        flux = summary["outlet_flux_m3_s"]
        fractions = expected["outlet_fractions"]
        require_close(summary["total_recharge_m3_s"], recharge, 1e-12, f"{label} recharge")
        require_close(sum(flux), recharge, 1e-12, f"{label} total outlet flow")
        require_equal(len(flux), len(fractions), f"{label} number of outlets")
        for outlet, (value, fraction) in enumerate(zip(flux, fractions), start=1):
            # Allow for rounding to three decimal places in the paper.
            require_close(value / recharge, fraction, 0.0005, f"{label} outlet {outlet} fraction")

        with np.load(run_dir / "network.npz", allow_pickle=False) as network:
            indices = network["selected_edges"]
            require_equal(len(indices), edge_counts[i], f"{label} stored centerline edges")
            lengths.append(float(np.sum(network["chord_length_m"][indices])))
            if i == 0 and "representative" in expected:
                check_representative(summary, network, expected["representative"], label)
            if "extraction_thresholds" in expected:
                config = read_json(run_dir / "parameters.json")
                check_extraction_thresholds(
                    network, config, summary, expected["extraction_thresholds"], label
                )

    if "centerline_length_range_m" in expected:
        for actual, reference in zip((min(lengths), max(lengths)), expected["centerline_length_range_m"]):
            require_close(actual, reference, 0.005, f"{output.name} centerline length bound (m)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case", action="append", choices=("1", "2", "3"),
        help="Run one paper case. Repeat this option for multiple cases. Default: all cases.",
    )
    parser.add_argument("--output", required=True, type=Path, help="New or empty output directory.")
    args = parser.parse_args()
    output = args.output.expanduser().resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error(f"output must be a new or empty directory: {output}")
    output.mkdir(parents=True, exist_ok=True)

    sys.path.insert(0, str(ROOT))
    from engine import SOFTWARE_VERSION, run_project

    chosen = set(args.case or ("1", "2", "3"))
    for name, expected in read_json(EXAMPLES / "benchmarks.json").items():
        if expected["case"] in chosen:
            case_dir = output / name
            case_dir.mkdir()
            config = read_json(EXAMPLES / f"{name}.json")
            print(f"Running {name} (KarstWeave {SOFTWARE_VERSION})", flush=True)
            run_project(config, case_dir, lambda progress: print(progress, flush=True))
            check_case(case_dir, expected, SOFTWARE_VERSION)
            print(f"Verified {name}: {expected['centerline_edges']} centerline edges", flush=True)


if __name__ == "__main__":
    main()
