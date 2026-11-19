#!/usr/bin/env python
"""Generate pair-coalescence and Ne plots from tree-sequence replicates.

Pair-coalescence quantiles, counts, and rates use tskit's native
partial-missing-data normalization, which conditions each result on the
pair-spans actually at risk of coalescence. Intervals where a sample is
isolated and has no MRCA with another sample therefore do not inflate the
survival denominator or bias Ne upward.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import warnings

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
os.environ.setdefault("XDG_CACHE_HOME", "/tmp")

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import tskit

from argtest_common import load_ts

matplotlib.rcParams["figure.dpi"] = 300


def _partial_isolation_probe_ts():
    """Eight equal-span trees in which only one of six sample pairs ever coalesces."""
    tables = tskit.TableCollection(sequence_length=8)
    pop = tables.populations.add_row()
    samples = [
        tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0, population=pop)
        for _ in range(4)
    ]
    for j in range(8):
        ancestor = tables.nodes.add_row(time=j + 1, population=pop)
        for sample in samples[:2]:
            tables.edges.add_row(j, j + 1, ancestor, sample)
    tables.sort()
    tables.build_index()
    return tables.tree_sequence()


def require_pinned_tskit():
    """Fail early when the declared partial-missing-data fork is not active.

    Checks the behaviour rather than the version string: stock tskit yields NaN
    pair-coalescence quantiles when some sample pairs never coalesce, whereas the
    pinned nspope fork conditions on connected pairs and returns finite values.
    A version marker such as ``".dev" in tskit.__version__`` proves neither fork
    identity nor the required semantics. The probe runs on an eight-edge table,
    so it costs microseconds.
    """
    required = ("pair_coalescence_rates", "pair_coalescence_quantiles")
    missing = [name for name in required if not hasattr(tskit.TreeSequence, name)]
    if missing:
        raise RuntimeError(
            "coalescence plotting requires the pinned tskit fork from "
            f"environment.yml; installed tskit {tskit.__version__} is missing: "
            + ", ".join(missing)
        )
    quantiles = _partial_isolation_probe_ts().pair_coalescence_quantiles(
        np.linspace(0, 1, 5)
    )
    if not np.all(np.isfinite(quantiles)):
        raise RuntimeError(
            "coalescence plotting requires the pinned tskit fork from "
            f"environment.yml (nspope/tskit); installed tskit {tskit.__version__} "
            "returns non-finite pair-coalescence quantiles when some sample pairs "
            "never coalesce, so partial-missing-data normalization is unavailable. "
            "Recreate the environment: conda env remove -n argtest && "
            "conda env create -f environment.yml"
        )


def parse_args():
    p = argparse.ArgumentParser(
        description=(
            "Generate pair coalescence and Ne plots from a set of tree "
            "sequence replicates. Native tskit partial-missing-data "
            "normalization prevents isolated-sample regions (e.g. from "
            "trim_samples.py) from biasing the survival denominator."
        ),
    )
    p.add_argument(
        "--ts-dir",
        required=True,
        type=Path,
        help="Directory containing tree sequence files (.tsz, .ts, .trees).",
    )
    p.add_argument(
        "--pattern",
        default="*.tsz",
        help="Glob pattern for input trees (default: *.tsz).",
    )
    p.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/coalescence_ne_plots"),
        help="Output directory for plots (default: results/coalescence_ne_plots).",
    )
    p.add_argument(
        "--time-bins-file",
        type=Path,
        default=None,
        help=(
            "File of explicit time-bin edges (one per line) defining the "
            "coalescence time grid. Mutually exclusive with --num-quantiles "
            "and --num-bins."
        ),
    )
    p.add_argument(
        "--num-quantiles",
        type=int,
        default=None,
        help=(
            "Choose this many equal-coalescence-event bins automatically. "
            "Edges are derived from conditional connected-pair coalescence "
            "quantiles on each post-burnin replicate (quantiles 0, 1/N, ..., "
            "1) and averaged across replicates. This conditions out pair-spans "
            "that cannot coalesce because samples are locally isolated. Zero "
            "and inf are then padded on so tskit's rate calculation accepts "
            "the grid. The two padded intervals are dropped from plotting, "
            "leaving N plotted bins each holding ~1/N of connected-pair "
            "coalescence mass. Mutually exclusive with --time-bins-file and "
            "--num-bins."
        ),
    )
    p.add_argument(
        "--num-bins",
        type=int,
        default=None,
        help=(
            "Choose this many bins spaced uniformly on a log scale across the "
            "coalescence-time range of the tree sequences. The range runs from "
            "the youngest to the oldest node time observed across the "
            "post-burnin replicates; N+1 log-spaced edges are laid over it, then "
            "0 and inf are padded on so tskit's rate calc accepts the grid. The "
            "two padded intervals are dropped from plotting, leaving N plotted "
            "bins of equal width in log-time. Mutually exclusive with "
            "--time-bins-file and --num-quantiles."
        ),
    )
    p.add_argument(
        "--burnin-frac",
        type=float,
        default=0.5,
        help=(
            "Fraction of initial MCMC trees to discard as burn-in when "
            "computing posterior medians (default: 0.5)."
        ),
    )
    p.add_argument(
        "--tail-cutoff",
        type=float,
        default=1e-12,
        help=(
            "Minimum probability-mass threshold for pair-coalescence tail "
            "trimming (default: 1e-12)."
        ),
    )
    p.add_argument(
        "--log-rates",
        action="store_true",
        help="Use log y-axis for pair-coalescence-rates and Ne plots.",
    )
    p.add_argument(
        "--year",
        type=float,
        default=None,
        help="Optional x-position for a red dashed vertical marker on the Ne plot.",
    )
    p.add_argument(
        "--demes-out",
        type=Path,
        default=None,
        help=(
            "Output path for the inferred piecewise-constant demographic model "
            "in Demes YAML format. Default: <out-dir>/<prefix>demography.yaml"
        ),
    )
    p.add_argument(
        "--sim",
        type=int,
        default=0,
        help=(
            "Number of coalescent simulations to run under a Demes model built from "
            "the inferred Ne trajectory, each of --sim-length bp "
            "(default: 0 = no simulations)."
        ),
    )
    p.add_argument(
        "--mu",
        type=float,
        default=None,
        help=(
            "Mutation rate for optional simulations. Recombination rate is set equal to this "
            "value. Required when --sim > 0."
        ),
    )
    p.add_argument(
        "--sim-outfile",
        type=Path,
        default=None,
        help=(
            "Output TSV path for simulated --sim-window-size window statistics. "
            "Default: <out-dir>/<prefix>sim-window-stats.tsv"
        ),
    )
    p.add_argument(
        "--sim-sfs-outfile",
        type=Path,
        default=None,
        help=(
            "Output TSV path for simulated site frequency spectra across simulations. "
            "Default: <out-dir>/<prefix>sim-sfs.tsv"
        ),
    )
    p.add_argument(
        "--sim-length",
        type=float,
        default=1_000_000.0,
        help="Sequence length (bp) for each optional simulation (default: 1000000).",
    )
    p.add_argument(
        "--sim-window-size",
        type=float,
        default=50_000.0,
        help="Window size (bp) for simulated diversity/Tajima's D TSV (default: 50000).",
    )
    p.add_argument(
        "--prefix",
        default="",
        help="Optional prefix prepended to output filenames (default: none).",
    )
    return p.parse_args()


def find_tree_files(ts_dir: Path, pattern: str) -> list[Path]:
    files = [
        p
        for p in ts_dir.glob(pattern)
        if p.is_file() and p.suffix in {".tsz", ".ts", ".trees"}
    ]
    files.sort(
        key=lambda p: [
            int(part) if part.isdigit() else part.casefold()
            for part in re.split(r"(\d+)", str(p.relative_to(ts_dir)))
        ]
    )
    if not files:
        raise RuntimeError(f"No tree files found in {ts_dir} matching pattern '{pattern}'.")
    return files


def load_time_windows(path: Path) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(f"Time bins file not found: {path}")
    text = path.read_text().replace(",", " ")
    vals = [float(x) for x in text.split() if x.strip()]
    if len(vals) < 2:
        raise ValueError("Time bins file must contain at least two bin edges.")
    windows = np.array(vals, dtype=float)
    if not np.all(np.diff(windows) > 0):
        raise ValueError("Time bins must be strictly increasing.")
    if windows[0] > 0:
        windows = np.append([0.0], windows)
    if not np.isinf(windows[-1]):
        windows = np.append(windows, np.inf)
    return windows


def compute_quantile_time_windows(
    ts_files: list[Path],
    post_burnin_indices: np.ndarray,
    num_quantiles: int,
) -> np.ndarray:
    """Build N+1 equal-connected-event bin edges averaged across replicates."""
    if num_quantiles < 2:
        raise ValueError("--num-quantiles must be >= 2.")
    if len(post_burnin_indices) == 0:
        raise RuntimeError("No post-burnin replicates available for --num-quantiles.")
    quantiles = np.linspace(0.0, 1.0, num_quantiles + 1)
    edge_arrays = []
    for idx in post_burnin_indices:
        ts = load_ts(ts_files[idx])
        edges = np.asarray(
            ts.pair_coalescence_quantiles(quantiles=quantiles),
            dtype=float,
        )
        edge_arrays.append(edges)
    mean_edges = np.mean(np.stack(edge_arrays, axis=0), axis=0)
    if not np.all(np.diff(mean_edges) > 0):
        # The conditional CDF is a step function with one weighted atom per
        # coalescence node. If one atom spans multiple requested probabilities,
        # adjacent quantiles have the same time and cannot define positive-width
        # bins. Nonfinite values here indicate an unexpected inversion failure,
        # since locally unconnected pair mass has already been conditioned out.
        undefined = [
            f"{q:.0%}" for q, e in zip(quantiles, mean_edges) if not np.isfinite(e)
        ]
        detail = (
            f" ({len(undefined)} of {mean_edges.size} quantile edges were "
            f"undefined, at quantiles {', '.join(undefined)})"
            if undefined
            else " (adjacent quantile edges are tied — a single node holds more "
            "than one full bin's worth of pair-coalescence mass)"
        )
        raise RuntimeError(
            "The conditional connected-pair coalescence CDF cannot define "
            f"{num_quantiles} positive-width equal-mass time bins"
            + detail
            + ". Re-run with fixed edges via --time-bins-file, with uniform "
            "log-spaced bins via --num-bins, or reduce --num-quantiles."
        )
    if mean_edges[0] <= 0:
        raise RuntimeError(
            "Averaged minimum coalescence-time edge is non-positive; cannot "
            "log-plot. Reduce --num-quantiles or supply fixed edges via "
            "--time-bins-file."
        )
    # Pad with 0 (tskit requires the grid to start at sample time) and inf
    # (tskit requires the rates grid to end at infinity). The two padded
    # intervals are empty in expectation and dropped by plottable_interval_mask.
    return np.concatenate(([0.0], mean_edges, [np.inf]))


def compute_logspaced_time_windows(
    ts_files: list[Path],
    post_burnin_indices: np.ndarray,
    num_bins: int,
) -> np.ndarray:
    """Build N uniform log-spaced bins across the coalescence-time range.

    The range is the youngest to oldest (non-sample) node time observed across
    the post-burnin replicates; N+1 log-spaced edges span it, and 0 / inf are
    padded on so tskit's rate calc accepts the grid. The two padded intervals
    are dropped by plottable_interval_mask, leaving N plotted bins."""
    if num_bins < 2:
        raise ValueError("--num-bins must be >= 2.")
    if len(post_burnin_indices) == 0:
        raise RuntimeError("No post-burnin replicates available for --num-bins.")
    lo = np.inf
    hi = 0.0
    for idx in post_burnin_indices:
        ts = load_ts(ts_files[idx])
        times = np.asarray(ts.tables.nodes.time, dtype=float)
        positive = times[times > 0]
        if positive.size:
            lo = min(lo, float(positive.min()))
            hi = max(hi, float(positive.max()))
    if not np.isfinite(lo) or hi <= lo:
        raise RuntimeError(
            "Could not determine a positive coalescence-time range for "
            "--num-bins (need at least two distinct positive node times across "
            "the post-burnin replicates). Supply fixed edges via "
            "--time-bins-file instead."
        )
    edges = np.logspace(np.log10(lo), np.log10(hi), num_bins + 1)
    return np.concatenate(([0.0], edges, [np.inf]))


def plottable_interval_mask(time_windows: np.ndarray) -> np.ndarray:
    left = time_windows[:-1]
    right = time_windows[1:]
    return np.logical_and(np.isfinite(right), left > 0)


def finite_interval_mask(time_windows: np.ndarray) -> np.ndarray:
    return np.isfinite(time_windows[1:])


def compute_pair_coal(ts, time_windows: np.ndarray, tail_cutoff: float):
    # The pinned tskit build normalizes over locally non-missing pair-spans.
    pdf = np.asarray(
        ts.pair_coalescence_counts(
            time_windows=time_windows,
            pair_normalise=True,
        ),
        dtype=float,
    )
    rates = np.asarray(
        ts.pair_coalescence_rates(time_windows=time_windows),
        dtype=float,
    )
    survival = np.append(1.0, 1.0 - np.cumsum(pdf))
    rates[survival[:-1] <= tail_cutoff] = np.nan
    return pdf, rates


def safe_nanmedian(a: np.ndarray, axis=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmedian(a, axis=axis)


def ne_from_rates(rates: np.ndarray) -> np.ndarray:
    """Ne = 1 / (2 * rate) elementwise; NaN where the rate is non-finite or <= 0."""
    rates = np.asarray(rates, dtype=float)
    ne = np.full_like(rates, np.nan, dtype=float)
    valid = np.isfinite(rates) & (rates > 0)
    ne[valid] = 1.0 / (2.0 * rates[valid])
    return ne


def plot_postburn_replicates(ax, edges, values, postburn_indices, **kwargs):
    """Draw only replicate trajectories that contribute to the median.

    ``edges`` has one more entry than each value row: value ``i`` is drawn
    over the window ``[edges[i], edges[i + 1])``.
    """
    for val in values[postburn_indices]:
        ax.stairs(val, edges, **kwargs)


def plot_window_edges(time_windows: np.ndarray, keep_mask: np.ndarray) -> np.ndarray:
    """Return the left edges of the kept windows plus the last right edge.

    Kept windows must be contiguous so each value can be drawn between its
    true bounds with ``ax.stairs``. (Drawing ``ax.step`` at left edges with
    the default ``where="pre"`` shifts every value one window into the past;
    cf. nspope/singer-snakemake#28.)
    """
    lefts = time_windows[:-1][keep_mask]
    rights = time_windows[1:][keep_mask]
    if lefts.size == 0:
        raise ValueError("No plottable time windows.")
    if not np.array_equal(lefts[1:], rights[:-1]):
        raise ValueError("Plottable time windows are not contiguous.")
    return np.append(lefts, rights[-1])


def write_coalescence_estimates(
    out_path: Path,
    ts_files: list[Path],
    postburn_indices: np.ndarray,
    time_windows: np.ndarray,
    keep_mask: np.ndarray,
    pdf_mass: np.ndarray,
    pdf_density: np.ndarray,
    rates: np.ndarray,
    ne: np.ndarray,
    median_pdf_mass: np.ndarray,
    median_pdf_density: np.ndarray,
    median_rates: np.ndarray,
    median_ne: np.ndarray,
) -> Path:
    """Save plotted post-burnin trajectories and their posterior medians."""
    left = time_windows[:-1][keep_mask]
    right = time_windows[1:][keep_mask]
    header = [
        "series",
        "replicate_index",
        "tree_file",
        "bin_index",
        "time_left",
        "time_right",
        "pair_coalescence_mass",
        "pair_coalescence_log_density",
        "pair_coalescence_rate",
        "effective_population_size",
    ]
    lines = ["\t".join(header)]

    def add_series(
        series,
        replicate_index,
        tree_file,
        mass_values,
        density_values,
        rate_values,
        ne_values,
    ):
        for j in range(left.size):
            row = [
                series,
                str(replicate_index),
                str(tree_file),
                str(j),
                f"{left[j]:.10g}",
                f"{right[j]:.10g}",
                f"{mass_values[j]:.10g}",
                f"{density_values[j]:.10g}",
                f"{rate_values[j]:.10g}",
                f"{ne_values[j]:.10g}",
            ]
            lines.append("\t".join(row))

    for i in postburn_indices:
        add_series(
            "replicate",
            int(i),
            ts_files[i],
            pdf_mass[i],
            pdf_density[i],
            rates[i],
            ne[i],
        )
    add_series(
        "posterior_median",
        "",
        "",
        median_pdf_mass,
        median_pdf_density,
        median_rates,
        median_ne,
    )
    out_path.write_text("\n".join(lines) + "\n")
    return out_path


def fill_ne_trajectory(ne: np.ndarray) -> np.ndarray:
    """
    Replace invalid Ne values with nearest-neighbor interpolation on interval index.
    """
    out = np.array(ne, dtype=float)
    valid = np.isfinite(out) & (out > 0)
    if not np.any(valid):
        raise RuntimeError("No valid Ne intervals available to build simulation model.")
    idx = np.arange(out.size)
    out[~valid] = np.interp(idx[~valid], idx[valid], out[valid])
    return out


def build_demes_graph_from_ne(time_windows: np.ndarray, ne_finite: np.ndarray):
    import demes

    finite_mask = finite_interval_mask(time_windows)
    lefts = time_windows[:-1][finite_mask]
    rights = time_windows[1:][finite_mask]
    if len(lefts) != len(ne_finite):
        raise RuntimeError("Ne trajectory length does not match finite time intervals.")
    # Demes epochs are listed oldest -> youngest, each with end_time and constant size.
    epochs = []
    for left, _right, ne in reversed(list(zip(lefts, rights, ne_finite))):
        epochs.append(
            {
                "end_time": float(left),
                "start_size": float(ne),
                "end_size": float(ne),
                "size_function": "constant",
            }
        )
    builder = demes.Builder(time_units="generations")
    builder.add_deme("pop", epochs=epochs)
    return builder.resolve()


def write_demes_graph(graph, out_path: Path) -> Path:
    """Write a resolved demographic model in Demes YAML format."""
    import demes

    out_path.parent.mkdir(parents=True, exist_ok=True)
    demes.dump(graph, str(out_path))
    return out_path


def simulate_window_stats_from_ne(
    graph,
    n_samples: int,
    n_sims: int,
    mu: float,
    out_path: Path,
    sfs_out_path: Path,
    sequence_length: float = 1_000_000.0,
    window_size: float = 50_000.0,
):
    import msprime

    demography = msprime.Demography.from_demes(graph)
    windows = np.arange(0, sequence_length + window_size, window_size, dtype=float)
    if windows[-1] > sequence_length:
        windows[-1] = sequence_length

    lines = ["sim\twindow_index\tstart\tend\tdiversity\ttajima_d"]
    sfs_lines = ["sim\tmode\tbin\tvalue"]
    for sim_idx in range(n_sims):
        seed_base = 10_000 + sim_idx * 2
        ts = msprime.sim_ancestry(
            samples={"pop": int(n_samples)},
            demography=demography,
            sequence_length=sequence_length,
            recombination_rate=mu,
            random_seed=seed_base,
        )
        mts = msprime.sim_mutations(ts, rate=mu, random_seed=seed_base + 1, keep=False)
        pi = mts.diversity(mode="site", windows=windows)
        td = mts.Tajimas_D(mode="site", windows=windows)
        afs_pol = mts.allele_frequency_spectrum(mode="site", polarised=True)
        afs_fold = mts.allele_frequency_spectrum(mode="site", polarised=False)
        for w in range(len(windows) - 1):
            lines.append(
                "\t".join(
                    [
                        str(sim_idx),
                        str(w),
                        str(int(windows[w])),
                        str(int(windows[w + 1])),
                        f"{float(pi[w]):.10g}",
                        f"{float(td[w]):.10g}",
                    ]
                )
            )
        for i, val in enumerate(afs_pol):
            sfs_lines.append(f"{sim_idx}\tpolarised\t{i}\t{float(val):.10g}")
        for i, val in enumerate(afs_fold):
            sfs_lines.append(f"{sim_idx}\tfolded\t{i}\t{float(val):.10g}")
    out_path.write_text("\n".join(lines) + "\n")
    sfs_out_path.write_text("\n".join(sfs_lines) + "\n")
    return out_path, sfs_out_path


def main():
    # parse_args() first so --help and CLI errors work without the pinned fork.
    args = parse_args()
    require_pinned_tskit()
    if args.sim < 0:
        raise ValueError("--sim must be >= 0")
    if args.sim > 0 and (args.mu is None or args.mu <= 0):
        raise ValueError("--mu must be > 0 when --sim > 0")
    if args.sim_length <= 0:
        raise ValueError("--sim-length must be > 0")
    if args.sim_window_size <= 0:
        raise ValueError("--sim-window-size must be > 0")
    grid_opts = [
        args.time_bins_file is not None,
        args.num_quantiles is not None,
        args.num_bins is not None,
    ]
    if sum(grid_opts) != 1:
        raise ValueError(
            "Provide exactly one of --time-bins-file, --num-quantiles, or "
            "--num-bins."
        )
    if args.num_quantiles is not None and args.num_quantiles < 2:
        raise ValueError("--num-quantiles must be >= 2.")
    if args.num_bins is not None and args.num_bins < 2:
        raise ValueError("--num-bins must be >= 2.")
    ts_files = find_tree_files(args.ts_dir, args.pattern)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    burnin = int(np.floor(len(ts_files) * args.burnin_frac))
    keep_idx = np.arange(len(ts_files))
    keep_post = keep_idx[burnin:] if burnin < len(ts_files) else keep_idx[-1:]

    if args.time_bins_file is not None:
        time_windows = load_time_windows(args.time_bins_file)
    elif args.num_quantiles is not None:
        time_windows = compute_quantile_time_windows(
            ts_files, keep_post, args.num_quantiles
        )
    else:
        time_windows = compute_logspaced_time_windows(
            ts_files, keep_post, args.num_bins
        )
    finite_mask = finite_interval_mask(time_windows)
    keep_mask = plottable_interval_mask(time_windows)
    edges = plot_window_edges(time_windows, keep_mask)

    pdf_vals = []
    rate_vals = []
    rate_vals_finite_post = []
    n_samples = None
    seq_lengths = []
    for i, ts_path in enumerate(ts_files):
        ts = load_ts(ts_path)
        if n_samples is None:
            n_samples = ts.num_samples
        elif ts.num_samples != n_samples:
            raise RuntimeError(
                f"Sample count mismatch: {ts_path} has {ts.num_samples}, expected {n_samples}."
            )
        pdf, rates = compute_pair_coal(ts, time_windows, args.tail_cutoff)
        pdf_vals.append(pdf[keep_mask])
        rate_vals.append(rates[keep_mask])
        if i in keep_post:
            rate_vals_finite_post.append(rates[finite_mask])
        seq_lengths.append(float(ts.sequence_length))

    pdf_vals = np.stack(pdf_vals, axis=0)
    rate_vals = np.stack(rate_vals, axis=0)

    # Convert PMF to density on log scale: divide by log bin width so equal
    # area on the log x-axis equals equal probability.
    bin_widths = np.log(time_windows[1:][keep_mask] / time_windows[:-1][keep_mask])
    pdf_density = pdf_vals / bin_widths

    median_pdf_mass = safe_nanmedian(pdf_vals[keep_post], axis=0)
    median_pdf = safe_nanmedian(pdf_density[keep_post], axis=0)
    median_rates = safe_nanmedian(rate_vals[keep_post], axis=0)

    # baseline=None: draw only the steps. The default (baseline=0) closes each
    # curve with vertical lines down to y=0 at the outer edges, which on a log
    # y-axis run to the bottom of the plot.
    reps_kwargs = {"color": "gray", "alpha": 0.15, "baseline": None}
    median_kwargs = {"color": "black", "linewidth": 1.5, "baseline": None}

    fig, ax = plt.subplots(1, 1, figsize=(5, 4), constrained_layout=True)
    plot_postburn_replicates(
        ax, edges, pdf_density, keep_post, **reps_kwargs
    )
    ax.stairs(median_pdf, edges, **median_kwargs)
    ax.set_xlabel("Generations in past")
    ax.set_ylabel("Coalescence density (proportion / log-generation)")
    ax.set_xscale("log")
    pdf_path = args.out_dir / f"{args.prefix}pair-coalescence-pdf.png"
    fig.savefig(pdf_path)
    plt.close(fig)

    fig, ax = plt.subplots(1, 1, figsize=(5, 4), constrained_layout=True)
    plot_postburn_replicates(ax, edges, rate_vals, keep_post, **reps_kwargs)
    ax.stairs(median_rates, edges, **median_kwargs)
    ax.set_xlabel("Generations in past")
    ax.set_ylabel("Pair coalescence rate")
    ax.set_xscale("log")
    if args.log_rates:
        ax.set_yscale("log")
    rate_path = args.out_dir / f"{args.prefix}pair-coalescence-rates.png"
    fig.savefig(rate_path)
    plt.close(fig)

    ne_vals = ne_from_rates(rate_vals)
    median_ne = safe_nanmedian(ne_vals[keep_post], axis=0)
    fig, ax = plt.subplots(1, 1, figsize=(5, 4), constrained_layout=True)
    plot_postburn_replicates(ax, edges, ne_vals, keep_post, **reps_kwargs)
    ax.stairs(median_ne, edges, **median_kwargs)
    if args.year is not None:
        ax.axvline(args.year, color="red", linestyle="--", linewidth=1.2)
    ax.set_xlabel("Generations in past")
    ax.set_ylabel("Estimated Ne = 1 / (2 * coal. rate)")
    ax.set_xscale("log")
    if args.log_rates:
        ax.set_yscale("log")
    ne_path = args.out_dir / f"{args.prefix}effective-pop-size.png"
    fig.savefig(ne_path)
    plt.close(fig)

    estimates_path = write_coalescence_estimates(
        args.out_dir / f"{args.prefix}coalescence-ne-estimates.tsv",
        ts_files,
        keep_post,
        time_windows,
        keep_mask,
        pdf_vals,
        pdf_density,
        rate_vals,
        ne_vals,
        median_pdf_mass,
        median_pdf,
        median_rates,
        median_ne,
    )

    # Posterior median of Ne across post-burnin replicates, per time window,
    # matching the plotted median line and the TSV's posterior_median rows.
    # Up to even-count interpolation, equal to 1 / (2 * median rate).
    ne_finite = safe_nanmedian(
        ne_from_rates(np.stack(rate_vals_finite_post, axis=0)), axis=0
    )
    ne_finite = fill_ne_trajectory(ne_finite)
    demes_graph = build_demes_graph_from_ne(time_windows, ne_finite)
    demes_path = write_demes_graph(
        demes_graph,
        args.demes_out or (args.out_dir / f"{args.prefix}demography.yaml"),
    )

    sim_out_path = None
    sim_sfs_out_path = None
    if args.sim > 0:
        sim_out_path = args.sim_outfile or (args.out_dir / f"{args.prefix}sim-window-stats.tsv")
        sim_sfs_out_path = args.sim_sfs_outfile or (args.out_dir / f"{args.prefix}sim-sfs.tsv")
        simulate_window_stats_from_ne(
            demes_graph,
            n_samples=n_samples,
            n_sims=args.sim,
            mu=float(args.mu),
            out_path=sim_out_path,
            sfs_out_path=sim_sfs_out_path,
            sequence_length=float(args.sim_length),
            window_size=float(args.sim_window_size),
        )

    summary_path = args.out_dir / f"{args.prefix}summary.txt"
    summary_path.write_text(
        "\n".join(
            [
                f"ts_dir={args.ts_dir}",
                f"pattern={args.pattern}",
                f"n_files={len(ts_files)}",
                f"burnin_frac={args.burnin_frac}",
                f"burnin_index={burnin}",
                f"time_bins_file={args.time_bins_file}",
                f"num_quantiles={args.num_quantiles}",
                f"num_bins={args.num_bins}",
                f"time_windows={time_windows.tolist()}",
                f"year_marker={args.year}",
                f"tail_cutoff={args.tail_cutoff}",
                f"simulations={args.sim}",
                f"simulation_mu={args.mu}",
                f"simulation_length_bp={args.sim_length}",
                f"simulation_window_size_bp={args.sim_window_size}",
                f"n_samples={n_samples}",
                f"sequence_length_min={float(np.min(seq_lengths))}",
                f"sequence_length_max={float(np.max(seq_lengths))}",
                f"pair_coalescence_pdf_plot={pdf_path}",
                f"pair_coalescence_rates_plot={rate_path}",
                f"effective_pop_size_plot={ne_path}",
                f"coalescence_estimates_tsv={estimates_path}",
                f"demes_model={demes_path}",
                f"simulation_window_stats_tsv={sim_out_path}",
                f"simulation_sfs_tsv={sim_sfs_out_path}",
            ]
        )
        + "\n"
    )

    print(f"Wrote: {pdf_path}")
    print(f"Wrote: {rate_path}")
    print(f"Wrote: {ne_path}")
    print(f"Wrote: {estimates_path}")
    print(f"Wrote: {demes_path}")
    if sim_out_path is not None:
        print(f"Wrote: {sim_out_path}")
    if sim_sfs_out_path is not None:
        print(f"Wrote: {sim_sfs_out_path}")
    print(f"Wrote: {summary_path}")


if __name__ == "__main__":
    main()
