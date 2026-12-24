#!/usr/bin/env python
"""Split a directory of individual-specific BEDs into one BED per chromosome.

Pipeline step 5a (``trim_bed_dir``). Each input BED is read once; every row is
routed to the pipeline chromosome its column 1 names, using the same aliases as
step 1 (``hapmap_low_rec_mask._resolve_chrom``). Each output row carries its
sample IDs explicitly in column 4 (the input filename stem when the input has no
column 4), so the per-chromosome files can be passed straight to
``trim_samples.py --remove`` and each step-5 job reads only its own chromosome.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from argtest_common import iter_remove_bed_rows
from hapmap_low_rec_mask import _resolve_chrom


def bed_dir_files(bed_dir):
    """The ``*.bed`` files of a per-individual BED directory, sorted.

    Hidden files (e.g. macOS ``._x.bed`` resource forks) are skipped. Keep in
    step with the Snakefile's ``trim_bed_dir`` discovery, which lists the same
    files as this step's inputs.
    """
    d = Path(bed_dir)
    if not d.is_dir():
        raise FileNotFoundError(f"BED directory not found: {d}")
    return sorted(
        p for p in d.glob("*.bed") if p.is_file() and not p.name.startswith(".")
    )


def _fmt_pos(x: float) -> str:
    # Integers stay integers (no "1e+08" precision loss); others round-trip.
    return str(int(x)) if float(x).is_integer() else repr(float(x))


def split_beds(paths, chroms, out_dir):
    """Route the rows of ``paths`` into ``out_dir/<chrom>.bed`` per pipeline chrom.

    Reads one input file at a time (memory is bounded by the largest file) and
    appends its rows to the per-chromosome outputs, which are truncated first so
    every chromosome gets a file, empty if no rows fall on it.

    Returns ``(rows_per_chrom, unmatched_bed_chroms)``. Raises ValueError if a
    file holds two spellings of one chromosome (from ``_resolve_chrom``).
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for chrom in chroms:
        (out_dir / f"{chrom}.bed").write_text("")

    rows_per_chrom = {chrom: 0 for chrom in chroms}
    all_bed_chroms = set()
    matched_bed_chroms = set()
    for path in paths:
        rows = list(iter_remove_bed_rows(path))
        file_chroms = {r[0] for r in rows}
        all_bed_chroms |= file_chroms
        # BED chrom name -> pipeline chromosome(s) it stands for in this file.
        targets = {}
        for chrom in chroms:
            key = _resolve_chrom(chrom, file_chroms, source=path)
            if key is not None:
                targets.setdefault(key, []).append(chrom)
        matched_bed_chroms |= set(targets)
        lines_by_chrom = {}
        for bed_chrom, start, end, names in rows:
            for chrom in targets.get(bed_chrom, ()):
                lines_by_chrom.setdefault(chrom, []).append(
                    f"{chrom}\t{_fmt_pos(start)}\t{_fmt_pos(end)}\t{','.join(names)}\n"
                )
        for chrom, lines in lines_by_chrom.items():
            with open(out_dir / f"{chrom}.bed", "a") as fh:
                fh.writelines(lines)
            rows_per_chrom[chrom] += len(lines)
    return rows_per_chrom, sorted(all_bed_chroms - matched_bed_chroms)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--bed-dir", required=True, type=Path,
                   help="Directory of individual-specific BED files (*.bed).")
    p.add_argument("--chroms", required=True, nargs="+",
                   help="Pipeline chromosome names; one <chrom>.bed is written per name.")
    p.add_argument("--out-dir", required=True, type=Path,
                   help="Output directory for the per-chromosome BEDs.")
    p.add_argument("--log", type=Path, default=None, help="Optional summary log path.")
    return p.parse_args()


def main():
    args = parse_args()
    paths = bed_dir_files(args.bed_dir)
    if not paths:
        raise SystemExit(f"ERROR: no *.bed files in {args.bed_dir}")
    try:
        rows_per_chrom, unmatched = split_beds(paths, args.chroms, args.out_dir)
    except ValueError as exc:
        raise SystemExit(f"ERROR: {exc}")

    total = sum(rows_per_chrom.values())
    if total == 0 and unmatched:
        raise SystemExit(
            f"ERROR: trim_bed_dir {args.bed_dir}: no BED chromosome matches a "
            f"pipeline chromosome.\n  pipeline chromosomes: {', '.join(args.chroms)}\n"
            f"  BED chromosomes: {', '.join(unmatched[:20])}"
        )
    if unmatched:
        shown = ", ".join(unmatched[:20]) + (", ..." if len(unmatched) > 20 else "")
        print(
            f"WARNING: trim_bed_dir rows on chromosome(s) not in this run are "
            f"ignored: {shown}",
            file=sys.stderr,
        )

    lines = [
        f"bed_dir={args.bed_dir}",
        f"files={len(paths)}",
        f"rows_written={total}",
        f"unmatched_bed_chroms={','.join(unmatched)}",
    ] + [f"rows\t{chrom}\t{n}" for chrom, n in rows_per_chrom.items()]
    print("\n".join(lines[:3]))
    if args.log:
        args.log.parent.mkdir(parents=True, exist_ok=True)
        args.log.write_text("# split_individual_beds summary\n" + "\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
