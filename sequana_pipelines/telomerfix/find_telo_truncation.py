#!/usr/bin/env python3
"""
Find telomere truncation points based on read coverage from temp.sorted.bam.

Strategy:
  temp.sorted.bed contains per-base coverage from reads that span both telomeric
  and non-telomeric regions (junction reads).  Coverage drops into the telomere
  and reaches 0 where the assembly contains excess sequence not supported by any
  read.

  For each chromosome the script identifies:
    Left truncation  : first position (5'→3') where the local coverage is
                       sustained above zero.
    Right truncation : last position (3'→5') where the local coverage is
                       sustained above zero.

  "Sustained" is controlled by --window and --min-cov:
    * A sliding window of --window bases is evaluated.
    * The window must have TOTAL coverage >= (--min-cov * --window).
    * Default: --window 50, --min-cov 1  →  the window must contain at least
      50 covered bases (i.e. at least one read spanning every base in the window
      on average), which tolerates small alignment gaps while still honouring
      every real read.
    * Setting --window 1 --min-cov 1 is equivalent to the original per-base
      approach (first/last position with coverage >= 1).

  The key property of MIN_COV=1 (or equivalently window-total=window):
    The truncation is placed at exactly the last base supported by any read.
    No reads will overhang the chromosome boundary, so no soft-clips appear at
    chromosome ends in IGV.

Outputs:
  keep.bed              BED3 of regions to retain in the assembly
  truncation_report.tsv per-chromosome summary table
"""

import argparse
import csv


def parse_telomark(csv_path):
    """
    Returns:
      telo     : chrom -> {lhs_end, rhs_start, length}  – chromosomes with telomeres
      passthru : chrom -> length                         – contigs kept unchanged
    """
    telo = {}
    passthru = {}
    with open(csv_path) as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            name = row["name"]
            length = int(float(row["length"]))
            telomere_status = row.get("telomere", "none")

            if telomere_status == "none":
                passthru[name] = length
                continue

            # Left telomere end position (5to3 LHS)
            lhs_pos = float(row["5to3_LHS_position"])
            lhs_len = int(float(row["5to3_LHS_length"]))
            lhs_end = int(lhs_pos) if lhs_pos > 0 else lhs_len

            # Right telomere start position (3to5 RHS, measured from 3' end)
            rhs_pos = float(row["3to5_RHS_position"])
            rhs_offset = int(float(row["3to5_RHS_offset"]))
            rhs_start = (length - int(rhs_pos) - rhs_offset) if rhs_pos > 0 else length

            telo[name] = {
                "lhs_end": lhs_end,
                "rhs_start": rhs_start,
                "length": length,
            }
    return telo, passthru


def find_truncation_points(telo, coverage_bed, min_cov=1, window=50):
    """
    Stream through coverage_bed (chrom  pos_1based  cov) collecting per-base
    coverage only for the telomere windows defined by `telo`.

    Truncation logic uses a sliding window of `window` bases:
      - Left:  first position P such that sum(cov[P:P+window]) >= min_cov * window
      - Right: last  position P such that sum(cov[P-window+1:P+1]) >= min_cov * window

    With window=1 this reduces to: first/last base with cov >= min_cov.

    Returns dict: chrom -> {new_start, new_end, orig_length, left_trimmed, right_trimmed}
    """
    # Initialise per-chromosome storage
    chrom_data = {}
    for chrom, info in telo.items():
        chrom_data[chrom] = {
            "left_cov": {},  # pos_1based -> cov  (left telomere window)
            "right_cov": {},  # pos_1based -> cov  (right telomere window)
            "lhs_end": info["lhs_end"],
            "rhs_start": info["rhs_start"],
            "length": info["length"],
        }

    print(f"Streaming {coverage_bed} ...", flush=True)
    total_lines = 0
    with open(coverage_bed) as fh:
        for line in fh:
            total_lines += 1
            if total_lines % 5_000_000 == 0:
                print(f"  {total_lines:,} lines ...", flush=True)
            parts = line.split()
            chrom = parts[0]
            if chrom not in chrom_data:
                continue
            pos = int(parts[1])  # 1-based
            cov = float(parts[2])
            info = chrom_data[chrom]

            if 1 <= pos <= info["lhs_end"]:
                info["left_cov"][pos] = cov
            elif pos > info["rhs_start"]:
                info["right_cov"][pos] = cov

    print(f"Done streaming. {total_lines:,} total lines.", flush=True)

    # Window-based truncation
    win_threshold = min_cov * window  # total coverage required in a window

    results = {}
    for chrom, info in chrom_data.items():
        unsupported = []  # telomeric ends where no window reaches the threshold

        length = info["length"]
        lhs_end = info["lhs_end"]
        rhs_start = info["rhs_start"]

        # ── Left truncation: scan 5'→3', find first window with total >= threshold ──
        left_cut = 0  # default: keep from beginning
        left_found = False
        if info["left_cov"]:
            left_positions = sorted(info["left_cov"])  # ascending
            left_set = info["left_cov"]
            # Build a sorted list of (pos, cov) for the window scan
            for p in left_positions:
                # Compute window total cov[p..p+window-1]
                win_total = sum(left_set.get(q, 0.0) for q in range(p, p + window))
                if win_total >= win_threshold:
                    left_cut = p - 1  # 0-based start (keep from this position)
                    left_found = True
                    break

        # ── Right truncation: scan 3'→5', find last window with total >= threshold ──
        right_cut = length  # default: keep to end
        right_found = False
        if info["right_cov"]:
            right_positions = sorted(info["right_cov"], reverse=True)  # descending
            right_set = info["right_cov"]
            for p in right_positions:
                # Compute window total cov[p-window+1..p]
                win_total = sum(right_set.get(q, 0.0) for q in range(p - window + 1, p + 1))
                if win_total >= win_threshold:
                    right_cut = p  # 0-based exclusive end = 1-based last covered pos
                    right_found = True
                    break

        if lhs_end > 0 and not left_found:
            unsupported.append("left")
        if rhs_start < length and not right_found:
            unsupported.append("right")

        results[chrom] = {
            "new_start": left_cut,
            "new_end": right_cut,
            "orig_length": length,
            "left_trimmed": left_cut,
            "right_trimmed": length - right_cut,
            "unsupported": unsupported,
        }

    return results


def write_outputs(results, passthru, out_bed, out_report):
    def sort_key(name):
        return int(name) if name.isdigit() else 999

    with open(out_bed, "w") as bed, open(out_report, "w") as rpt:
        rpt.write(
            "\t".join(
                [
                    "chrom",
                    "orig_length",
                    "new_start",
                    "new_end",
                    "new_length",
                    "left_trimmed_bp",
                    "right_trimmed_bp",
                    "total_trimmed_bp",
                ]
            )
            + "\n"
        )

        for chrom in sorted(results, key=sort_key):
            r = results[chrom]
            s, e = r["new_start"], r["new_end"]
            bed.write(f"{chrom}\t{s}\t{e}\n")
            rpt.write(
                "\t".join(
                    [
                        chrom,
                        str(r["orig_length"]),
                        str(s),
                        str(e),
                        str(e - s),
                        str(r["left_trimmed"]),
                        str(r["right_trimmed"]),
                        str(r["left_trimmed"] + r["right_trimmed"]),
                    ]
                )
                + "\n"
            )

        for chrom in sorted(passthru, key=sort_key):
            length = passthru[chrom]
            bed.write(f"{chrom}\t0\t{length}\n")
            rpt.write("\t".join([chrom, str(length), "0", str(length), str(length), "0", "0", "0"]) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--coverage", default="temp.sorted.bed", help="Per-base coverage file (chrom pos cov), from temp.sorted.bam"
    )
    parser.add_argument(
        "--telomark", default="sequana.telomark.telomark.csv", help="Sequana telomark CSV with telomere positions"
    )
    parser.add_argument(
        "--min-cov", type=float, default=1.0, help="Min coverage per base within the evaluation window (default: 1)"
    )
    parser.add_argument(
        "--window",
        type=int,
        default=50,
        help="Window size in bp for sustained-coverage check (default: 50). " "Set to 1 for strict per-base mode.",
    )
    parser.add_argument("--out-bed", default="keep.bed", help="Output BED3 of regions to keep")
    parser.add_argument("--out-report", default="truncation_report.tsv", help="Output TSV summary")
    args = parser.parse_args()

    print("Parsing telomark CSV ...")
    telo, passthru = parse_telomark(args.telomark)
    print(f"  {len(telo)} chromosomes with telomeres, {len(passthru)} pass-through contigs.")
    for chrom, info in sorted(telo.items(), key=lambda x: int(x[0]) if x[0].isdigit() else 999):
        print(
            f"  chr{chrom}: length={info['length']:,}  "
            f"left_telo=[0,{info['lhs_end']})  "
            f"right_telo=[{info['rhs_start']},{info['length']})"
        )

    print(f"\nFinding truncation points  (window={args.window} bp, min_cov={args.min_cov}x) ...")
    results = find_truncation_points(
        telo,
        args.coverage,
        min_cov=args.min_cov,
        window=args.window,
    )

    print("\nTruncation results:")
    print(
        f"{'chrom':>6}  {'orig_len':>10}  {'new_start':>10}  {'new_end':>10}  "
        f"{'new_len':>10}  {'left_trim':>10}  {'right_trim':>10}"
    )
    for chrom in sorted(results, key=lambda x: int(x) if x.isdigit() else 999):
        r = results[chrom]
        print(
            f"{chrom:>6}  {r['orig_length']:>10}  {r['new_start']:>10}  {r['new_end']:>10}  "
            f"{r['new_end']-r['new_start']:>10}  {r['left_trimmed']:>10}  {r['right_trimmed']:>10}"
        )

    write_outputs(results, passthru, args.out_bed, args.out_report)
    print(f"\nWrote {args.out_bed} and {args.out_report}")


if __name__ == "__main__":
    main()
