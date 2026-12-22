"""Small helpers used by the telomerfix rules"""

import csv
import html

from sequana.modules_report.summary import SequanaReport
from sequana.utils import config as sequana_config


def telomere_windows(telomark_csv, output_bed):
    """Write one telomeric window per chromosome end from the telomark CSV"""
    with open(telomark_csv) as fin, open(output_bed, "w") as out:
        for row in csv.DictReader(fin):
            if row["telomere"] == "none":
                continue
            length = int(float(row["length"]))
            lhs_end = int(float(row["5to3_LHS_position"]))
            rhs_pos = float(row["3to5_RHS_position"])
            rhs_off = int(float(row["3to5_RHS_offset"]))
            rhs_start = (length - int(rhs_pos) - rhs_off) if rhs_pos > 0 else length
            out.write(f"{row['name']}\t0\t{lhs_end}\n")
            out.write(f"{row['name']}\t{rhs_start}\t{length}\n")


def trimming_summary(report_tsv, output_tsv):
    """Genome-wide totals from the per-contig truncation report"""
    with open(report_tsv) as fin:
        rows = list(csv.DictReader(fin, delimiter="\t"))

    def total(column):
        return sum(int(row[column]) for row in rows)

    metrics = {
        "contigs": len(rows),
        "contigs_trimmed": sum(int(row["total_trimmed_bp"]) > 0 for row in rows),
        "length_before_bp": total("orig_length"),
        "length_after_bp": total("new_length"),
        "left_trimmed_bp": total("left_trimmed_bp"),
        "right_trimmed_bp": total("right_trimmed_bp"),
        "total_trimmed_bp": total("total_trimmed_bp"),
    }
    with open(output_tsv, "w") as out:
        out.write("metric\tvalue\n")
        for name, value in metrics.items():
            out.write(f"{name}\t{value}\n")


def _html_table(filename):
    with open(filename) as fin:
        rows = [line.rstrip("\n").split("\t") for line in fin]
    head = "".join(f"<th>{html.escape(x)}</th>" for x in rows[0])
    body = "".join("<tr>" + "".join(f"<td>{html.escape(x)}</td>" for x in row) + "</tr>" for row in rows[1:])
    return f'<table class="table table-striped"><tr>{head}</tr>{body}</table>'


def create_summary(metadata, coverage=True):
    """Create summary.html in the current working directory"""
    links = ["trimmed_assembly.fa", "keep.bed", "telomark/telomark.log"]
    links.append("telomark_trimmed/telomark.log")
    if coverage:
        links += ["sequana_coverage/sequana_coverage.html", "sequana_coverage_trimmed/sequana_coverage.html"]
    items = "".join(f'<li><a href="{x}">{x}</a></li>' for x in links)

    sections = [
        ("Trimming summary", "summary", _html_table("trimming_summary.tsv")),
        ("Trimming per contig", "contigs", _html_table("truncation_report.tsv")),
        ("Outputs", "outputs", f"<ul>{items}</ul>"),
    ]
    for name, anchor, content in sections:
        sequana_config.summary_sections.append({"name": name, "anchor": anchor, "content": content})

    SequanaReport(metadata, output_filename="summary.html")
