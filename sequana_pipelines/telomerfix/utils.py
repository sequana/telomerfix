"""Small helpers used by the telomerfix rules"""

import csv
import html
import os

import plotly.graph_objects as go
from plotly.offline import plot
from sequana.lazy import pandas as pd
from sequana.modules_report.summary import SequanaReport
from sequana.utils import config as sequana_config
from sequana.utils.datatables_js import DataTable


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


def _summary_table(filename):
    with open(filename) as fin:
        rows = [line.rstrip("\n").split("\t") for line in fin]
    head = "".join(f"<th>{html.escape(x)}</th>" for x in rows[0])
    body = "".join("<tr>" + "".join(f"<td>{html.escape(x)}</td>" for x in row) + "</tr>" for row in rows[1:])
    return f'<table class="table table-striped"><tr>{head}</tr>{body}</table>'


def _sortable_table(filename):
    df = pd.read_csv(filename, sep="\t", dtype={"chrom": str})
    datatable = DataTable(df, "contigs")
    # no paging; keep the order of the file until the user clicks on a header
    datatable.datatable.datatable_options = {"paging": "false", "bInfo": "false", "order": "[]"}
    # natural sort of the contig names: 2 comes before 10
    datatable.datatable.datatable_columns["chrom"]["render"] = (
        "function(data, type) { if (type === 'display' || type === 'filter') { return data; } "
        "return String(data).replace(/[0-9]+/g, function(n) { return n.padStart(12, '0'); }); }"
    )
    return datatable.create_javascript_function() + datatable.create_datatable()


def _outputs(coverage):
    outputs = [
        ("trimmed_assembly.fa", "the final assembly, with the unsupported telomeric extensions removed"),
        ("keep.bed", "the region kept in each contig of the input assembly (BED format, 0-based)"),
        ("truncation_report.tsv", "lengths and trimmed bases per contig (second table above)"),
        ("trimming_summary.tsv", "totals over the whole assembly (first table above)"),
    ]
    if coverage:
        for suffix, text in (
            ("_all", "all reads, telomeric ones included, on the input assembly: shows the extensions"),
            ("", "non-telomeric reads on the input assembly: the depth used to find the trim points"),
            ("_trimmed", "non-telomeric reads on the trimmed assembly, to check the new contig ends"),
        ):
            name = f"sequana_coverage{suffix}/sequana_coverage.html"
            # absent from working directories created by an earlier version
            if os.path.exists(name):
                outputs.append((name, f"coverage of {text}"))
    items = "".join(f'<li><a href="{name}">{name}</a>: {text}</li>' for name, text in outputs)
    return f"<ul>{items}</ul>"


def _trimming_plot(filename):
    """Stacked bars of the bases removed at both ends of each contig"""
    df = pd.read_csv(filename, sep="\t", dtype={"chrom": str})
    figure = go.Figure()
    for column, name, color in (
        ("left_trimmed_bp", "left end", "#257de0"),
        ("right_trimmed_bp", "right end", "#f47230"),
    ):
        figure.add_bar(
            x=df["chrom"],
            y=df[column] / 1000,
            name=name,
            marker={"color": color, "line": {"color": "white", "width": 1}},
            customdata=df[["orig_length", "new_length", column]],
            hovertemplate="%{customdata[2]:,} bp removed<br>length: %{customdata[0]:,} to %{customdata[1]:,} bp",
        )
    figure.update_layout(
        barmode="stack",
        template="plotly_white",
        height=420,
        margin={"l": 60, "r": 20, "t": 40, "b": 60},
        xaxis={"title": {"text": "contig"}, "type": "category"},
        yaxis={"title": {"text": "removed length (kb)"}},
        legend={"orientation": "h", "x": 0, "y": 1.12, "traceorder": "normal"},
    )
    # plotly.js is already loaded by the sequana report
    return plot(figure, output_type="div", include_plotlyjs=False)


def _introduction(min_cov, window):
    return (
        "<p>Long-read assemblers may extend telomeres with reads made of telomeric repeats only. Such reads "
        "do not overlap any unique sequence, so nothing tells where they belong, and the contig ends become "
        "longer than the real chromosome. This pipeline removes these unsupported extensions.</p>"
        "<ol>"
        "<li>The raw reads are split into telomeric and non-telomeric reads.</li>"
        "<li>The telomeres of the input assembly are located with <em>sequana telomark</em>.</li>"
        "<li>The non-telomeric reads, which are anchored in the chromosome, are mapped with minimap2. "
        "Supplementary alignments are ignored.</li>"
        f"<li>Each contig end is trimmed up to the first window of {window} bp with a mean depth of at least "
        f"{min_cov:g}X. Contigs without telomeres are left unchanged.</li>"
        "</ol>"
    )


def create_summary(metadata, coverage=True, min_cov=1, window=50):
    """Create summary.html in the current working directory"""
    style = "<style>.telomerfix th, .telomerfix td {text-align: center !important;}</style>"
    sections = [
        ("Introduction", "introduction", _introduction(min_cov, window)),
        ("Trimming summary", "summary", _summary_table("trimming_summary.tsv")),
        ("Removed length", "plot", _trimming_plot("truncation_report.tsv")),
        ("Trimming per contig", "contigs", _sortable_table("truncation_report.tsv")),
        ("Outputs", "outputs", _outputs(coverage)),
    ]
    for name, anchor, content in sections:
        if anchor in ("summary", "contigs"):
            content = f'{style}<div class="telomerfix">{content}</div>'
        sequana_config.summary_sections.append({"name": name, "anchor": anchor, "content": content})

    SequanaReport(metadata, output_filename="summary.html")
