import os
import shutil
import subprocess

import pytest
from click.testing import CliRunner

from sequana_pipelines.telomerfix.main import main

from . import test_dir

DATA = os.path.join(test_dir, "data")
ARGS = [
    "--input-directory",
    DATA,
    "--input-pattern",
    "reads.fastq.gz",
    "--assembly",
    os.path.join(DATA, "assembly.fa"),
]


def test_setup(tmp_path):
    results = CliRunner().invoke(main, ARGS + ["--working-directory", str(tmp_path), "--force"])
    assert results.exit_code == 0, results.output
    assert (tmp_path / "telomerfix.rules").exists()
    assert (tmp_path / "config.yaml").exists()


def test_assembly_is_required(tmp_path):
    results = CliRunner().invoke(main, ["--input-directory", DATA, "--working-directory", str(tmp_path / "out")])
    assert results.exit_code == 2
    assert "--assembly" in results.output


def test_version():
    assert subprocess.call(["sequana_telomerfix", "--version"]) == 0


@pytest.mark.skipif(
    not all(shutil.which(x) for x in ["minimap2", "samtools", "bedtools", "dot"]), reason="third-party tools missing"
)
def test_full_run(tmp_path):
    results = CliRunner().invoke(main, ARGS + ["--working-directory", str(tmp_path), "--force"])
    assert results.exit_code == 0, results.output
    result = subprocess.run(["bash", "telomerfix.sh"], cwd=tmp_path)
    if result.returncode:
        logs = "\n".join(log.read_text() for log in sorted((tmp_path / "logs" / "coverage").glob("*.log")))
        pytest.fail(f"Pipeline failed with exit code {result.returncode}.\n{logs}")

    report = (tmp_path / "summary.html").read_text()
    assert "table_id_contigs" in report
    assert "plotly-graph-div" in report
    assert "sequana_coverage_all/sequana_coverage.html" in report
    assert "telomark.log" not in report.split('id="workflow"')[0]
    assert (tmp_path / "sequana_coverage" / "summary.json").exists()
    assert (tmp_path / "sequana_coverage_trimmed" / "summary.json").exists()
    assert not list(tmp_path.glob("*.fastq.gz"))
    assert not list(tmp_path.glob("*.bam"))
    assert not list(tmp_path.glob("sequana_coverage*/*/subplots"))
    # the two 600 bp extensions are removed, the other contig is untouched
    lengths = {
        line.split("\t")[0]: int(line.split("\t")[1])
        for line in (tmp_path / "trimmed_assembly.fa.fai").read_text().splitlines()
    }
    assert abs(lengths["1"] - 21200) <= 100
    assert lengths["maxi"] == 3000
