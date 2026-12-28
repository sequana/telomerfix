from sequana_pipelines.telomerfix.find_telo_truncation import find_truncation_points

TELO = {"1": {"lhs_end": 600, "rhs_start": 1000, "length": 1000}}


def _run(tmp_path, first):
    depth = tmp_path / "depth.bed"
    depth.write_text("".join(f"1\t{pos}\t5\n" for pos in range(first, 601)))
    return find_truncation_points(TELO, str(depth))["1"]


def test_supported_end_is_trimmed(tmp_path):
    result = _run(tmp_path, 300)
    assert result["left_trimmed"] > 0
    assert result["unsupported"] == []


def test_end_without_support_is_reported(tmp_path):
    result = _run(tmp_path, 601)
    assert result["left_trimmed"] == 0
    assert result["unsupported"] == ["left"]
