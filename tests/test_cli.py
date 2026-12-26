import json

import pandas as pd
import pytest

from liqlev.cli import main


def test_as203(tmp_path, capsys):
    assert main(["as203", "--out", str(tmp_path), "--plot", str(tmp_path / "rise.png")]) == 0
    text = capsys.readouterr().out
    assert "0.0661" in text and "0.1129" in text and "0.1355" in text
    assert len(pd.read_csv(tmp_path / "as203_2.2_lbm_s.csv")) == 28
    assert (tmp_path / "rise.png").exists()


def test_run(tmp_path, capsys, small_tank):
    path = tmp_path / "case.json"
    path.write_text(json.dumps({**small_tank, "shape": "elliptical_heads"}), encoding="utf-8")
    assert main(["run", str(path), "--out", str(tmp_path / "history.csv")]) == 0
    assert "peak_level_rise" in capsys.readouterr().out
    assert len(pd.read_csv(tmp_path / "history.csv")) > 10


def test_sweep(tmp_path, small_tank):
    grid = {name: [small_tank.pop(name), 0.9 * value] for name, value in
            (("diameter_ft", 10.0), ("vent_rate_lbm_s", 0.5))}
    path = tmp_path / "sweep.json"
    path.write_text(json.dumps({"base": small_tank, "grid": grid}), encoding="utf-8")
    code = main([
        "sweep", str(path), "--out", str(tmp_path / "table.csv"), "--workers", "1",
        "--contour", str(tmp_path / "contour.png"), "--lines", str(tmp_path / "lines.png"),
    ])
    assert code == 0
    assert len(pd.read_csv(tmp_path / "table.csv")) == 4
    assert (tmp_path / "contour.png").exists() and (tmp_path / "lines.png").exists()


@pytest.mark.parametrize("text", ["[]", "{", '{"diameter_ft": 10.0}', '{"color": 1}'])
def test_bad_case_file(tmp_path, capsys, text):
    path = tmp_path / "case.json"
    path.write_text(text, encoding="utf-8")
    assert main(["run", str(path)]) == 2
    assert capsys.readouterr().err.startswith("liqlev: ")
