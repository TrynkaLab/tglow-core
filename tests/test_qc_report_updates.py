"""Registration heatmaps, info-level scaling notes, and the failed-wells-used-for-scaling check."""

import numpy as np
import pandas as pd

from tglow.qc.plate_layout import infer_plate_formats
from tglow.qc.render import build_report, build_scaling_tab
from tglow.qc.tab_registration import build_registration_heatmaps
from tglow.qc.tab_scaling import failed_wells_used_for_scaling
from tglow.qc.warning_log import COLUMNS, WarningLog, load_warnings

PATTERN = "registration_corr"


def _cells(rows):
    """object_features rows from (plate, row, col, well, field, corr) tuples."""
    return pd.DataFrame(rows, columns=["plate", "row", "col", "well", "field", f"ch0_ch1_{PATTERN}"])


def _well_qc(tmp_path, rows):
    path = tmp_path / "well_qc.tsv"
    pd.DataFrame(rows, columns=["plate", "well", "row", "col", "n_cells", "qc_verdict", "qc_flags_fail", "qc_flags_warn"]) \
        .to_csv(path, sep="\t", index=False)
    return str(path)


# --- WarningLog levels ---------------------------------------------------------

def test_warning_log_records_level(tmp_path):
    wl = WarningLog("src")
    wl.warn("bad", category="a")
    wl.info("fyi", category="b", channel=2)
    path = tmp_path / "w.tsv"
    wl.write(path)

    df = load_warnings([path])
    assert list(df.columns) == COLUMNS
    assert df["level"].tolist() == ["warning", "info"]
    assert df["channel"].tolist() == ["", "2"]


def test_load_warnings_without_level_column_reads_as_warning(tmp_path):
    path = tmp_path / "old.tsv"
    pd.DataFrame([{"source": "s", "category": "c", "channel": "", "message": "m"}]).to_csv(path, sep="\t", index=False)

    df = load_warnings([path])
    assert list(df.columns) == COLUMNS
    assert df["level"].tolist() == ["warning"]


# --- Registration heatmap ------------------------------------------------------

def test_registration_heatmap_pct_per_well():
    cells = _cells([
        ("P1", "1", 1, "A01", 1, 0.9),
        ("P1", "1", 1, "A01", 1, 0.9),
        ("P1", "1", 1, "A01", 2, 0.9),
        ("P1", "1", 1, "A01", 2, 0.1),   # A01: 3/4 pass
        ("P1", "2", 3, "B03", 1, 0.1),   # B03: nothing passes -> 0, not blank
    ])
    formats = infer_plate_formats(cells, override=96)
    figs = build_registration_heatmaps(cells, PATTERN, 0.6, formats)

    z = np.array(figs["P1"].data[0].z, dtype=float)
    assert z.shape == (8, 12)
    assert z[0, 0] == 75
    assert z[1, 2] == 0
    assert np.isnan(z[0, 1])
    assert (figs["P1"].data[0].zmin, figs["P1"].data[0].zmax) == (0, 100)


def test_registration_heatmap_without_corr_columns():
    cells = pd.DataFrame({"plate": ["P1"], "row": ["1"], "col": [1], "well": ["A01"], "field": [1]})
    assert build_registration_heatmaps(cells, PATTERN, 0.6, infer_plate_formats(cells)) == {}


# --- Failed wells used for scaling ---------------------------------------------

def test_failed_wells_used_for_scaling(tmp_path):
    cells = _cells([
        ("P1", "1", 1, "A01", 1, 0.9),   # failed, has a registered cell -> used
        ("P1", "1", 2, "A02", 1, 0.1),   # failed, no registered cell -> not used
        ("P1", "1", 3, "A03", 1, 0.9),   # passed
    ])
    well_qc = _well_qc(tmp_path, [
        ("P1", "A01", "A", 1, 1, "fail", "n_cells", ""),
        ("P1", "A02", "A", 2, 1, "fail", "pct_registered", ""),
        ("P1", "A03", "A", 3, 1, "pass", "", ""),
    ])
    sigmoid_inputs = pd.DataFrame({"plate": ["P1"], "channel": [0], "well": ["A01"], "field": [1], "lower": [1.0], "upper": [2.0]})

    entries = failed_wells_used_for_scaling(cells, well_qc, PATTERN, 0.6, sigmoid_inputs)
    by_cat = {e["category"]: e for e in entries}

    assert set(by_cat) == {"qc_failed_control_wells", "qc_failed_wells_used"}
    assert all(e["level"] == "warning" for e in entries)
    assert "1 well(s)" in by_cat["qc_failed_wells_used"]["message"]
    assert "P1:A01 (n_cells)" in by_cat["qc_failed_wells_used"]["message"]
    assert "A02" not in by_cat["qc_failed_wells_used"]["message"]
    assert "P1:A01 (n_cells)" in by_cat["qc_failed_control_wells"]["message"]


def test_failed_wells_list_is_capped(tmp_path):
    n = 25
    cells = _cells([("P1", "1", c, f"A{c:02d}", 1, 0.9) for c in range(1, n + 1)])
    well_qc = _well_qc(tmp_path, [("P1", f"A{c:02d}", "A", c, 1, "fail", "", "") for c in range(1, n + 1)])

    (entry,) = failed_wells_used_for_scaling(cells, well_qc, PATTERN, 0.6)
    assert "25 well(s)" in entry["message"]
    assert "and 5 more" in entry["message"]


def test_no_entries_without_failures_or_well_qc(tmp_path):
    cells = _cells([("P1", "1", 1, "A01", 1, 0.9)])
    assert failed_wells_used_for_scaling(cells, None, PATTERN, 0.6) == []
    well_qc = _well_qc(tmp_path, [("P1", "A01", "A", 1, 1, "pass", "", "")])
    assert failed_wells_used_for_scaling(cells, well_qc, PATTERN, 0.6) == []


def _scaling_index(tmp_path):
    path = tmp_path / "scaling_index.tsv"
    pd.DataFrame({"scaling_key": ["P1-0"], "ref_plate": ["P1"], "channel": [0], "scale_factor": [2.0],
                  "sigmoid_slope": [np.nan], "sigmoid_bias": [np.nan]}).to_csv(path, sep="\t", index=False)
    return str(path)


def test_scaling_tab_counts_only_warnings(tmp_path):
    wl = WarningLog("consensus_scaling_factors")
    wl.info("sets the pooled scale", category="raised_k_overall", channel=0)
    wpath = tmp_path / "w.tsv"
    wl.write(wpath)

    tab = build_scaling_tab(_scaling_index(tmp_path), {}, [str(wpath)])
    assert tab["n_warnings"] == 0
    assert [w["level"] for w in tab["warnings"]] == ["info"]

    # A failed well used for scaling shows up even when no warnings file was passed
    cells = _cells([("P1", "1", 1, "A01", 1, 0.9)])
    well_qc = _well_qc(tmp_path, [("P1", "A01", "A", 1, 1, "fail", "n_cells", "")])
    tab = build_scaling_tab(_scaling_index(tmp_path), {}, None, None, cells, well_qc, PATTERN, 0.6)
    assert tab["warnings_checked"]
    assert tab["n_warnings"] == 1


# --- Whole report --------------------------------------------------------------

def test_report_renders_heatmap_and_levels(tmp_path):
    well_dir = tmp_path / "measurements" / "P1" / "1"
    well_dir.mkdir(parents=True)
    cells = _cells([("P1", "1", 1, "A01", 1, 0.9), ("P1", "1", 1, "A01", 1, 0.2), ("P1", "2", 2, "B02", 1, 0.9)])
    cells.to_parquet(well_dir / "object_features.parquet")
    cells[["plate", "row", "col", "well", "field"]].drop_duplicates().to_parquet(well_dir / "image_features.parquet")

    manifest = tmp_path / "manifest.tsv"
    pd.DataFrame({"plate": ["P1"], "ff_channels": ["none"]}).to_csv(manifest, sep="\t", index=False)
    well_qc = _well_qc(tmp_path, [("P1", "A01", "A", 1, 2, "fail", "n_cells", ""), ("P1", "B02", "B", 2, 1, "pass", "", "")])

    wl = WarningLog("consensus_scaling_factors")
    wl.info("this batch sets the pooled scale", category="raised_k_overall", channel=0)
    wpath = tmp_path / "w.tsv"
    wl.write(wpath)

    out = tmp_path / "qc_report.html"
    build_report(str(out), str(tmp_path / "measurements"), str(manifest), well_qc_path=well_qc,
                 show_scaling=True, scaling_index_path=_scaling_index(tmp_path), scaling_warnings_paths=[str(wpath)])

    html = out.read_text()
    assert "Cells passing registration QC per well" in html
    assert "qc_failed_wells_used" in html
    assert "raised_k_overall" in html
    assert 'class="level-info"' in html and 'class="level-warning"' in html
