"""Nikon ND2 well files -> tglow plate index (nikon_nd2_parser) and field reader.

Most tests build the plate from synthetic per-file records (the dicts
read_nd2_metadata returns), so they need neither the nd2 package nor real ND2
files, which are GBs each. The tests on a real file run only when TGLOW_ND2_TEST_FILE
points at an ND2 well file and nd2 is installed.
"""

import datetime
import json
import os

import numpy as np
import pytest

from tglow.io.image_query import ImageQuery
from tglow.io.nikon_nd2_parser import (
    NikonND2Parser,
    julian_to_datetime,
    parse_plane_descriptions,
    parse_point_name,
    resolve_nd2_files,
)

PLATE = "PLATE1"
CHANNELS = ["V3 SD DAPI1", "CD25_ki67"]
START = datetime.datetime(2026, 11, 5, 10, 58, 41, tzinfo=datetime.timezone.utc)

# Two planes of a real ND2 'description', trimmed
DESCRIPTION = """Metadata:\r
Dimensions: XY(9) x Z(17) x λ(2)\r
Camera Name: Kinetix, A24G723022\r
Plane #1:\r
 Name: V3 SD DAPI1\r
 Modality: Widefield Fluorescence, Spinning Disk Confocal\r
 Camera Settings:   Binning: 1x1\r
  Exposure: 100 ms\r
  Readout Speed: 100.0MHz\r
  Camera Mode: 16-bit (HDR)\r
 Microscope Settings:   Microscope: Ti2 Microscope\r
  PFS, offset: 7835\r
  SpectraIII/Celesta/Ziva, MultiLaser(Celesta):\r
     Line:1; ExW:405; Power: 80.0; On\r
  X-Light, FilterChanger(EM Wheel): 2 (FF02-438/24)\r
Plane #2:\r
 Name: CD25_ki67\r
 Camera Settings:   Binning: 2x2\r
  Exposure: 300 ms\r
  SpectraIII/Celesta/Ziva, MultiLaser(Celesta):\r
     Line:3; ExW:488; Power: 55.5; On\r
  X-Light, FilterChanger(EM Wheel): 3 (FF01-511/20)\r
Z Stack Loop: 17\r
- Step: 0.8 µm\r
"""


def make_record(well, n_fields=3, n_z=2, channels=CHANNELS, voxel=(0.8, 0.1625, 0.1625),
                start=START, size=(16, 16), file=None):
    """A synthetic read_nd2_metadata record for one well: fields on a 320 um grid,
    frames P-outer / Z-inner, 2 s per frame. well None makes a file whose points don't
    name a well (as a PSF stack), at /data/<file>."""
    if well is None:
        row = col = well_id = None
        names = [None] * n_fields
    else:
        row, col = ImageQuery.well_id_to_index(well)
        well_id = ImageQuery("", row, col, None).get_well_id()
        names = [f"{well}_{p:04d}" for p in range(n_fields)]
    points = [{"p_index": p, "name": names[p], "well": well_id, "row": row, "col": col,
               "field": p + 1, "x_um": 1000.0 - 320 * p, "y_um": -2000.0, "z_um": 5000.0}
              for p in range(n_fields)]
    frames = []
    for p in range(n_fields):
        for z in range(n_z):
            seq = p * n_z + z
            frames.append({"index": seq, "p": p, "z": z,
                           "time_abs": (start + datetime.timedelta(seconds=2 * seq)).isoformat(),
                           "time_rel_s": 2.0 * seq, "z_rel_um": (z - (n_z - 1) / 2) * voxel[0],
                           "x_um": points[p]["x_um"], "y_um": -2000.0, "z_um": 5000.0 + z * voxel[0]})
    return {
        "file": f"/data/{file or well}.nd2",
        "well": well_id, "row": row, "col": col,
        "no_well_reason": None if well is not None else "no XY-position loop",
        "sizes": {"P": n_fields, "Z": n_z, "C": len(channels), "Y": size[0], "X": size[1]},
        "dtype": "uint16", "bits_per_pixel": 16, "width": size[1], "height": size[0],
        "voxel_size_um": {"z": voxel[0], "y": voxel[1], "x": voxel[2]},
        "n_z": n_z, "z_stack": {"stepUm": voxel[0]},
        "camera_transformation_matrix": [-1.0, 0.0, 0.0, -1.0],
        "camera": "Kinetix, A24G723022",
        "points": points,
        "channels": [{"index": i, "name": name, "excitation_nm": 405.0 + 100 * i,
                      "emission_nm": 438.0 + 100 * i, "color": None, "exposure_ms": 100.0 * (i + 1),
                      "objective_name": "Apo 40x WI", "objective_magnification": 40.0,
                      "objective_na": 1.25, "immersion_refractive_index": 1.333,
                      "zoom_magnification": 1.0, "pinhole_diameter_um": 50.0,
                      "modality": ["fluorescence", "spinningDiskConfocal"],
                      "settings": {"binning_x": 1, "binning_y": 1}}
                     for i, name in enumerate(channels)],
        "frames": frames,
        "raw": {"text_info": {"optics": "Apo 40x WI"},
                "custom_data": {"AppInfo_V1_0": {"SWNameString": "NIS-Elements AR", "VersionString": "6.20"}},
                "experiment": [], "events": []},
    }


def make_parser(records, name=PLATE):
    return NikonND2Parser("/data/plate", name, records=records)


# --------------------------------------------------------------------------------------
# Helpers

@pytest.mark.parametrize("name,expected", [
    ("F10_0000", ("F10", 6, 10, 1)),
    ("A1_0003", ("A01", 1, 1, 4)),
    ("p24_0011", ("P24", 16, 24, 12)),
    ("AF48_0000", ("AF48", 32, 48, 1)),
])
def test_parse_point_name(name, expected):
    assert parse_point_name(name) == expected


@pytest.mark.parametrize("bad", ["", None, "F10", "Point0001", "F10-0001", "F10_0001_x"])
def test_parse_point_name_rejects_non_well_names(bad):
    with pytest.raises(ValueError, match="does not match"):
        parse_point_name(bad)


def test_julian_to_datetime_is_utc():
    assert julian_to_datetime(2440587.5) == datetime.datetime(1970, 1, 1, tzinfo=datetime.timezone.utc)
    # Frame 0 of 05112026_Tglow1_c1.nd2
    assert julian_to_datetime(2461349.957423994).replace(microsecond=0) == START


def test_parse_plane_descriptions():
    planes = parse_plane_descriptions(DESCRIPTION)
    assert [p["name"] for p in planes] == CHANNELS
    assert planes[0]["exposure_ms"] == 100.0
    assert planes[0]["binning_x"] == 1 and planes[1]["binning_y"] == 2
    assert planes[0]["laser_wavelength_nm"] == 405.0 and planes[1]["laser_power"] == 55.5
    assert planes[0]["emission_filter"] == "2 (FF02-438/24)"
    assert planes[0]["camera_mode"] == "16-bit (HDR)"
    assert planes[0]["pfs_offset"] == "7835"
    # The loop summary after the last plane isn't part of it
    assert "Z Stack Loop" not in planes[1]["text"]
    assert parse_plane_descriptions(None) == []


def test_resolve_nd2_files(tmp_path):
    for name in ["b.nd2", "a.nd2", "c.txt"]:
        (tmp_path / name).write_text("")
    folder = [os.path.basename(f) for f in resolve_nd2_files(str(tmp_path))]
    assert folder == ["a.nd2", "b.nd2"]
    assert [os.path.basename(f) for f in resolve_nd2_files(str(tmp_path / "b*.nd2"))] == ["b.nd2"]
    assert [os.path.basename(f) for f in resolve_nd2_files(str(tmp_path / "a.nd2"))] == ["a.nd2"]
    with pytest.raises(ValueError, match="No ND2 files"):
        resolve_nd2_files(str(tmp_path / "empty_*.nd2"))


# --------------------------------------------------------------------------------------
# Plate index

def test_plate_index_layout():
    parser = make_parser([make_record("B2"), make_record("A10")])

    assert parser.plate["name"] == PLATE
    assert parser.plate["type"] is None and parser.plate["rows"] is None
    assert parser.planes == ["1", "2"]
    # Sorted by row, then column
    assert [w["id"] for w in parser.wells] == ["0110", "0202"]

    well = parser.wells[0]
    assert (well["row"], well["col"]) == (1, 10)
    # One image per field, plane and channel
    assert len(well["images"]) == 3 * 2 * len(CHANNELS)
    image = well["images"][0]
    assert (image["field"], image["plane"], image["channel"]) == ("1", "1", "0")
    assert image["time_abs"] == START.isoformat()
    # Metres: x / y from the point, z the plane offset, z_abs the measured stage z
    assert image["position"]["x"] == {"unit": "m", "value": pytest.approx(1000e-6)}
    assert image["position"]["z"]["value"] == pytest.approx(-0.4e-6)
    assert image["position"]["z_abs"]["value"] == pytest.approx(5000e-6)
    assert {i["field"] for i in well["images"]} == {"1", "2", "3"}


def test_channels_zero_based_with_prefix():
    parser = make_parser([make_record("A1")])
    assert [c["id"] for c in parser.channels] == ["0", "1"]
    assert parser.channel_names() == ["ch0 - V3 SD DAPI1", "ch1 - CD25_ki67"]
    ch = parser.channels[1]
    # Exposure in seconds, like a PerkinElmer index
    assert ch["exposure_time"] == pytest.approx(0.2)
    assert ch["acquisition_type"] == "spinningDiskConfocal"
    assert ch["image_resolution"]["x"] == {"unit": "m", "value": pytest.approx(0.1625e-6)}
    assert ch["size"] == (16, 16)
    assert parser.estimate_pixel_sizes() == [0.8, 0.1625, 0.1625]


def test_written_files(tmp_path):
    parser = make_parser([make_record("B2"), make_record("A10")])
    out = str(tmp_path)
    parser.save(out)
    parser.save_metadata(out)
    parser.write_manifest(out)
    parser.write_acquisition_info(out)

    # Same headerless columns as the PerkinElmer manifest, with the ND2 file last
    with open(tmp_path / "manifest.tsv") as f:
        rows = [line.rstrip("\n").split("\t") for line in f]
    assert rows == [["A10", "A", "10", PLATE, "/data/A10.nd2"],
                    ["B02", "B", "2", PLATE, "/data/B2.nd2"]]

    with open(tmp_path / "Index.json") as f:
        index = json.load(f)
    assert set(index) >= {"index", "plate", "planes", "wells", "channels", "nd2"}
    assert index["nd2"]["software"] == "NIS-Elements AR 6.20"

    with open(tmp_path / "nd2_metadata.json") as f:
        metadata = json.load(f)
    assert set(metadata["wells"]) == {"A10", "B02"}

    info = (tmp_path / "acquisition_info.txt").read_text()
    assert "ch1 - CD25_ki67" in info
    assert "Plate type:                        not stored in ND2" in info
    assert "Number of fields per well:         3" in info
    # 2 wells x 3 fields x 2 planes x 2 channels
    assert "Number of images:                  24" in info
    # 2 wells x 3 fields x 2 planes, 2 s apart, from the same start
    assert "Total time (H:M:S)       0:00:10" in info


def test_parse_fieldmatrix_input_shape():
    """The fields parse_fieldmatrix.py reads from Index.json."""
    parser = make_parser([make_record("A1")])
    well = parser.wells[0]
    assert isinstance(well["row"], int) and isinstance(well["col"], int)
    for image in well["images"]:
        assert set(image["position"]) >= {"x", "y", "z"}
        assert "value" in image["position"]["x"]


# --------------------------------------------------------------------------------------
# Validation

def test_duplicate_well_fails():
    first, second = make_record("A1"), make_record("A1")
    second["file"] = "/data/A1_again.nd2"
    with pytest.raises(ValueError, match="Well A01 is in two ND2 files"):
        make_parser([first, second])


@pytest.mark.parametrize("kwargs,what", [
    ({"channels": ["V3 SD DAPI1", "Mito"]}, "channels"),
    ({"n_z": 3}, "planes"),
    ({"voxel": (0.5, 0.1625, 0.1625)}, "voxel size"),
    ({"size": (32, 32)}, "image size"),
])
def test_inconsistent_files_fail(kwargs, what):
    with pytest.raises(ValueError, match=f"disagree on {what}"):
        make_parser([make_record("A1"), make_record("A2", **kwargs)])


def test_different_field_counts_allowed():
    parser = make_parser([make_record("A1", n_fields=3), make_record("A2", n_fields=2)])
    assert [len({i["field"] for i in w["images"]}) for w in parser.wells] == [3, 2]


def test_no_records_fails():
    with pytest.raises(ValueError, match="No ND2 files"):
        make_parser([])


# --------------------------------------------------------------------------------------
# Pseudowells, for files whose points don't name a well (e.g. PSF stacks)

def test_pseudowells_in_file_order_skipping_named_wells(tmp_path, caplog):
    records = [make_record(None, n_fields=1, file="psf_0002"), make_record("A02"),
               make_record(None, n_fields=1, file="psf"), make_record(None, n_fields=1, file="psf_0001")]
    with caplog.at_level("WARNING"):
        parser = make_parser(records)

    # psf < psf_0001 < psf_0002; A02 is taken by the named file
    assert [(p["pseudowell"], os.path.basename(p["nd2_file"])) for p in parser.pseudowells] == \
        [("A01", "psf.nd2"), ("A03", "psf_0001.nd2"), ("A04", "psf_0002.nd2")]
    assert sum("assigned pseudowell" in r.message for r in caplog.records) == 3

    parser.write_manifest(str(tmp_path))
    parser.write_pseudowells(str(tmp_path))
    with open(tmp_path / "manifest.tsv") as f:
        manifest = [line.split("\t")[0] + ":" + os.path.basename(line.rstrip().split("\t")[4]) for line in f]
    assert manifest == ["A01:psf.nd2", "A02:A02.nd2", "A03:psf_0001.nd2", "A04:psf_0002.nd2"]

    lines = (tmp_path / "pseudowells.tsv").read_text().splitlines()
    assert lines[0] == "pseudowell\tnd2_file\treason"
    assert lines[1] == "A01\t/data/psf.nd2\tno XY-position loop"
    assert len(lines) == 4

    # Unnamed points are fields 1..n, and the image records carry the pseudowell
    well = parser.wells[0]
    assert (well["row"], well["col"]) == (1, 1)
    assert {i["field"] for i in well["images"]} == {"1"}


def test_pseudowells_wrap_to_next_row():
    records = [make_record(None, n_fields=1, file=f"psf_{i:04d}") for i in range(25)]
    parser = make_parser(records)
    assert [p["pseudowell"] for p in parser.pseudowells][-2:] == ["A24", "B01"]


def test_pseudowells_file_header_only_when_none(tmp_path):
    parser = make_parser([make_record("A1")])
    assert parser.pseudowells == []
    parser.write_pseudowells(str(tmp_path))
    assert (tmp_path / "pseudowells.tsv").read_text() == "pseudowell\tnd2_file\treason\n"


# --------------------------------------------------------------------------------------
# Real ND2 file, opt-in: TGLOW_ND2_TEST_FILE=/path/to/well.nd2

ND2_FILE = os.environ.get("TGLOW_ND2_TEST_FILE")
real_file = pytest.mark.skipif(not ND2_FILE, reason="set TGLOW_ND2_TEST_FILE to an ND2 well file")


@real_file
def test_real_file_metadata():
    pytest.importorskip("nd2")
    from tglow.io.nikon_nd2_parser import read_nd2_metadata

    record = read_nd2_metadata(ND2_FILE)
    n_p = record["sizes"].get("P", 1)
    assert len(record["points"]) == n_p
    assert len(record["frames"]) == n_p * record["n_z"]
    assert len(record["channels"]) == record["sizes"].get("C", 1)
    json.dumps(record)  # serialisable


@real_file
def test_real_file_read_stack():
    nd2 = pytest.importorskip("nd2")
    from tglow.io.tglow_io import NikonND2Reader

    with NikonND2Reader(ND2_FILE, PLATE) as reader:
        query = reader.get_queries()[-1]
        stack = reader.read_stack(query)
        sizes = reader._file.sizes
        assert stack.shape == (sizes.get("C", 1), sizes.get("Z", 1), sizes["Y"], sizes["X"])

        # Plane 0 of the field is the frame with that P index and Z 0
        p = reader.field_to_p[int(query.field)]
        with nd2.ND2File(ND2_FILE) as f:
            seq = next(i for i, idx in enumerate(f.loop_indices) if idx.get("P", 0) == p and idx.get("Z", 0) == 0)
            # Copy: read_frame is a view of the file's memory map, gone once the file closes
            frame = np.array(f.read_frame(seq)).reshape(stack.shape[0], *stack.shape[2:])
        np.testing.assert_array_equal(stack[:, 0], frame)

        with pytest.raises(ValueError, match="holds well"):
            reader.read_stack(ImageQuery(PLATE, reader.row + 1, reader.col, query.field))


# A real ND2 file whose points don't name a well, opt-in: TGLOW_ND2_PSF_FILE=/path/to/psf.nd2
ND2_PSF_FILE = os.environ.get("TGLOW_ND2_PSF_FILE")


@pytest.mark.skipif(not ND2_PSF_FILE, reason="set TGLOW_ND2_PSF_FILE to an ND2 file without well point names")
def test_real_file_without_well():
    pytest.importorskip("nd2")
    from tglow.io.nikon_nd2_parser import read_nd2_metadata
    from tglow.io.tglow_io import NikonND2Reader

    record = read_nd2_metadata(ND2_PSF_FILE)
    assert record["well"] is None and record["no_well_reason"]
    assert [p["field"] for p in record["points"]] == list(range(1, record["sizes"].get("P", 1) + 1))

    with pytest.raises(ValueError, match="pass well"):
        NikonND2Reader(ND2_PSF_FILE, PLATE)
    with NikonND2Reader(ND2_PSF_FILE, PLATE, well="A03") as reader:
        assert (reader.well, reader.row, reader.col) == ("A03", 1, 3)
        assert [q.get_well_id() for q in reader.get_queries()] == ["A03"] * len(record["points"])
