"""Row labels beyond Z (1536-well plates: rows A..Z, AA..AF; 48 columns).

Before 0.2.1 the row lookup stopped at Y and well ids only allowed one letter,
so row Z and every two-letter row failed.
"""

import os

import numpy as np
import pytest

from tglow.io.image_query import ImageQuery
from tglow.io.perkin_elmer_parser import PerkinElmerParser
from tglow.io.tglow_io import AICSImageReader, AICSImageWriter
from tglow.utils.tglow_utils import build_well_index, row_label_to_number, row_number_to_label

PLATE = "PLATE1"
CHANNEL_NAMES = ["C0", "C1"]
STACK_SHAPE = (2, 3, 8, 8)  # CZYX


@pytest.mark.parametrize("num,label", [(1, "A"), (16, "P"), (25, "Y"), (26, "Z"), (27, "AA"), (32, "AF"), (52, "AZ"), (53, "BA"), (702, "ZZ")])
def test_row_label_round_trip(num, label):
    assert row_number_to_label(num) == label
    assert row_label_to_number(label) == num
    assert row_label_to_number(label.lower()) == num


@pytest.mark.parametrize("bad", ["", "A1", "Ä", None])
def test_row_label_to_number_rejects_invalid(bad):
    with pytest.raises(ValueError):
        row_label_to_number(bad)


def test_build_well_index_covers_1536_rows():
    to_id = build_well_index(rows_as_string=True)
    to_row = build_well_index(invert=True, rows_as_string=True)
    for num in range(1, 33):
        label = row_number_to_label(num)
        assert to_id[label] == str(num)
        assert to_row[str(num)] == label
    # Default (int) form, as used by the reader
    assert build_well_index()["Z"] == 26
    assert build_well_index()["AF"] == 32


@pytest.mark.parametrize("well,expected", [("A01", (1, 1)), ("P24", (16, 24)), ("Z01", (26, 1)), ("AA01", (27, 1)), ("AF48", (32, 48)), ("af48", (32, 48))])
def test_well_id_to_index(well, expected):
    assert ImageQuery.well_id_to_index(well) == expected


def test_well_id_to_index_rejects_three_letters():
    with pytest.raises(Exception):
        ImageQuery.well_id_to_index("AAA01")


@pytest.mark.parametrize("row,label,well", [(1, "A", "A05"), (26, "Z", "Z05"), (27, "AA", "AA05"), (32, "AF", "AF05")])
def test_image_query_labels(row, label, well):
    iq = ImageQuery(PLATE, row, 5, "001")
    assert iq.get_row_letter() == label
    assert iq.get_well_id() == well


def test_reader_indexes_two_letter_rows(tmp_path):
    """Write fields into rows Z and AF, read them back through the folder index."""
    writer = AICSImageWriter(str(tmp_path), channel_names=CHANNEL_NAMES, skip_imagestats=True)
    stack = np.random.default_rng(0).integers(0, 65535, size=STACK_SHAPE, dtype=np.uint16)

    for row, col in [(1, 1), (26, 3), (32, 48)]:
        writer.write_stack(stack, ImageQuery(PLATE, row, col, "001"))

    assert os.path.isdir(tmp_path / PLATE / "Z" / "3")
    assert os.path.isdir(tmp_path / PLATE / "AF" / "48")

    reader = AICSImageReader(str(tmp_path))
    assert reader.wells[PLATE] == {"A01", "Z03", "AF48"}
    for row, col in [(26, 3), (32, 48)]:
        np.testing.assert_array_equal(reader.read_image(ImageQuery(PLATE, row, col, "001")), stack)


def test_perkin_elmer_manifest_uses_full_row_label(tmp_path):
    """The stage manifest's second column is the row label, not the first character of the well id."""
    parser = PerkinElmerParser.__new__(PerkinElmerParser)  # skip XML parsing, set what write_manifest reads
    parser.wells = [{"row": 1, "col": 1}, {"row": 26, "col": 2}, {"row": 32, "col": 48}]
    parser.plate = {"name": PLATE}
    parser.index_file = "Index.xml"

    parser.write_manifest(str(tmp_path))

    rows = [line.split("\t") for line in (tmp_path / "manifest.tsv").read_text().splitlines()]
    assert [(r[0], r[1], r[2]) for r in rows] == [("A01", "A", "1"), ("Z02", "Z", "2"), ("AF48", "AF", "48")]
