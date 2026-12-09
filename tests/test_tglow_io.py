"""Characterization tests for AICSImageReader / AICSImageWriter in tglow_io.py.

Written against the aicsimageio-backed implementation to lock in current
behavior, then re-run unchanged against the bioio-backed implementation to
prove the migration is behavior-preserving. Covers exactly the attributes
(`.dims`, `.channel_names`, `.dtype`) that `compound_image_provider.py` and
`processed_image_provider.py` rely on downstream.
"""

import os

import numpy as np

from tglow.io.image_query import ImageQuery
from tglow.io.tglow_io import AICSImageReader, AICSImageWriter

# Kept in sync with the fixture in conftest.py by value, not by import, since
# test modules aren't part of a package under pytest's default rootless mode.
PLATE = "PLATE1"
CHANNEL_NAMES = ["C0", "C1"]
STACK_SHAPE = (2, 3, 8, 8)  # CZYX


def test_get_img_exposes_dims_channel_names_dtype(plate_dir):
    reader = AICSImageReader(plate_dir["path"])
    img = reader.get_img(plate_dir["query"])

    assert img.dims["C"][0] == STACK_SHAPE[0]
    assert "C" in img.dims.order
    assert list(img.channel_names) == CHANNEL_NAMES
    assert img.dtype == np.uint16


def test_read_image_full_stack(plate_dir):
    reader = AICSImageReader(plate_dir["path"])
    query = ImageQuery(PLATE, 1, 1, "001")

    result = reader.read_image(query)

    assert result.shape == STACK_SHAPE
    np.testing.assert_array_equal(result, plate_dir["stack"])


def test_read_image_channel_only(plate_dir):
    reader = AICSImageReader(plate_dir["path"])
    query = ImageQuery(PLATE, 1, 1, "001", channel="0")

    result = reader.read_image(query)

    assert result.shape == STACK_SHAPE[1:]
    np.testing.assert_array_equal(result, plate_dir["stack"][0])


def test_read_image_plane_only(plate_dir):
    reader = AICSImageReader(plate_dir["path"])
    query = ImageQuery(PLATE, 1, 1, "001", plane="1")

    result = reader.read_image(query)

    assert result.shape == (STACK_SHAPE[0], STACK_SHAPE[2], STACK_SHAPE[3])
    np.testing.assert_array_equal(result, plate_dir["stack"][:, 1, :, :])


def test_read_image_channel_and_plane(plate_dir):
    reader = AICSImageReader(plate_dir["path"])
    query = ImageQuery(PLATE, 1, 1, "001", channel="0", plane="1")

    result = reader.read_image(query)

    assert result.shape == STACK_SHAPE[2:]
    np.testing.assert_array_equal(result, plate_dir["stack"][0, 1, :, :])


def test_read_stack_resets_channel_and_plane(plate_dir):
    reader = AICSImageReader(plate_dir["path"])
    query = ImageQuery(PLATE, 1, 1, "001", channel="0", plane="1")

    result = reader.read_stack(query)

    assert query.channel is None
    assert query.plane is None
    assert result.shape == STACK_SHAPE
    np.testing.assert_array_equal(result, plate_dir["stack"])


def test_write_image_stats(tmp_path):
    writer = AICSImageWriter(str(tmp_path), channel_names=CHANNEL_NAMES)
    rng = np.random.default_rng(1)
    stack = rng.integers(0, 65535, size=STACK_SHAPE, dtype=np.uint16)
    query = ImageQuery(PLATE, 1, 1, "001")

    writer.write_stack(stack, query)
    writer.write_image_stats(query)

    stats_path = os.path.join(str(tmp_path), PLATE, "A", "1", "intensity_stats.tsv")
    assert os.path.exists(stats_path)

    with open(stats_path) as fh:
        lines = fh.readlines()

    # header + one row per channel
    assert len(lines) == 1 + STACK_SHAPE[0]


def _copy_as(plate_dir, src_field, row, col, dst_name):
    """Copy the fixture's field file into <plate>/<row>/<col>/<dst_name> (e.g. a .ome.tif)."""
    import shutil
    src = os.path.join(plate_dir["path"], PLATE, "A", "1", f"{src_field}.ome.tiff")
    dst_dir = os.path.join(plate_dir["path"], PLATE, row, str(col))
    os.makedirs(dst_dir, exist_ok=True)
    shutil.copy(src, os.path.join(dst_dir, dst_name))


def test_reads_ome_tif_extension(plate_dir):
    """A well holding only .ome.tif (one 'f') is indexed and read like .ome.tiff."""
    _copy_as(plate_dir, "001", "A", 2, "002.ome.tif")
    reader = AICSImageReader(plate_dir["path"])

    assert reader.get_fields(ImageQuery(PLATE, 1, 2, "002")) == ["002"]
    result = reader.read_image(ImageQuery(PLATE, 1, 2, "002"))
    np.testing.assert_array_equal(result, plate_dir["stack"])


def test_mixed_extensions_in_one_well(plate_dir):
    """.ome.tiff and .ome.tif fields in the same well both resolve to their own file."""
    _copy_as(plate_dir, "001", "A", 1, "002.ome.tif")
    reader = AICSImageReader(plate_dir["path"])

    assert reader.get_fields(ImageQuery(PLATE, 1, 1, "001")) == ["001", "002"]
    for field in ["001", "002"]:
        np.testing.assert_array_equal(reader.read_image(ImageQuery(PLATE, 1, 1, field)), plate_dir["stack"])


def test_same_field_with_both_extensions_raises(plate_dir):
    import pytest
    _copy_as(plate_dir, "001", "A", 1, "001.ome.tif")
    with pytest.raises(ValueError, match="more than one file"):
        AICSImageReader(plate_dir["path"])


def test_explicit_pattern_still_restricts(plate_dir):
    """An explicit single pattern keeps its old meaning (only that extension)."""
    _copy_as(plate_dir, "001", "A", 1, "002.ome.tif")
    reader = AICSImageReader(plate_dir["path"], pattern="*.ome.tiff")

    assert reader.get_fields(ImageQuery(PLATE, 1, 1, "001")) == ["001"]


def test_ome_tif_sorted_first_does_not_break_ome_tiff_fields(plate_dir):
    """If a .ome.tif sorts first it sets the plate suffix, which is a substring of .ome.tiff -
    the .ome.tiff fields must still come out as '001', not '001f'."""
    _copy_as(plate_dir, "001", "A", 1, "000.ome.tif")
    reader = AICSImageReader(plate_dir["path"])

    assert reader.get_fields(ImageQuery(PLATE, 1, 1, "001")) == ["000", "001"]
    np.testing.assert_array_equal(reader.read_image(ImageQuery(PLATE, 1, 1, "001")), plate_dir["stack"])
