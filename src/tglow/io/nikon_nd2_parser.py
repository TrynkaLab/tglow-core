"""Parse Nikon NIS-Elements ND2 exports (one file per well) into the tglow plate index.

An ND2 well file holds an XY-position loop with one point per field, named
``<well>_<NNNN>`` (e.g. ``F10_0000``), and a Z-stack loop inside it. Plate, plate
type and well layout are not stored, so the well comes from the point names and the
plate name from the caller.

A file whose points don't name a well - no XY loop (e.g. a single-position PSF bead
stack) or point names that aren't <well>_<NNNN> - gets a pseudowell (A01, A02, ...,
in file order), with a warning and a row in pseudowells.tsv mapping it to its file.
Its unnamed points are fields 1..n in loop order.

`read_nd2_metadata` is the only function that touches the ND2 file; it reads metadata
only (no pixel data), a couple of seconds and a few MB per multi-GB file.
`NikonND2Parser` builds a plate from a folder of ND2 files, with the same attributes
and Index.json / manifest.tsv layout as `PerkinElmerParser`, so downstream tools
(e.g. parse_fieldmatrix.py) work on either.

Conventions, matching the PerkinElmer index:
- fields and planes are 1-based strings; rows / cols 1-based ints
- channel ids are 0-based, and channel names are ``ch<id> - <name>``
- positions and pixel sizes in Index.json are in metres; x / y are the field's stage
  position, z the plane's offset from the focus point (same for every field), z_abs
  the measured absolute stage z
- exposure times are in seconds
- timestamps are ISO 8601 in UTC, from each frame's Julian day number. The ND2's
  text 'date' is the end of the acquisition in the microscope PC's local time, so it
  isn't used
"""

import dataclasses
import datetime
import glob
import json
import logging
import os
import re

from tglow.io.image_query import ImageQuery

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

# <well>_<field index>, e.g. F10_0000 or AF48_0012
POINT_NAME_PATTERN = re.compile(r"^([A-Za-z]{1,2})(\d{1,3})_(\d+)$")

# Pseudowells for files that don't name their well fill a 384-well layout: A01..A24, B01, ...
PSEUDOWELL_ROWS = 16
PSEUDOWELL_COLS = 24

# Unix epoch as a Julian day number
_JD_UNIX_EPOCH = 2440587.5

# Dimensions a well file may have; anything else (time lapse, RGB) isn't supported
_SUPPORTED_DIMS = {"P", "Z", "C", "Y", "X"}


class ND2FormatError(ValueError):
    """An ND2 file that can't be read, or isn't a well file tglow supports."""


def _import_nd2():
    """Import nd2 lazily, so tglow.io stays importable without it."""
    try:
        import nd2
    except ImportError as e:
        raise ImportError("Reading ND2 files needs the 'nd2' package: pip install nd2") from e
    return nd2


def parse_point_name(name):
    """Split an XY point name like 'F10_0003' into (well_id, row, col, field).

    well_id is normalised to the tglow form ('F10', 'A01' -> 'A01'), row / col are
    1-based ints and field is 1-based (the point index + 1). Raises ValueError when
    the name doesn't match <well>_<NNNN>.
    """
    match = POINT_NAME_PATTERN.match(name or "")
    if match is None:
        raise ValueError(f"XY point name '{name}' does not match <well>_<NNNN> (e.g. F10_0000), "
                         f"can't tell which well it belongs to")
    row, col = ImageQuery.well_id_to_index(f"{match.group(1)}{match.group(2)}")
    well_id = ImageQuery("", row, col, None).get_well_id()
    return well_id, row, col, int(match.group(3)) + 1


def julian_to_datetime(jd):
    """Julian day number -> timezone-aware UTC datetime."""
    return datetime.datetime.fromtimestamp((jd - _JD_UNIX_EPOCH) * 86400, tz=datetime.timezone.utc)


def parse_plane_descriptions(description):
    """Split the ND2 'description' text into one dict per channel ('Plane #n').

    Pulls out the settings tglow reports (exposure, binning, laser line and power,
    emission filter, modality, camera mode) and keeps each plane's full text under
    'text'. Missing settings are None.
    """
    planes = []
    if not description:
        return planes

    sections = re.split(r"^Plane #\d+:\s*$", description.replace("\r\n", "\n"), flags=re.MULTILINE)
    # sections[0] is the header; the last plane also carries the loop summary, cut it off
    for text in sections[1:]:
        text = re.split(r"^\S.*Loop:", text, maxsplit=1, flags=re.MULTILINE)[0].rstrip()

        def find(pattern, cast=str):
            m = re.search(pattern, text, flags=re.MULTILINE)
            return cast(m.group(1).strip()) if m else None

        binning = find(r"Binning:\s*(\d+x\d+)")
        laser = re.search(r"Line:\s*(\d+);\s*ExW:\s*([\d.]+);\s*Power:\s*([\d.]+);\s*(\w+)", text)
        planes.append({
            "name": find(r"^\s*Name:\s*(.*)$"),
            "modality": find(r"^\s*Modality:\s*(.*)$"),
            "exposure_ms": find(r"Exposure:\s*([\d.]+)\s*ms", float),
            "binning_x": int(binning.split("x")[0]) if binning else None,
            "binning_y": int(binning.split("x")[1]) if binning else None,
            "camera_mode": find(r"Camera Mode:\s*(.*)$"),
            "readout_speed": find(r"Readout Speed:\s*(.*)$"),
            "laser_line": int(laser.group(1)) if laser else None,
            "laser_wavelength_nm": float(laser.group(2)) if laser else None,
            "laser_power": float(laser.group(3)) if laser else None,
            "laser_state": laser.group(4) if laser else None,
            "emission_filter": find(r"FilterChanger\(EM Wheel\):\s*(.*)$"),
            "excitation_filter": find(r"FilterChanger\(EX Wheel\):\s*(.*)$"),
            "dichroic": find(r"FilterChanger\(DM Wheel\):\s*(.*)$"),
            "pfs_offset": find(r"PFS, offset:\s*(.*)$"),
            "text": text.strip("\n"),
        })
    return planes


def _to_jsonable(obj):
    """nd2 metadata (dataclasses, tuples, numpy scalars) -> plain JSON types."""
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        return _to_jsonable(dataclasses.asdict(obj))
    if isinstance(obj, dict):
        return {str(k): _to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(v) for v in obj]
    if hasattr(obj, "item") and callable(obj.item):
        try:
            return obj.item()
        except (TypeError, ValueError):
            pass
    if isinstance(obj, (str, int, float, bool)) or obj is None:
        return obj
    return str(obj)


def read_nd2_metadata(path):
    """Read everything tglow needs from one ND2 well file, without its pixel data.

    Returns a JSON-serialisable dict: dimensions, voxel size, channels, the XY points
    (with well and field), one record per frame (P / Z index, UTC time, stage position)
    and the raw metadata (text info, custom data, experiment loops, events) for the
    metadata dump. Raises ND2FormatError (a ValueError) naming the file when it can't
    be read (e.g. a truncated copy) or isn't a well file tglow supports.
    """
    nd2 = _import_nd2()
    try:
        with nd2.ND2File(path) as f:
            return _read_nd2_metadata(f, path)
    except ND2FormatError:
        raise
    except Exception as e:
        # nd2 opens lazily, so a truncated or corrupt file fails on first access, not on open
        raise ND2FormatError(f"Could not read ND2 file {path}: {e}. Is it a complete copy?") from e


def _read_nd2_metadata(f, path):
    """read_nd2_metadata on an open nd2.ND2File."""
    sizes = dict(f.sizes)
    unsupported = set(sizes) - _SUPPORTED_DIMS
    if unsupported:
        raise ND2FormatError(f"{path}: unsupported dimensions {sorted(unsupported)} (sizes {sizes}); "
                             f"only P (fields), Z, C, Y, X are supported")

    loops = {loop.type: loop for loop in f.experiment}

    # XY points -> well / field. A file whose points don't name a well (no XY loop, as in
    # a single-position PSF stack, or names that aren't <well>_<NNNN>) gets well None and
    # fields 1..n in loop order; NikonND2Parser then assigns it a pseudowell
    if "XYPosLoop" in loops:
        xy_points = [(p.name, p.stagePositionUm) for p in loops["XYPosLoop"].parameters.points]
    else:
        # One position, from the first frame
        xy_points = [(None, f.frame_metadata(0).channels[0].position.stagePositionUm)]

    parsed = []
    no_well_reason = None
    for name, _ in xy_points:
        try:
            parsed.append(parse_point_name(name))
        except ValueError:
            no_well_reason = ("no XY-position loop" if "XYPosLoop" not in loops
                              else f"XY point name '{name}' does not match <well>_<NNNN>")
            break

    if no_well_reason is None:
        wells = sorted({well_id for well_id, _, _, _ in parsed})
        if len(wells) != 1:
            raise ND2FormatError(f"{path}: XY points belong to more than one well ({', '.join(wells)}); "
                                 f"tglow expects one ND2 file per well")
        fields = [field for _, _, _, field in parsed]
        if len(set(fields)) != len(fields):
            raise ND2FormatError(f"{path}: duplicate field numbers in XY point names {[n for n, _ in xy_points]}")
        well, row, col = parsed[0][0], parsed[0][1], parsed[0][2]
    else:
        well, row, col = None, None, None
        fields = list(range(1, len(xy_points) + 1))

    points = [{"p_index": p_index, "name": name, "well": well, "row": row, "col": col,
               "field": fields[p_index], "x_um": pos.x, "y_um": pos.y, "z_um": pos.z}
              for p_index, (name, pos) in enumerate(xy_points)]

    z_loop = loops.get("ZStackLoop")
    z_params = z_loop.parameters if z_loop is not None else None
    n_z = sizes.get("Z", 1)

    voxel = f.voxel_size()
    meta_channels = f.metadata.channels
    volume = meta_channels[0].volume
    text_info = dict(f.text_info)
    plane_text = parse_plane_descriptions(text_info.get("description"))

    # Events: one record per frame (P / Z index, time, measured stage position,
    # exposure per channel), keyed by frame index
    events = f.events()
    events_by_index = {e.get("Index", i): e for i, e in enumerate(events)}

    frames = []
    for seq, idx in enumerate(f.loop_indices):
        p = idx.get("P", 0)
        z = idx.get("Z", 0)
        event = events_by_index.get(seq, {})
        frame_meta = f.frame_metadata(seq)
        time = frame_meta.channels[0].time
        pos = frame_meta.channels[0].position.stagePositionUm

        if "Z-Series" in event:
            z_rel = event["Z-Series"]
        elif z_params is not None:
            direction = 1 if z_params.bottomToTop else -1
            z_rel = direction * (z - z_params.homeIndex) * z_params.stepUm
        else:
            z_rel = 0.0

        frames.append({
            "index": seq, "p": p, "z": z,
            "time_abs": julian_to_datetime(time.absoluteJulianDayNumber).isoformat(),
            "time_rel_s": time.relativeTimeMs / 1000,
            "z_rel_um": z_rel,
            "x_um": event.get("X Coord [µm]", pos.x),
            "y_um": event.get("Y Coord [µm]", pos.y),
            "z_um": event.get("Z Coord [µm]", pos.z),
        })

    channels = []
    first_event = events_by_index.get(0, {})
    for i, ch in enumerate(meta_channels):
        name = ch.channel.name
        text = plane_text[i] if i < len(plane_text) else {}
        exposure_ms = first_event.get(f"Exposure Time({name}) [ms]", text.get("exposure_ms"))
        micro = ch.microscope
        channels.append({
            "index": i,
            "name": name,
            "excitation_nm": ch.channel.excitationLambdaNm,
            "emission_nm": ch.channel.emissionLambdaNm,
            "color": _to_jsonable(ch.channel.color),
            "exposure_ms": exposure_ms,
            "objective_name": micro.objectiveName,
            "objective_magnification": micro.objectiveMagnification,
            "objective_na": micro.objectiveNumericalAperture,
            "immersion_refractive_index": micro.immersionRefractiveIndex,
            "zoom_magnification": micro.zoomMagnification,
            "pinhole_diameter_um": micro.pinholeDiameterUm,
            "modality": list(micro.modalityFlags or []),
            "settings": text,
        })

    attributes = f.attributes
    record = {
        "file": os.path.abspath(path),
        # None when the points don't name a well; no_well_reason says why
        "well": well,
        "row": row,
        "col": col,
        "no_well_reason": no_well_reason,
        "sizes": sizes,
        "dtype": str(f.dtype),
        "bits_per_pixel": attributes.bitsPerComponentSignificant,
        "width": attributes.widthPx,
        "height": attributes.heightPx,
        "voxel_size_um": {"z": voxel.z, "y": voxel.y, "x": voxel.x},
        "n_z": n_z,
        "z_stack": _to_jsonable(z_params) if z_params is not None else None,
        "camera_transformation_matrix": _to_jsonable(volume.cameraTransformationMatrix),
        "camera": text_info.get("capturing", "").split("\n")[0].strip() or None,
        "points": points,
        "channels": channels,
        "frames": frames,
        "raw": {
            "text_info": text_info,
            "custom_data": _to_jsonable(f.custom_data),
            "experiment": _to_jsonable(f.experiment),
            "events": _to_jsonable(events),
        },
    }
    return record


def resolve_nd2_files(input_path, pattern="*.nd2"):
    """ND2 files for a plate: every file matching pattern in a folder, a glob, or a
    single file. Sorted so the result doesn't depend on the filesystem. Raises
    ValueError when nothing matches."""
    if os.path.isdir(input_path):
        files = glob.glob(os.path.join(input_path, pattern))
    elif glob.has_magic(input_path):
        files = glob.glob(input_path)
    elif os.path.isfile(input_path):
        files = [input_path]
    else:
        files = []

    files = sorted(os.path.abspath(f) for f in files if os.path.isfile(f))
    if len(files) == 0:
        raise ValueError(f"No ND2 files found for '{input_path}' (pattern '{pattern}')")
    return files


class NikonND2Parser(object):
    """Build a tglow plate index from a folder of ND2 well files.

    Exposes the same attributes as `PerkinElmerParser` (plate, wells, channels, planes,
    index_file) and writes the same manifest.tsv / Index.json layout, plus
    nd2_metadata.json with every file's full metadata and acquisition_info.txt.

    Pass `records` (from `read_nd2_metadata`) instead of reading input_path, e.g. in
    tests or when they're already read.
    """

    def __init__(self, input_path, new_name=None, pattern="*.nd2", records=None):
        self.index_file = input_path
        if records is None:
            files = resolve_nd2_files(input_path, pattern)
            log.info(f"[+] Reading metadata of {len(files)} ND2 files in {input_path}")
            records = []
            for path in files:
                log.info(f" ├ {os.path.basename(path)}")
                records.append(read_nd2_metadata(path))
        if len(records) == 0:
            raise ValueError("No ND2 files to build a plate from")

        self.pseudowells = self.assign_pseudowells(records)
        # Sorted by row, then column, as in a PerkinElmer index
        self.records = sorted(records, key=lambda r: (r["row"], r["col"]))

        self.validate()
        self.parse_plate(new_name)
        self.parse_channels()
        self.parse_planes()
        self.parse_wells()

    @staticmethod
    def assign_pseudowells(records):
        """Give each record whose points don't name a well (well None) a pseudowell, in
        file order: A01, A02, ..., A24, B01, ... (a 384-well layout), skipping wells that
        named files already use. Updates the records in place (their points too) and
        returns one {pseudowell, nd2_file, reason} dict per assignment, logging a warning
        for each."""
        used = {r["well"] for r in records if r["well"] is not None}
        unnamed = sorted((r for r in records if r["well"] is None), key=lambda r: r["file"])

        def candidates():
            for row in range(1, PSEUDOWELL_ROWS + 1):
                for col in range(1, PSEUDOWELL_COLS + 1):
                    yield row, col

        free = ((row, col) for row, col in candidates()
                if ImageQuery("", row, col, None).get_well_id() not in used)

        assigned = []
        for r in unnamed:
            try:
                row, col = next(free)
            except StopIteration:
                raise ValueError(f"More than {PSEUDOWELL_ROWS * PSEUDOWELL_COLS} wells, no pseudowell left for {r['file']}")
            well = ImageQuery("", row, col, None).get_well_id()
            r["well"], r["row"], r["col"] = well, row, col
            for p in r["points"]:
                p["well"], p["row"], p["col"] = well, row, col
            assigned.append({"pseudowell": well, "nd2_file": r["file"], "reason": r["no_well_reason"]})
            log.warning(f"{r['file']} does not say which well it is ({r['no_well_reason']}); "
                        f"assigned pseudowell {well}")
        return assigned

    def write_pseudowells(self, output_path):
        """Write pseudowells.tsv: pseudowell, nd2_file, reason; one row per ND2 file that got
        a pseudowell. Always written - just the header when every file named its well."""
        os.makedirs(output_path, exist_ok=True)
        with open(os.path.join(output_path, "pseudowells.tsv"), "w") as f:
            f.write("pseudowell\tnd2_file\treason\n")
            for p in self.pseudowells:
                f.write(f"{p['pseudowell']}\t{p['nd2_file']}\t{p['reason']}\n")

    def validate(self):
        """Fail on what would make a broken plate: the same well in two files, or files
        that disagree on channels, image size, plane count or pixel size. Fields per well
        may differ, as on PerkinElmer plates."""
        if len(self.records) == 0:
            raise ValueError("No ND2 files to build a plate from")

        seen = {}
        for r in self.records:
            if r["well"] in seen:
                raise ValueError(f"Well {r['well']} is in two ND2 files: {seen[r['well']]} and {r['file']}")
            seen[r["well"]] = r["file"]

        ref = self.records[0]

        def signature(r):
            return {
                "channels": [c["name"] for c in r["channels"]],
                "image size (Y, X)": (r["height"], r["width"]),
                "planes": r["n_z"],
                "dtype": r["dtype"],
                "voxel size (um)": tuple(round(r["voxel_size_um"][k], 6) for k in ("z", "y", "x")),
            }

        ref_sig = signature(ref)
        for r in self.records[1:]:
            sig = signature(r)
            for key in ref_sig:
                if sig[key] != ref_sig[key]:
                    raise ValueError(f"ND2 files disagree on {key}: {ref_sig[key]} in {ref['file']}, "
                                     f"{sig[key]} in {r['file']}")

        n_fields = {r["well"]: len(r["points"]) for r in self.records}
        if len(set(n_fields.values())) > 1:
            log.warning(f"Wells have different numbers of fields: {n_fields}")

    def parse_plate(self, new_name=None):
        """Plate name from the caller (the manifest's plate column); ND2 files don't store
        one. Plate type and dimensions aren't stored either, so they're None."""
        # The folder's name; for a glob or single file, the folder it's in
        name_orig = None
        if self.index_file:
            folder = os.path.normpath(self.index_file)
            if not os.path.isdir(folder):
                folder = os.path.dirname(folder)
            name_orig = os.path.basename(folder)
        start = min(fr["time_abs"] for r in self.records for fr in r["frames"])
        self.plate = {
            "id": new_name if new_name is not None else name_orig,
            "id_orig": name_orig,
            "measurement": None,
            "time": start,
            "name": new_name if new_name is not None else name_orig,
            "name_orig": name_orig,
            "type": None,
            "rows": None,
            "cols": None,
        }
        log.info(f"[+] Plate '{self.plate['name']}': {len(self.records)} wells, started {start}")

    def parse_channels(self):
        """Channels in the PerkinElmerParser layout (0-based ids), plus ND2 extras."""
        ref = self.records[0]
        self.channels = []
        for c in ref["channels"]:
            settings = c["settings"] or {}
            exposure_ms = c["exposure_ms"]
            fluorescence = "fluorescence" in c["modality"]
            self.channels.append({
                "id": str(c["index"]),
                "name": c["name"],
                "image_type": "Signal",
                "acquisition_type": ", ".join(m for m in c["modality"] if m != "fluorescence") or None,
                "illumination_type": "Epifluorescence" if fluorescence else None,
                "channel_type": "Fluorescence" if fluorescence else None,
                "max_intensity": 2 ** ref["bits_per_pixel"] - 1,
                "camera_type": ref["camera"],
                "main_excitation_wavelength": c["excitation_nm"],
                "main_emission_wavelength": c["emission_nm"],
                "objective_magnification": c["objective_magnification"],
                "objective_na": c["objective_na"],
                "exposure_time": exposure_ms / 1000 if exposure_ms is not None else None,
                "binning_x": settings.get("binning_x"),
                "binning_y": settings.get("binning_y"),
                "size": (ref["width"], ref["height"]),
                "image_resolution": {
                    "x": {"unit": "m", "value": ref["voxel_size_um"]["x"] * 1e-6},
                    "y": {"unit": "m", "value": ref["voxel_size_um"]["y"] * 1e-6},
                },
                # ND2 extras
                "new_name": f"ch{c['index']} - {c['name']}",
                "objective_name": c["objective_name"],
                "immersion_refractive_index": c["immersion_refractive_index"],
                "pinhole_diameter_um": c["pinhole_diameter_um"],
                "color": c["color"],
                "laser_wavelength_nm": settings.get("laser_wavelength_nm"),
                "laser_power": settings.get("laser_power"),
                "emission_filter": settings.get("emission_filter"),
                "camera_mode": settings.get("camera_mode"),
            })
        for ch in self.channels:
            log.info(f" ├ {ch['new_name']}")
        log.info(f" └ Channel count = {len(self.channels)}")

    def channel_names(self):
        """OME channel names, 'ch<0-based id> - <name>'."""
        return [ch["new_name"] for ch in self.channels]

    def parse_planes(self):
        self.planes = [str(z + 1) for z in range(self.records[0]["n_z"])]

    def parse_wells(self):
        """Wells with one image record per field, plane and channel, as in a PerkinElmer
        index. x / y are the field's point position, z the plane offset and z_abs the
        measured stage z, all in metres."""
        self.wells = []
        n_channels = len(self.channels)
        for r in self.records:
            points = {p["p_index"]: p for p in r["points"]}
            images = []
            for fr in r["frames"]:
                point = points[fr["p"]]
                field = str(point["field"])
                plane = str(fr["z"] + 1)
                for c in range(n_channels):
                    images.append({
                        "id": f"{r['row']:02d}{r['col']:02d}K1F{field}P{plane}R{c}",
                        "file": r["file"],
                        "state": "Ok",
                        "row": r["row"],
                        "col": r["col"],
                        "field": field,
                        "plane": plane,
                        "channel": str(c),
                        "timepoint": "1",
                        "sequence": str(fr["index"]),
                        "time_offset": fr["time_rel_s"],
                        "time_abs": fr["time_abs"],
                        "position": {
                            "x": {"unit": "m", "value": point["x_um"] * 1e-6},
                            "y": {"unit": "m", "value": point["y_um"] * 1e-6},
                            "z": {"unit": "m", "value": fr["z_rel_um"] * 1e-6},
                            "z_abs": {"unit": "m", "value": fr["z_um"] * 1e-6},
                        },
                    })
            images.sort(key=lambda i: (int(i["field"]), int(i["plane"]), int(i["channel"])))
            self.wells.append({
                "id": f"{r['row']:02d}{r['col']:02d}",
                "row": r["row"],
                "col": r["col"],
                "file": r["file"],
                "images": images,
            })
        log.info(f" └ Wells: {len(self.wells)}")

    def estimate_pixel_sizes(self):
        """(z, y, x) pixel size in microns, as PerkinElmerParser.estimate_pixel_sizes."""
        v = self.records[0]["voxel_size_um"]
        return [v["z"], v["y"], v["x"]]

    def instrument(self):
        """Plate-level acquisition settings, taken from the first file."""
        ref = self.records[0]
        app = ref["raw"]["custom_data"].get("AppInfo_V1_0", {})
        return {
            "software": f"{app.get('SWNameString', '')} {app.get('VersionString', '')}".strip() or None,
            "camera": ref["camera"],
            "optics": ref["raw"]["text_info"].get("optics"),
            "z_stack": ref["z_stack"],
            "voxel_size_um": ref["voxel_size_um"],
            "camera_transformation_matrix": ref["camera_transformation_matrix"],
            "files": len(self.records),
        }

    def save(self, output_path):
        """Write Index.json: the PerkinElmerParser layout plus an 'nd2' block."""
        os.makedirs(output_path, exist_ok=True)
        out_json = os.path.join(output_path, "Index.json")
        log.info(f"[+] Saving JSON to : {out_json}")
        d = {
            "index": self.index_file,
            "format": "nd2",
            "plate": self.plate,
            "planes": self.planes,
            "wells": self.wells,
            "channels": self.channels,
            "nd2": self.instrument(),
        }
        with open(out_json, "w") as f:
            json.dump(d, f, sort_keys=True, indent=1)

    def save_metadata(self, output_path):
        """Write nd2_metadata.json: every file's full metadata, keyed by well."""
        os.makedirs(output_path, exist_ok=True)
        out_json = os.path.join(output_path, "nd2_metadata.json")
        log.info(f"[+] Saving ND2 metadata to : {out_json}")
        d = {
            "plate": self.plate["name"],
            "index": self.index_file,
            "wells": {r["well"]: r for r in self.records},
        }
        with open(out_json, "w") as f:
            json.dump(d, f, sort_keys=True, indent=1)

    def write_manifest(self, output_path):
        """Write manifest.tsv, headerless: well, row label, col, plate, ND2 file. The same
        columns as PerkinElmerParser.write_manifest, with the well's ND2 file in place of
        the index xml."""
        os.makedirs(output_path, exist_ok=True)
        with open(os.path.join(output_path, "manifest.tsv"), "w") as manifest:
            for well in self.wells:
                iq = ImageQuery("", well["row"], well["col"], "")
                manifest.write(f"{iq.get_well_id()}\t{iq.get_row_letter()}\t{well['col']}\t"
                               f"{self.plate['name']}\t{well['file']}\n")

    def write_acquisition_info(self, output_path):
        """Write acquisition_info.txt in the layout parse_xml.py uses for PerkinElmer plates."""
        os.makedirs(output_path, exist_ok=True)
        rule = "#-----------------------------------------------------------------------------------\n"
        n_z = len(self.planes)
        lines = [rule, "# Channel list:\n",
                 "index\tnd2_id\tname\tnew_name\tresolution_zyx\texcitation\temission\texposure\n"]
        for i, ch in enumerate(self.channels):
            res = (n_z, ch["size"][1], ch["size"][0])
            lines.append(f"{i}\t{ch['id']}\t{ch['name']}\t{ch['new_name']}\t{res}\t"
                         f"{ch['main_excitation_wavelength']}\t{ch['main_emission_wavelength']}\t{ch['exposure_time']}\n")
        lines.append("\n")

        ch = self.channels[0]
        lines += [rule, "# Objective info:\n",
                  f"{'acquisition_type:':<35} {ch['acquisition_type']}\n",
                  f"{'binning_x:':<35} {ch['binning_x']}\n",
                  f"{'binning_y:':<35} {ch['binning_y']}\n",
                  f"{'objective_na:':<35} {ch['objective_na']}\n",
                  f"{'objective_magnification:':<35} {ch['objective_magnification']}\n",
                  f"{'objective_name:':<35} {ch['objective_name']}\n",
                  "\n"]

        resolution = self.estimate_pixel_sizes()
        lines += [rule, "# Pixel sizes: \n",
                  f"{'ZYX:':<35}{resolution}\n",
                  f"{'Estimated anisotropy:':<35}{resolution[0] / resolution[1]}\n",
                  "\n"]

        times = [datetime.datetime.fromisoformat(fr["time_abs"]) for r in self.records for fr in r["frames"]]
        fields = {(r["well"], p["field"]) for r in self.records for p in r["points"]}
        n_images = len(times) * len(self.channels)
        n_fields = max(len(r["points"]) for r in self.records)
        start, end = min(times), max(times)
        delta = end - start
        per_well = delta / len(self.wells)
        per_image = delta / n_images
        per_field = per_image * n_z * len(self.channels)
        instrument = self.instrument()

        lines += [rule, "# Plate info: \n",
                  f"{'Plate name:':<35}{self.plate['name']}\n",
                  f"{'Plate name original:':<35}{self.plate['name_orig']}\n",
                  f"{'Plate type:':<35}not stored in ND2\n",
                  f"{'Number of ND2 files:':<35}{len(self.records)}\n",
                  f"{'Number of images:':<35}{n_images}\n",
                  f"{'Number of wells:':<35}{len(self.wells)}\n",
                  f"{'Number of images per well:':<35}{n_fields * len(self.channels) * n_z}\n",
                  f"{'Number of fields per well:':<35}{n_fields}\n",
                  f"{'Number of fields total:':<35}{len(fields)}\n",
                  f"{'Number of channels per image:':<35}{len(self.channels)}\n",
                  f"{'Number of planes per image:':<35}{n_z}\n",
                  f"{'Camera:':<35}{instrument['camera']}\n",
                  f"{'Software:':<35}{instrument['software']}\n",
                  "\n",
                  rule, "# Plate timings (UTC): \n",
                  f"{'Plate start:':<25}{start.strftime('%Y-%m-%d %H:%M:%S')}\n",
                  f"{'Plate end:':<25}{end.strftime('%Y-%m-%d %H:%M:%S')}\n",
                  f"{'Total time (H:M:S)':<25}{str(delta)}\n",
                  f"{'Time per well (H:M:S)':<25}{str(per_well)}\n",
                  f"{'Time per field (H:M:S)':<25}{str(per_field)}\n"]

        with open(os.path.join(output_path, "acquisition_info.txt"), "w") as info_file:
            info_file.writelines(lines)
