"""I/O helpers for tglow: readers, writers and index helpers.

This module contains classes to read indexed image layouts (plate/row/col/field)
and to parse PerkinElmer exports. Main public classes include:
- `IndexedImageReader` / `PerkinElmerRawReader` for indexed TIFF images
- `NikonND2Reader` for fields of a Nikon ND2 well file
- `AICSImageReader` / `AICSImageWriter` for OME-TIFF stacks
- `ProcessedImageProvider` for higher-level assembled stacks and processing
"""

import sys
import numpy as np
import tifffile
import collections
import re
import os
import glob
import logging
import string
import csv

from bioio import BioImage
from bioio_ome_tiff.writers import OmeTiffWriter

from skimage import filters

from tglow.io.image_query import ImageQuery
from tglow.io.perkin_elmer_parser import PerkinElmerParser
from tglow.io import nikon_nd2_parser as _nd2_parser
from tglow.utils.tglow_utils import default_to_regular, build_well_index

# Logging
logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

# Informal interface for plate
#class plateIo:
#    
#    def read_well(self, well, channel=None) -> np.array:
#        """Read a well as a 5d array. If channel is specified, read a specific channel"""
#        pass
#    
#    def write_well(self, well, channel=None):
#        """Write a well as a 5d tiff stack in CZYX. If channel is specified write a specific channel"""
#        pass
#    
#    def get_index(self) -> dict:
#        """Get the plate index which gives the path to files"""
#        pass
    
#class imageProvider:
#    
#    def get_image(self, plate, row, col, field, channel, plane) -> np.array:
#        """Get an image"""
#        pass


class NamedImageQuery(ImageQuery):
    """Image query with an index that convers string names to indices"""
    
    def __init__(self, index, plate, row, col, field, channel=None, plane=None):
        super().__init__(index["plate"][plate],
                         index["row"][row],
                         index["col"][col],
                         index["field"][field],
                         index["channel"][channel],
                         index["plane"][plane])


class IndexedImageReader:
    """Read raw image data from a dictionary of /plate/row/col/field/channel/plane/path_to_file.tiff"""
    
    def __init__(self, index, path, dtype=np.uint16, resolution=None) -> None:
        """Prefix path to the subpaths in index"""
        self.path = path
        self.index = index
        self.dtype = dtype
        
        self.__peak_metadata__()
        
        if resolution is not None:
            self.resolution = resolution
        
        log.info(f"Inititalized reader with")
        log.info(f"plate: {self.plate_order}")
        log.info(f"rows: {self.row_order}")
        log.info(f"cols: {self.col_order}")
        log.info(f"fields: {self.field_order}")
        
        log.info(f"C: {self.channel_order}")
        log.info(f"Z: {self.plane_order}")

        log.info(f"estimated dimensions in ZYX: {self.resolution}")
        

    def __peak_metadata__(self):
        """Get the resolution for the first image in the index, assume this is the same for the rest of the files"""
        
        self.plate_order = list(self.index.keys())        
        plate = self.plate_order[0]
        
        self.row_order = list(self.index[plate].keys())  
        self.row_order.sort(key=int)
        row = list(self.index[plate].keys())[0]
        
        self.col_order = list(self.index[plate][row].keys())
        self.col_order.sort(key=int)        
        col = self.col_order[0]
        
        self.field_order = list(self.index[plate][row][col].keys())
        self.field_order.sort(key=int)    
        field = self.field_order[0]
    
        self.channel_order = list(self.index[plate][row][col][field].keys())
        self.channel_order.sort(key=int)
        channel = self.channel_order[0]
        
        self.plane_order = list(self.index[plate][row][col][field][channel].keys())
        self.plane_order.sort(key=int)
        plane = self.plane_order[0]

        img = tifffile.imread(self.index[plate][row][col][field][channel][plane])
        self.resolution = (len(self.index[plate][row][col][field][channel].keys()), img.shape[0], img.shape[1])
                    
    def get_image(self, query) -> np.ndarray:
        """Get a single image"""
        if not isinstance(query, ImageQuery):
            raise TypeError("Query is not of type ImageQuery")
        
        cur_img = tifffile.imread(self.index[query.plate][query.row][query.col][query.field][query.channel][query.plane])
        return(cur_img)

    def read_stack(self, query) -> np.ndarray:
        """Read an image stack into a CZYX array"""
        if not isinstance(query, ImageQuery):
            raise TypeError("Query is not of type ImageQuery")
        
        i=0
        arrays=[] 
        
        channels=[]
        if (query.channel is None):
            channels = self.get_channel_order()
        else:
            channels = [query.channel]
        
        for channel in channels:
            if str(channel) not in self.index[query.plate][query.row][query.col][query.field]:
                log.warning(f"Channel {channel} not found for plate/row/col/field {query.plate}/{query.row}/{query.col}/{query.field}. returning None")
                return None
        #log.info(f"Identified {len(channels)} channels")        
        
        planes=[]
        if (query.plane is None):
            planes = self.get_plane_order()
        else:
            planes = [query.plane]
            
        # Check if all planes exist in index
        for channel in channels:
            for plane in planes:
                if str(plane) not in self.index[query.plate][query.row][query.col][query.field][str(channel)]:
                    log.warning(f"Plane {plane} not found in index for plate/row/col/field/channel {query.plate}/{query.row}/{query.col}/{query.field}/{channel}. returning None")
                    return None
                
        # Init empty 4d numpy array
        stack = np.empty(shape=(len(channels),
                                len(planes),
                                self.resolution[1],
                                self.resolution[2]),
                                dtype=self.dtype)
        
        for channel in range(len(channels)):
            for plane in range(len(planes)):
                stack[channel][plane] = tifffile.imread(self.index[query.plate][query.row][query.col][query.field][channels[channel]][planes[plane]])
        
        log.info(f"read stack of {stack.shape}")        
        
        return stack
    
    def get_filenames(self, query) -> list:
        """Get the filenames associated with an image query in the order they are read"""
        
        if not isinstance(query, ImageQuery):
            raise TypeError("Query is not of type ImageQuery")
                
        channels=[]
        if (query.channel is None):
            channels = self.get_channel_order()
        else:
            channels = [query.channel]
                
        planes=[]
        if (query.plane is None):
            planes = self.get_plane_order()
        else:
            planes = [query.plane]
        
        filenames=[]
        
        for channel in range(len(channels)):
            for plane in range(len(planes)):
                filenames.append(os.path.basename(self.index[query.plate][query.row][query.col][query.field][channels[channel]][planes[plane]]))
        
        return filenames
    
    def get_channel_order(self) -> list:
        return self.channel_order

    def get_plane_order(self) -> list:
        return self.plane_order
        

class PerkinElmerRawReader(IndexedImageReader):
    """Read raw image data from a PerkinElmer export or from a re-formatted output as long as it has an index file"""
    def __init__(self, index_xml, path, new_name=None, dtype=np.uint16) -> None:        
        self.pe_index=PerkinElmerParser(index_xml, new_name=new_name)
        self.path = path
        self.pixel_sizes=self.pe_index.estimate_pixel_sizes()
        log.info(f"Estimated pixels sizes to be {self.pixel_sizes} um (z, y, x)")
        cur_index = self.__convert_pe_index__()
        #  , resolution=None,  plates_filter=None, fields_filter=None, blacklist=None)
        #  resolution=resolution,  plates_filter=plates_filter, fields_filter=fields_filter
        super().__init__(index=cur_index, path=path, dtype=dtype)
    

    def __convert_pe_index__(self):
        plate = self.pe_index.plate["id"]
        nested_dict = lambda: collections.defaultdict(nested_dict)
        index = nested_dict()
        
        for file in self.pe_index.images.values():
            index[plate][str(file['row'])][str(file['col'])][str(file['field'])][str(file['channel'])][str(file['plane'])] = f"{self.path}/{file['file']}"
            
        return default_to_regular(index)


class NikonND2Reader():
    """Reads the fields of one Nikon ND2 well file as CZYX stacks.

    The well and fields come from the file's XY point names (<well>_<NNNN>, see
    nikon_nd2_parser). A field is read frame by frame into one array, so memory is
    bounded by a single field, never the whole file. Use as a context manager, or call
    close().
    """

    def __init__(self, path, plate, well=None) -> None:
        """well: the well id (e.g. 'A01') for a file whose points don't name one, such as
        a pseudowell from NikonND2Parser. When the file does name its well, a different
        well is an error."""
        nd2 = _nd2_parser._import_nd2()
        self.path = path
        self.plate = plate
        self.metadata = _nd2_parser.read_nd2_metadata(path)

        if self.metadata["well"] is None:
            if well is None:
                raise ValueError(f"{path} does not say which well it is ({self.metadata['no_well_reason']}); "
                                 f"pass well, e.g. its pseudowell from pseudowells.tsv")
            self.row, self.col = ImageQuery.well_id_to_index(well)
            self.well = ImageQuery("", self.row, self.col, None).get_well_id()
        else:
            self.well = self.metadata["well"]
            self.row = self.metadata["row"]
            self.col = self.metadata["col"]
            if well is not None and ImageQuery.well_id_to_index(well) != (self.row, self.col):
                raise ValueError(f"{path} holds well {self.well}, not {well}")
        # 1-based field -> XY point index in the file
        self.field_to_p = {p["field"]: p["p_index"] for p in self.metadata["points"]}
        self.fields = sorted(self.field_to_p)

        self.channel_names = [f"ch{c['index']} - {c['name']}" for c in self.metadata["channels"]]
        v = self.metadata["voxel_size_um"]
        self.pixel_sizes = (v["z"], v["y"], v["x"])

        self._file = nd2.ND2File(path)
        # XY point index -> [(frame index, z index)]
        self._frames = collections.defaultdict(list)
        for seq, idx in enumerate(self._file.loop_indices):
            self._frames[idx.get("P", 0)].append((seq, idx.get("Z", 0)))

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self):
        if self._file is not None:
            self._file.close()
            self._file = None

    def get_queries(self):
        """One ImageQuery per field of the well."""
        return [ImageQuery(self.plate, self.row, self.col, field) for field in self.fields]

    def read_stack(self, query) -> np.ndarray:
        """CZYX array of the query's field."""
        if not isinstance(query, ImageQuery):
            raise TypeError("Query is not of type ImageQuery")
        if int(query.row) != self.row or int(query.col) != self.col:
            raise ValueError(f"{self.path} holds well {self.well}, not {query.get_well_id()}")
        field = int(query.field)
        if field not in self.field_to_p:
            raise ValueError(f"{self.path} has no field {field} (fields: {self.fields})")

        sizes = self._file.sizes
        n_c, n_z = sizes.get("C", 1), sizes.get("Z", 1)
        stack = np.empty((n_c, n_z, sizes["Y"], sizes["X"]), dtype=self._file.dtype)
        frames = self._frames[self.field_to_p[field]]
        if len(frames) != n_z:
            raise ValueError(f"{self.path} field {field}: expected {n_z} planes, found {len(frames)} frames")
        for seq, z in frames:
            # (C, Y, X), or (Y, X) for a single channel
            stack[:, z] = self._file.read_frame(seq).reshape(n_c, sizes["Y"], sizes["X"])
        return stack


class AICSImageReader():
    """Reads image data from ome tiffs in a folder structure /plate/row/col/field.ome.tiff where field.ome.tiff is a CZYX array"""
    
    # Both spellings of the OME-TIFF extension - converters such as bfconvert and Fiji often
    # write .ome.tif
    DEFAULT_PATTERNS = ["*.ome.tiff", "*.ome.tif"]

    def __init__(self, path, plates_filter=None, fields_filter=None, blacklist=None, dtype=np.uint16, resolution=None, pattern=None) -> None:
        """pattern is a glob (or list of globs, unioned) matched in each <plate>/<row>/<col>
        folder; defaults to DEFAULT_PATTERNS (*.ome.tiff and *.ome.tif)."""
        self.path = path
        self.plates_filter = plates_filter
        self.fields_filter = fields_filter

        if blacklist is None:
            self.blacklist = []
        else:
            self.blacklist = blacklist


        if pattern is None:
            self.pattern = list(self.DEFAULT_PATTERNS)
        else:
            self.pattern = pattern

        # Patterns as a list, for globbing; self.pattern keeps what the caller passed
        self.patterns = [self.pattern] if isinstance(self.pattern, str) else list(self.pattern)
        
        self.__build_index__()

    def _deprecated_build_index__(self):
        
        wells = os.listdir(self.path)
        pattern = re.compile(r"^[A-Z]{1,2}\d+$")
        wells = [s for s in wells if pattern.match(s)]
        
        plate = os.path.basename(self.path)
        
        nested_dict = lambda: collections.defaultdict(nested_dict)
        
        index = nested_dict()
        
        for well in wells:
            row, col = ImageQuery.well_id_to_index(well)
                        
            fov = glob.glob(f"{self.path}/{well}/*.tiff")
            fov.sort()
            for field in range(len(fov)):
                index[str(plate)][str(row)][str(col)][str(field)] = fov[field]
                
        self.index = default_to_regular(index)
    
    def __build_index__(self):
        
        plates = self.__list_directories__(self.path)
        
        if self.plates_filter is not None:
            plates = [plate for plate in plates if plate in self.plates_filter]
            
        nested_dict = lambda: collections.defaultdict(nested_dict)
        index = nested_dict()
        
        # Row folder name (A, ..., Z, AA, ..., AF on 1536-well plates) -> 1-based row number
        conv = build_well_index()

        nplates=0
        nwells=0
        nwells_blacklisted=0
        wells={}
        
        self.plates = set(plates)
        self.rows = {}
        self.cols = {}
        self.images = {}
        self.fields_global = {}
        fields = []
        fields_dict = nested_dict()

        self.suffix=None
        # (plate, row, col, field) -> file path, see read_image
        self.paths = {}

        for plate in plates:
            rows = self.__list_directories__(f"{self.path}/{plate}")
            
            if plate not in self.rows:
                self.rows[plate] = set()
            self.rows[plate].update(rows)
            
            nplates = nplates+1
            
            wells[plate] = set()
            for row in rows: 
                cols = self.__list_directories__(f"{self.path}/{plate}/{row}")
                
                if plate not in self.cols:
                    self.cols[plate] = set()
                    
                self.cols[plate].update(cols)
                
                for col in cols:
                    well = f"{row}{col.zfill(2)}"
                
                    # Ignore blacklisted wells in indexing
                    if f"{plate}:{well}" in self.blacklist:
                        nwells_blacklisted=nwells_blacklisted+1
                        continue
                        
                    nwells = nwells+1
                    wells[plate].add(well)
                    
                    # Sorted so the image order (and so any seeded random sampling) is filesystem independent.
                    # A set first, as the patterns may overlap
                    files = sorted({os.path.normpath(f)
                                    for p in self.patterns
                                    for f in glob.glob(f"{self.path}/{plate}/{row}/{col}/{p}")})

                    if self.suffix is None and files:
                        filename = os.path.basename(files[0])
                        self.suffix = re.sub(r"^\d+", "", filename, count=1)
                        log.info(f"Set file suffix to {self.suffix}")

                    # The field is the file name without its suffix. Files with a different suffix
                    # than the first one (e.g. .ome.tif next to .ome.tiff) use their own, and every
                    # file's actual path is kept so read_image doesn't rebuild it from self.suffix
                    fields = []
                    for f in files:
                        filename = os.path.basename(f)
                        # endswith, not `in`: a .ome.tif suffix is also a substring of .ome.tiff
                        if self.suffix and filename.endswith(self.suffix):
                            field = filename[:-len(self.suffix)]
                        else:
                            field = filename[:len(filename) - len(re.sub(r"^\d+", "", filename, count=1))]

                        key = (str(plate), str(conv[row]), str(col), str(field))
                        if key in self.paths:
                            raise ValueError(
                                f"Field {field} of {plate}/{row}/{col} matches more than one file "
                                f"({os.path.basename(self.paths[key])}, {filename}) - keep only one, "
                                f"e.g. don't have both .ome.tif and .ome.tiff copies of an image"
                            )
                        self.paths[key] = f
                        fields.append(field)

                    
                    if self.fields_filter is not None:
                        fields = [field for field in fields if field in self.fields_filter]
                        
                    fields_dict[str(plate)][str(conv[row])][str(col)] = fields
                        
                    # Global fields
                    if plate not in self.fields_global:
                        self.fields_global[plate] = set()
                    self.fields_global[plate].update(fields)
                    
                    if plate not in self.images:
                        self.images[plate] = []
                                            
                    for field in fields:
                        iq = ImageQuery(plate, conv[row], col, field)
                        index[str(plate)][str(conv[row])][str(col)][str(field)] = iq #f"{self.path}/{plate}/{row}/{col}/{field}.ome.tiff"
                        self.images[plate].append(iq)
                        
        self.index = default_to_regular(index)
        self.fields = default_to_regular(fields_dict)
        self.wells = wells
        
                    
        #if self.fields_filter is not None:
        #    self.fields = [field for field in self.fields if field in self.fields_filter]
        
        log.info(f"Indexed {nwells} wells in {nplates} plates with {len(fields)} fields each, skipped {nwells_blacklisted} blacklisted wells")
        log.info(plates)
        log.info(wells)
    
    def __list_directories__(self, path):
        # Hidden folders (e.g. .claude, .ipynb_checkpoints) are never a plate, row or column
        return sorted(name for name in os.listdir(path)
                      if not name.startswith(".") and os.path.isdir(os.path.join(path, name)))
    
    def get_wells(self, plate):
        return self.wells[plate]
    
    def image_path(self, query):
        """Path of the file behind a query's field - the indexed one, so mixed suffixes within a
        plate (e.g. .ome.tif and .ome.tiff) resolve correctly. Falls back to <field><suffix> for a
        field that wasn't indexed (e.g. outside fields_filter), as before."""
        key = (str(query.plate), str(query.row), str(query.col), str(query.field))
        if key in self.paths:
            return self.paths[key]
        return f"{self.path}/{query.plate}/{ImageQuery.ID_TO_ROW[query.row]}/{query.col}/{query.field}{self.suffix}"

    def get_img(self, query):
        img = BioImage(self.image_path(query))
        return img
    
    def get_fields(self, query):
        return self.fields[str(query.plate)][str(query.row)][str(query.col)]
    
    def read_image(self, query) -> np.ndarray:
        """Get a single image"""
        if not isinstance(query, ImageQuery):
            raise TypeError("Query is not of type ImageQuery")

        img = BioImage(self.image_path(query))

        # The dask approach is slightly slower, BUT get_image_data reads everything and returns a view, which leads
        # to high memory usage as the data is kept in memory
        if (query.channel is None) and (query.plane is None):
            # returns 4D CZYX numpy array
            return img.get_image_data("CZYX", T=0)
            #return img.get_image_dask_data("CZYX", T=0).compute()

        if (query.channel is not None) and (query.plane is None):
            # returns 3D ZYX numpy array
            #return img.get_image_data("ZYX", T=0, C=int(query.channel))
            return img.get_image_dask_data("ZYX", T=0, C=int(query.channel)).compute()

        if (query.channel is None) and (query.plane is not None):
            # returns 3D CYX numpy array
            return img.get_image_data("CYX", T=0, Z=int(query.plane))

        if (query.channel is not None) and (query.plane is not None):
            # returns 2D YX numpy array
            #return img.get_image_data("YX", T=0, Z=int(query.plane), C=int(query.channel))
            return img.get_image_dask_data("YX", T=0, Z=int(query.plane), C=int(query.channel)).compute()

    def read_stack(self, query) -> np.ndarray:
        """Read an image stack into a CZYX array"""
        if not isinstance(query, ImageQuery):
            raise TypeError("Query is not of type ImageQuery")
        
        query.channel = None
        query.plane = None
        
        return self.read_image(query)


class BlacklistReader():
    
    def __init__(self, path, sep="\t"):
        self.path=path
        self.sep=sep
        
    def read_blacklist(self, separator=":"):
        """Read a simple blacklist file and return entries joined with `separator`.

        The blacklist is expected to be a delimited file (default tab-delimited)
        with at least two columns per row; the first two columns are joined with
        `separator` and returned as a list of strings.
        """
        result = []
        with open(self.path, 'r') as file:
            reader = csv.reader(file, delimiter=self.sep)
            for row in reader:
                if len(row) >= 2:
                    combined_string = separator.join(row[:2])
                    result.append(combined_string)
        return result
    
    # Read blacklist file as plate/row/col
    def read_blacklist_as_prc(self, separator="/"):
       # jm52_20231101_CellDivider_Batch1_Day3	F08
       
        """Read the blacklist and return entries in 'plate/row/col' form.

        Assumes the input file has the plate id in column 0 and a well id (e.g.
        'F08') in column 1. Skips the first row (header).
        """
        result = []
        with open(self.path, 'r') as file:
            reader = csv.reader(file, delimiter=self.sep)
            i = 0 
            for cur_row in reader:
                if i > 0:
                    if len(cur_row) >= 2:
                        row, col = ImageQuery.well_id_to_index(cur_row[1])
                        combined_string = f"{cur_row[0]}{separator}{ImageQuery.ID_TO_ROW[str(row)]}{separator}{str(col)}"
                        result.append(combined_string)  
                i = i +1
        return result


class ControlRecord():
    
    def __init__(self, plate, well, channels, name):
        self.plate = plate
        self.well = well
        self.channels = [int(x) for x in channels]
        self.name = name
        row, col = ImageQuery.well_id_to_index(self.well)
        self.row = row
        self.col = col
    
    def get_row_col(self):
        """Return (row, col) for the control well."""
        row, col = ImageQuery.well_id_to_index(self.well)
        return row, col
    
    def get_rowchar(self):
        """Return the row letter for the control (e.g. 'A')."""
        row, col = ImageQuery.well_id_to_index(self.well)
        return ImageQuery.ID_TO_ROW[str(row)]
        
    def get_query(self, field):
        """Return an `ImageQuery` for this control at the given `field`."""
        row, col = self.get_row_col()
        return ImageQuery(self.plate, row, col, field)
    

class ControllistReader():
    
    def __init__(self, path, plates_filter=None, blacklist=None, sep="\t"):
        self.path=path
        self.sep=sep
        self.plates_filter=plates_filter
        
        if blacklist is not None:
            self.blacklist = BlacklistReader(blacklist).read_blacklist()
        else:
            self.blacklist=[]
        
    def read_controlist(self):
        """Read a control list TSV and return `ControlRecord` objects.

        The expected format is: plate \t well \t channels(1-indexed, comma-separated) \t name
        Lines referencing blacklisted wells are skipped.
        """
        nwells_blacklist=0
        nwells = 0
        result = []
        with open(self.path, 'r') as file:
            reader = csv.reader(file, delimiter=self.sep)
            for row in reader:
                
                # Only read controls for plate
                if self.plates_filter is not None:
                    if (row[0] not in self.plates_filter):
                        continue
                
                # Skip blacklisted wells
                if self.blacklist is not None:
                    if f"{row[0]}:{row[1]}" in self.blacklist:
                        nwells_blacklist+=1
                        continue
                    
                # Convert 1 indexed channel list to zero indexed
                channels = row[2].split(',')                
                channels = [int(x)-1 for x in channels]
                
                result.append(ControlRecord(row[0], row[1], channels, row[3]))
                nwells+=1
        
        log.info(f"Read control file with {nwells} and {nwells_blacklist} blacklisted wells")
        return result
    
    

       
class AICSImageWriter():
    """Writes image data from ome tiffs in a folder structure /plate/row/col/field.ome.tiff where field.ome.tiff is a CZYX array"""
    
    def __init__(self, path, channel_names=None, physical_pixel_sizes=None, skip_imagestats=False) -> None:
        self.path = path
        self.channel_names=channel_names
        self.physical_pixel_sizes=physical_pixel_sizes
        self.skip_imagestats = skip_imagestats
        self.image_stats_buffer = {}

    
    def write_stack(self, stack, query, channel_names=None, physical_pixel_sizes=None, image_names=None, stats_only=False):
        """Write a CZYX array into the folder structure"""

        if not isinstance(query, ImageQuery):
            raise TypeError("Query is not of type ImageQuery")
        
        if not isinstance(stack, np.ndarray):
            raise TypeError("Stack is not of type np array")
        
        if not len(stack.shape) == 4:
            raise TypeError("Stack is not 4 dimensional")
        
        outdir = f"{self.path}/{query.plate}/{ImageQuery.ID_TO_ROW[query.row]}/{query.col}"
        
        if not os.path.exists(outdir):
            os.makedirs(outdir)
        
        if channel_names is None and self.channel_names is not None:
            channel_names = self.channel_names
        
        if physical_pixel_sizes is None and self.physical_pixel_sizes is not None:
            physical_pixel_sizes = self.physical_pixel_sizes
        
        if query.channel is not None and channel_names is not None:
            channel_names = [channel_names[int(query.channel)]]
        
        log.debug(f"pps: {physical_pixel_sizes}")
        log.debug(f"cnn: {channel_names}")
        log.debug(f"imn: {image_names}")
        log.debug(f"shp: {stack.shape}")

        if self.skip_imagestats:
            if stats_only:
                log.warning("stats_only=True but skip_imagestats is set on this writer; nothing to compute or write")
        else:
            self.image_stats_buffer[query.field] = {}

            for channel in range(stack.shape[0]):
                tmp = np.percentile(stack[channel],[0, 0.1, 1, 5, 25, 5, 75, 95, 99, 99.9, 99.99, 99.999, 99.9999, 99.99999, 100]).tolist()
                tmp.append(np.mean(stack[channel]))
                tmp.append(filters.threshold_otsu(stack[channel]))

                self.image_stats_buffer[f"{query.field}"][channel] = tmp

        if not stats_only:
            OmeTiffWriter.save(stack,
            f"{outdir}/{query.field}.ome.tiff",
            dim_order="CZYX",
            channel_names=channel_names,
            physical_pixel_sizes=physical_pixel_sizes,
            image_names=image_names
            )

    def write_image_stats(self, query):

        if not self.image_stats_buffer:
            log.warning("No image stats to write (skip_imagestats is set or no stack has been written yet); skipping intensity_stats.tsv")
            return

        outdir = f"{self.path}/{query.plate}/{ImageQuery.ID_TO_ROW[query.row]}/{query.col}"
        info_file=open(f"{outdir}/intensity_stats.tsv", 'w')
        
        info_file.write(f"plate\trow\tcol\timage\tchannel\tq0\tq0.1\tq1\tq5\tq25\tq50\tq75\tq95\tq99\tq99.9\tq99.99\tq99.999\tq99.9999\t99.99999\tq100\tmean\totsu\n")

        for field in self.image_stats_buffer:
            for channel in self.image_stats_buffer[field]:
                cur_line = "\t".join([str(num) for num in self.image_stats_buffer[field][channel]])
                info_file.write(f"{query.plate}\t{ImageQuery.ID_TO_ROW[query.row]}\t{query.col}\t{field}\t{channel}\t{cur_line}\n")

        info_file.flush()
        info_file.close()
        
        # Reset the buffer
        self.image_stats_buffer = {}
        