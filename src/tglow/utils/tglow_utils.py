"""Utility helpers for tglow.

This module contains small helpers for numeric conversions, serialization and
image registration used across tglow I/O and processing code.
"""

import numpy as np
import xml.etree.ElementTree as ET
import re
import json
import os
import string
import collections
import struct
import logging
import math
import cv2
from types import SimpleNamespace
from skimage import transform


# Logging
logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)


# Encode numpy formats as JSON
class NpEncoder(json.JSONEncoder):
    """JSON encoder that understands numpy types.

    Converts numpy integers/floats/arrays into native Python types so they can
    be serialized by the standard `json` module.
    """
    def default(self, obj):
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return super(NpEncoder, self).default(obj)

# Get channel info easliy queriable in python as json format
# adapted from Matin Prete's ParseXML.py
def get_channel_channel_info(index_xml) -> dict:
    """Extract channel metadata from a PerkinElmer `Index.xml` file.

    Returns a dict keyed by channel id containing attributes such as name,
    emission/excitation wavelengths and image size.
    """
    
    tree = ET.parse(index_xml)
    root = tree.getroot()

    default_namespace = re.findall(r'^{(.*)}',root.tag)[0]
    NS = {
        "PE": default_namespace,
        "OME": "http://www.openmicroscopy.org/Schemas/OME/2016-06"
    }

    entries=root.findall("PE:Maps/PE:Map/PE:Entry", NS)

    # Adapted & extended from Martins script
    channel_info={}
    for e in entries:
        cn = e.findall('./PE:ChannelName',NS)
        
        if cn:
            channel = {
                "id": e.attrib['ChannelID'],
                "name": cn[0].text,
                "image_type": e.find('./PE:ImageType',NS).text,
                "acquisition_type": e.find('./PE:AcquisitionType',NS).text,
                "illumination_type": e.find('./PE:IlluminationType',NS).text,
                "channel_type": e.find('./PE:ChannelType',NS).text,
                "binning_x": int(e.find('./PE:BinningX',NS).text),
                "binning_y": int(e.find('./PE:BinningY',NS).text),
                "emmisson": int(e.find('./PE:MainEmissionWavelength',NS).text),
                "excitation": int(e.find('./PE:MainExcitationWavelength',NS).text),
                "max_intensity": int(e.find('./PE:MaxIntensity',NS).text),
                "numerical_apeture": float(e.find('./PE:ObjectiveNA',NS).text),
                "objective_magnification": float(e.find('./PE:ObjectiveMagnification',NS).text),
                "exposure_time":{"unit": e.find('./PE:ExposureTime',NS).attrib['Unit'],
                                "value": float(e.find('./PE:ExposureTime',NS).text)},
                "size": (
                    int(e.find('./PE:ImageSizeX',NS).text),
                    int(e.find('./PE:ImageSizeY',NS).text)
                )}
            x = e.find('./PE:ImageResolutionX',NS)
            y = e.find('./PE:ImageResolutionY',NS)
            channel["image_resolution"]: {
                "x": {"unit":x.attrib["Unit"], "value":float(x.text),},
                "y": {"unit":y.attrib["Unit"], "value":float(y.text),},
            }
            # more info inside :
            ff_selector = f"./PE:Maps/PE:Map/PE:Entry[@ChannelID='{channel['id']}']/PE:FlatfieldProfile"
            channel["flatfield"] = root.find(ff_selector,NS).text
            channel_info[channel['id']] = channel
            
    return channel_info

# Plate rows are labelled A..Z, then AA, AB, ... (1536-well plates go up to AF).
# 702 rows covers every one- and two-letter label (A..ZZ)
MAX_PLATE_ROWS = 702


def row_number_to_label(row, upper=True) -> str:
    """1-based row number -> row label: 1 -> 'A', 26 -> 'Z', 27 -> 'AA', 32 -> 'AF'."""
    row = int(row)
    if row < 1:
        raise ValueError(f"Row number must be >= 1, got {row}")
    chars = string.ascii_uppercase if upper else string.ascii_lowercase
    label = ""
    while row > 0:
        row, rem = divmod(row - 1, 26)
        label = chars[rem] + label
    return label


def row_label_to_number(label) -> int:
    """Row label -> 1-based row number: 'A' -> 1, 'Z' -> 26, 'AA' -> 27, 'AF' -> 32. Case-insensitive."""
    if not isinstance(label, str) or not label.isalpha() or not label.isascii():
        raise ValueError(f"Not a valid row label: {label!r}")
    num = 0
    for ch in label.upper():
        num = num * 26 + (string.ascii_uppercase.index(ch) + 1)
    return num


# Build dict linking row labels (A, B, ..., Z, AA, AB, ...) to 1-based row numbers
def build_well_index(upper=True, invert=False, rows_as_string=False, n_rows=MAX_PLATE_ROWS) -> dict:
    labels = [row_number_to_label(i, upper=upper) for i in range(1, n_rows + 1)]
    nums = list(range(1, n_rows + 1))

    if rows_as_string:
        nums = [str(num) for num in nums]

    if (invert):
        idx = dict(zip(nums, labels))
    else:
        idx = dict(zip(labels, nums))

    return(idx)



# Covert a defualt dict tree to regular dict             
def default_to_regular(d):
    """Convert nested defaultdicts into regular dicts recursively."""
    if isinstance(d, collections.defaultdict):
        d = {k: default_to_regular(v) for k, v in d.items()}
    return d


# Convert a numpy 32bit float to a 16 bit int, clip values to zero and 65535
def float_to_16bit_unint_scaled(matrix, max_value) -> np.array:
    """Scale and convert a float matrix into uint16 using a provided max.

    Values are scaled to the 0..65535 range and rounded to nearest integer.
    Negative values are clipped to zero.
    """
    
    # Convert to float32 for security in dividing
    matrix = matrix.astype(np.float32)
    
    # Convert to 16 bit to keep consistency with output
    # Round to nearest int            
    matrix = np.rint((matrix/max_value)*np.iinfo(np.uint16).max)
    matrix = np.clip(matrix, a_min=0, a_max=np.iinfo(np.uint16).max, out=matrix)

    # Set negatives to zero
    #matrix[matrix < 0] = 0
    
    # Clip values at the 16 bit max
    #matrix[matrix > np.iinfo(np.uint16).max] = np.iinfo(np.uint16).max
    
    matrix = matrix.astype(np.uint16)
    
    return matrix


# Convert a numpy 32bit float to a 16 bit int, clip values to zero and 65535
def float_to_16bit_unint(matrix) -> np.array:

    # Convert to 16 bit to keep consistency with output
    # Round to nearest int            
    matrix = np.rint(matrix)
    
    # Set negatives to zero and clip to max
    matrix = np.clip(matrix, a_min=0, a_max=np.iinfo(np.uint16).max, out=matrix)
    # Set negatives to zero
    #matrix[matrix < 0] = 0
    # Clip values at the 16 bit max
    #matrix[matrix > np.iinfo(np.uint16).max] = np.iinfo(np.uint16).max
    
    matrix = matrix.astype(np.uint16)
    
    return matrix


def float_to_16bit_unint_inplace(matrix):
    """In-place conversion of floats to uint16 with rounding and clipping."""
    matrix = np.rint(matrix, out=matrix)
    
    # Set negatives to zero and clip to max
    matrix = np.clip(matrix, a_min=0, a_max=np.iinfo(np.uint16).max, out=matrix)
    matrix = matrix.astype(np.uint16)
    
    return matrix


# Convert a numpy 32bit float to a 32 bit int, clip values to  max
def float_to_32bit_unint(matrix) -> np.array:

    # Round to nearest int            
    matrix = np.rint(matrix)
    
    matrix = np.clip(matrix, a_min=0, a_max=np.iinfo(np.uint32).max, out=matrix)
    # Set negatives to zero
    #matrix[matrix < 0] = 0
    # Clip values at the 32 bit max
    #matrix[matrix > np.iinfo(np.uint32).max] = np.iinfo(np.uint32).max
    
    matrix = matrix.astype(np.uint32)
    
    return matrix


# Convert a dict to a string for printing
def dict_to_str(dict):
    """Return a compact string describing a dict's keys and value types."""
    if not dict == None:
        str="{"
        for key in dict.keys():
            str=str+f"'{key}': {type(dict[key])},"
        str=str+"}"
        return str
    else:
        return None
    
    
# Based on: https://www.r-bloggers.com/2012/06/getting-numpy-data-into-r/
def write_bin(matrix, file):
    """Write a numeric matrix to a simple binary format.

    Format: two unsigned ints with rows, cols followed by column-major double values.
    This is compatible with some R helpers used in previous projects.
    """
    # Create a binary file
    binfile = open(file, 'wb')
    # And write out two integers with the row and column dimension
    header = struct.pack('2I', matrix.shape[0], matrix.shape[1])
    binfile.write(header)
    # Then loop over columns and write each
    for i in range(matrix.shape[1]):
        data = struct.pack('%id' % matrix.shape[0], *matrix[:,i])
        binfile.write(data)
    binfile.close()
    

# Apply 2d registration 
def apply_registration(stack, alignment_matrix):
    """Apply a 2D affine transformation to a 2D/3D/4D image stack.

    Supports:
    - 2D YX images
    - 3D CYX or ZYX images
    - 4D CZYX images
    The transformation is applied per-plane or per-channel as appropriate and
    preserves the input dtype/range via `preserve_range=True`.
    """

    # Apply transformation matrix
    tform = transform.AffineTransform(matrix=alignment_matrix)

    # If the stack is 2d YX
    if len(stack.shape) == 2:
        # transform image using the saved transformation matrix
        #, preserve_range=True,
        stack = transform.warp(stack, tform, order=0, preserve_range=True)
        
    # If the stack is 3d CYX or ZYX
    elif len(stack.shape) == 3:
        
        for i in range(0, stack.shape[0]):
            #log.debug(f"Aligning stack of shape {stack[i,:,:].shape}")
            #, preserve_range=True,
            stack[i,:,:] = transform.warp(stack[i,:,:], tform, order=0, preserve_range=True)
    
    # If the stack is CZYX
    elif len(stack.shape) == 4:
        for i in range(0, stack.shape[0]):
            for j in range(0, stack.shape[1]):
                #log.debug(f"Aligning stack of shape {stack[i,j,:,:].shape}")
                #, preserve_range=True,
                stack[i,j,:,:] = transform.warp(stack[i,j,:,:], tform, order=0, preserve_range=True)
    

    return stack
    
# Apply 2d registration, using opencv instead of skimage
def apply_registration_cv(stack, alignment_matrix):
        
    # If the stack is 2d YX
    if len(stack.shape) == 2:
        stack = cv2.warpPerspective(stack, alignment_matrix, dsize=stack.shape)
        
    # If the stack is 3d CYX or ZYX
    elif len(stack.shape) == 3:
        
        for i in range(0, stack.shape[0]):
            stack[i,:,:] = cv2.warpPerspective(stack[i,:,:], alignment_matrix, dsize=stack[i,:,:].shape)

    # If the stack is CZYX
    elif len(stack.shape) == 4:
        for i in range(0, stack.shape[0]):
            for j in range(0, stack.shape[1]):
                stack[i,j,:,:] = cv2.warpPerspective(stack[i,j,:,:], alignment_matrix, dsize=stack[i,j,:,:].shape)
    
    """Apply an OpenCV perspective warp to 2D/3D/4D stacks.

    The interface mirrors `apply_registration` but uses `cv2.warpPerspective`
    for better performance on large datasets.
    """

    return stack


def sigmoid(x, slope, bias):
    return 1 / (1 + np.exp(-slope * (x - bias)))


def sigmoid_params(x1, x2, tol=1e-6):
    """Compute the bias and slope for a logistic sigmoid given two x points and a tolerance.

    Solves for the bias and slope such that the sigmoid evaluates to `tol` at
    x1 and `1 - tol` at x2.

    Args:
        x1: X-value where the sigmoid should equal `tol`.
        x2: X-value where the sigmoid should equal `1 - tol`.
        tol: Distance from 0 and 1 the sigmoid should reach at x1/x2 (default 1e-6).

    Returns:
        Dict with keys "bias", "slope", and "tol".
    """
    y1 = 0 + tol
    y2 = 1 - tol

    log_y1 = math.log((1 / y1) - 1)
    log_y2 = math.log((1 / y2) - 1)

    bias = ((x1 * (log_y2 / log_y1)) - x2) / (-1 + (log_y2 / log_y1))
    slope = (log_y2 - log_y1) / (x1 - x2)

    return {"bias": bias, "slope": slope, "tol": tol}


def rescale_stack(stack, factors, slopes=None, biases=None, verbose=True):
    """Apply per-channel scale factors (optionally sigmoid-weighted) to a CZYX stack, returned as a new float32 array."""
    return rescale_stack_inplace(stack.astype(np.float32, copy=True), factors, slopes, biases, verbose)


def rescale_stack_inplace(stack, factors, slopes=None, biases=None, verbose=True):
    """Apply per-channel scale factors (optionally sigmoid-weighted) to a CZYX stack in place, returned as float32."""
    stack = stack.astype(np.float32, copy=False)

    for channel in range(stack.shape[0]):
        if channel not in factors:
            if verbose:
                log.warning(f"No scaling factor for channel {channel}, leaving unscaled")
            continue

        factor = factors[channel]

        if biases is None or channel not in biases:
            if verbose:
                log.debug(f"Scaling channel {channel} by factor {factor}")
            stack[channel] /= factor
        else:
            slope = slopes[channel]
            bias = biases[channel]
            
            if verbose:
                log.debug(f"Scaling channel {channel} by factor {factor} weighted by sigmoid slope={slope} bias={bias}")

            # Determine the weight of the scaling for each pixel value, this forms a "soft threshold"
            # which means the scaling will be softenend for low intensities. scaling_bias
            # sets the point where the sigmoid returns 0.5.
            # scaling_slope controls the slope or smoothnes of the transition
            # Setting it too smooth will have a bad impact on the data. Setting the bias too low is equivalent
            # to scaling equally over all pixels. 
            # Optimal values are pre-caclulated outside this script.
            weight = sigmoid(stack[channel], slope, bias)
                            
            # This ensures when the weight is 0, no scaling is applied and when the weight
            # is one, the scaling is equal to factor. It also ensures if scaling is >0<1
            # it works in the way thats intended, i.e. the values get closer to 1 when the
            # weight goes down
            stack[channel] /= ((weight * (factor - 1)) + 1)

    return stack


def load_flatfield_profile(model_dir):
    """Read the flatfield/darkfield/baseline arrays from a `BaSiC.save_model` directory.

    Reads `profiles.npz` directly instead of depending on basicpy, since only
    the array data (not the fit settings) is needed downstream.
    """
    profiles = np.load(os.path.join(model_dir, "profiles.npz"))
    return SimpleNamespace(flatfield=profiles["flatfield"], darkfield=profiles["darkfield"], baseline=profiles["baseline"])


def save_flatfield_profile(model_dir, flatfield, darkfield, baseline=None, overwrite=False):
    """Write flatfield/darkfield/baseline arrays in the same on-disk format as `BaSiC.save_model`.

    Lets non-basicpy code (e.g. hand-computed flatfields) produce model directories that
    remain loadable by both `load_flatfield_profile` and basicpy's own `BaSiC.load_model`.
    """
    if os.path.exists(model_dir):
        if not overwrite:
            raise FileExistsError("Model folder already exists.")
    else:
        os.makedirs(model_dir)

    with open(os.path.join(model_dir, "settings.json"), "w") as fp:
        json.dump({}, fp)

    if baseline is None:
        baseline = 1

    np.savez(
        os.path.join(model_dir, "profiles.npz"),
        flatfield=np.array(flatfield),
        darkfield=np.array(darkfield),
        baseline=np.array(baseline),
    )


