"""
Functions to read the CT and to separate the lungs (used by steps 4 and 5).

HOW THE LUNGS ARE FOUND
A CT gives one number for each pixel, in Hounsfield units (HU): air = -1000, water = 0, soft tissue
= about +40. Lung contains air, so it is darker than the tissue around it. The idea is simple:
everything below a limit (THRESHOLD) is lung. Fat and airways are also below this limit, so they
have to be removed. Most of the code of this file does that.

A "mask" is an image of True / False values, for example True = lung.
"""
import argparse                                      # argparse: reads the option --ct
from pathlib import Path                             # Path: finds the files of a folder

import numpy as np                                   # numpy: calculations with images
import pydicom                                       # reads the DICOM files of the CT
from matplotlib.path import Path as Outline          # tells which pixels lie inside a curve
from scipy import ndimage as nd                      # operations with images

THRESHOLD = -75      # HU. Lung median about -225 HU, soft tissue about +40 HU: the midpoint is about -90 HU.
                     # The usual limit for adults (-400 HU) would miss most of these dense lungs.
SMOOTHING = 1.0      # mm, sigma of the Gaussian filter: removes the noise of the image
SKIN_LAYER = 4.0     # mm, layer under the skin where only fat is expected
MIN_AREA = 150.0     # mm2, smaller regions on the belt slice are not lung
AIRWAY_MEAN = -950   # HU, regions of gas below this mean value are airways or oesophagus (aerated lung: about -830 HU)
AIRWAY_ZONE = 25.0   # mm from the midline where the trachea, the bronchi and the oesophagus are
AIRWAY_EDGE = 2.0    # mm, wall and blurred edge that are removed together with the gas


def ct_folder():
    """Read the folder of the CT from the command line. The images are not in the project (patient data)."""
    parser = argparse.ArgumentParser()               # object that understands the command line
    # required: without the CT these steps cannot work
    parser.add_argument("--ct", required=True, help='folder "CT DICOM data" given by the supervisor')
    return parser.parse_args().ct                    # return only the folder


class CT:
    """The complete CT: the images (hu), the height of each slice (s) and the position of each pixel (X, Y).

    A class keeps all these values together, so the functions below need only one argument: ct."""

    def __init__(self, folder):
        # Each slice is one file. Names with "(" are copies made by Windows, for example "name (2).dcm".
        files = [f for f in Path(folder).glob("*.dcm") if "(" not in f.name]
        slices = [pydicom.dcmread(f) for f in files]    # read all the files: image + information
        slices.sort(key=lambda d: float(d.ImagePositionPatient[2]))        # by height: the file names have no order
        assert len(slices) == 94, f"expected 94 slices, found {len(slices)}"    # a missing slice changes the volume

        # The files contain whole numbers. Slope and intercept (written in the file) change them to HU.
        self.hu = np.stack([d.pixel_array * float(d.RescaleSlope) + float(d.RescaleIntercept)
                            for d in slices]).astype(np.float32)           # float32 uses half the memory

        # Heights in mm, + = towards the head. The median ignores small rounding differences.
        self.s = np.array([float(d.ImagePositionPatient[2]) for d in slices])
        self.dz = float(np.median(np.diff(self.s)))                        # distance between slices

        # Position of each pixel in mm, in CT axes (LPS): + = left / back.
        first = slices[0]
        self.dy, self.dx = (float(v) for v in first.PixelSpacing)          # DICOM gives rows first, then columns
        x0, y0 = (float(v) for v in first.ImagePositionPatient[:2])        # centre of the first pixel
        _, n_rows, n_columns = self.hu.shape         # size of the images; the first number (slices) is not needed
        self.x = x0 + np.arange(n_columns) * self.dx    # x of each column of the image
        self.y = y0 + np.arange(n_rows) * self.dy    # y of each row of the image
        self.X, self.Y = np.meshgrid(self.x, self.y)                       # the same, as two complete images
        self.pixel = self.dx * self.dy                                     # mm2 of one pixel: number of pixels -> area

    def nearest(self, height):
        """Number of the slice closest to a height S."""
        return int(np.argmin(abs(self.s - height)))    # position of the smallest difference in height

    def inside(self, curve):
        """Mask of the pixels inside a closed curve, for example the skin."""
        points = np.c_[self.X.ravel(), self.Y.ravel()]                     # all the pixels as a list of (x, y)
        # test each point, then give the list the form of the image again
        return Outline(curve).contains_points(points).reshape(self.X.shape)

    def smooth(self, k):
        """Slice k without noise. The filter works in pixels, so the mm are divided by the pixel size."""
        return nd.gaussian_filter(self.hu[k], SMOOTHING / self.dx)    # sigma in pixels = sigma in mm / size of a pixel

    def shrink(self, mask):
        """Remove the layer under the skin: erosion takes away one pixel of the edge each time."""
        # number of pixels in 4 mm = number of times that the edge is removed
        return nd.binary_erosion(mask, iterations=int(SKIN_LAYER / self.dx))


def disk(ct, radius_mm):
    """Small round mask. It is the 'brush' of the operations below; a round one works equally in all directions."""
    n = int(np.ceil(radius_mm / ct.dx))                                    # radius in pixels, rounded up
    y, x = np.mgrid[-n:n + 1, -n:n + 1]              # distance of each pixel to the centre, in rows and columns
    # True for the points whose distance to the centre is smaller than the radius
    return x ** 2 + y ** 2 <= (radius_mm / ct.dx) ** 2


def regions(mask):
    """Give the separate pieces of a mask, one by one, each as its own mask."""
    labels, n = nd.label(mask)                                             # pixels that touch get the same number
    for i in range(1, n + 1):                                              # 0 is the background
        yield labels == i                            # yield gives one piece, waits, and then continues with the next one


def airways(ct, k, inside, middle):
    """Mask of the trachea, the large bronchi and the gas in the oesophagus, with their walls."""
    found = np.zeros_like(inside)                                          # start with an empty mask
    for region in regions((ct.hu[k] < -700) & inside):                     # pieces that contain mostly gas
        # An airway is larger than 1 mm2, close to the midline, and pure gas. Lung with air is less dark.
        large_enough = region.sum() * ct.pixel > 1
        # distance between the middle of the piece and the midline
        central = abs(ct.X[region].mean() - middle) < AIRWAY_ZONE
        # the three conditions must be true together; the mean density is the third
        if large_enough and central and ct.hu[k][region].mean() < AIRWAY_MEAN:
            found |= region                                                # |= adds this piece to the mask
    # Dilation makes the mask 2 mm larger, to include the wall and the blurred edge.
    return nd.binary_dilation(found, disk(ct, AIRWAY_EDGE))


def lungs_in_slice(ct, k, thorax, threshold=THRESHOLD):
    """Masks of the right and the left lung on one slice, inside the traced skin curve."""
    inner = ct.shrink(thorax)                                              # thorax without the layer of fat
    middle = ct.X[thorax].mean()                                           # x of the midline of the body
    dark = (ct.smooth(k) < threshold) & thorax & ~airways(ct, k, thorax, middle)    # ~ means "not"
    dark = nd.binary_opening(dark, disk(ct, 1.0))                          # cuts the thin strips left by the airways

    right, left = np.zeros_like(thorax), np.zeros_like(thorax)    # two empty masks
    for region in regions(dark):                     # check each dark piece
        if region.sum() * ct.pixel < MIN_AREA:                             # small piece: not lung
            continue                                 # go to the next piece
        if (region & ~inner).sum() > 0.02 * region.sum():                  # more than 2 % under the skin: fat
            continue                                 # go to the next piece
        region = nd.binary_fill_holes(region)                              # vessels inside the lung belong to it
        if ct.X[region].mean() < middle:                                   # LPS: smaller x = right side of the baby
            right |= region                          # add it to the right lung
        else:
            left |= region                           # the other side: left lung
    return right, left                               # two masks of the same size as the slice


def body_without_skin(ct, smooth):
    """Mask of the body on one slice, without the layer of fat.
    The skin was traced by hand only on three slices, so on the others the body is found by its density."""
    body = nd.binary_opening(smooth > -400, iterations=2)                  # not air; opening cuts cables and bedding
    labels, _ = nd.label(body)                       # number the pieces that are not connected
    size = np.bincount(labels.ravel())                                     # number of pixels of each piece
    size[0] = 0                                                            # do not count the background
    return ct.shrink(nd.binary_fill_holes(labels == size.argmax()))        # largest piece = body; fill the lungs


def lungs_in_volume(ct, k_belt, thorax_belt, threshold=THRESHOLD):
    """Masks of the right and the left lung on all the slices.

    A voxel is lung if it is dark, is not under the skin, and is connected in 3D with the lungs of the
    belt slice, which were checked by eye. The gas of the stomach is dark too, but it is not connected."""
    middle = ct.X[thorax_belt].mean()                # the same midline for all the slices

    # 1. Dark voxels on every slice.
    dark = np.zeros(ct.hu.shape, bool)
    for k in range(len(ct.s)):                       # slice by slice, from the feet to the head
        smooth = ct.smooth(k)                        # slice without noise
        inner = body_without_skin(ct, smooth)        # body without the fat under the skin
        # dark, inside the body, and not an airway
        slice_mask = (smooth < threshold) & inner & ~airways(ct, k, inner, middle)
        dark[k] = nd.binary_opening(slice_mask, disk(ct, 1.0))             # cuts thin connections

    # 2. Keep only the 3D pieces that touch the lungs of the belt slice.
    right0, left0 = lungs_in_slice(ct, k_belt, thorax_belt, threshold)
    labels, _ = nd.label(dark, structure=np.ones((3, 3, 3)))               # 3x3x3: a corner also connects
    ids = np.unique(labels[k_belt][right0 | left0])                        # numbers of the pieces found there
    lung = np.isin(labels, ids[ids > 0])                                   # without 0, the background

    # 3. Divide at the midline and fill the vessels.
    right, left = np.zeros_like(lung), np.zeros_like(lung)
    # slice by slice, because fill_holes in 3D would only fill closed cavities
    for k in range(len(ct.s)):
        right[k] = nd.binary_fill_holes(lung[k] & (ct.X < middle))    # pixels of the lung with x smaller than the midline
        left[k] = nd.binary_fill_holes(lung[k] & (ct.X >= middle))    # the rest of the lung
    return right, left                               # two masks with the size of the complete CT
