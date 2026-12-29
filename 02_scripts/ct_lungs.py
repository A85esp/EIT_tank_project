"""Functions to read the CT and to separate the lungs (used by steps 4 and 5)."""
import argparse
from pathlib import Path

import numpy as np
import pydicom
from matplotlib.path import Path as Outline
from scipy import ndimage as nd

THRESHOLD = -75      # HU. Lung median about -225 HU, soft tissue about +40 HU: the midpoint is about -90 HU
SMOOTHING = 1.0      # mm, sigma of the Gaussian filter
SKIN_LAYER = 4.0     # mm, layer under the skin where only fat is expected
MIN_AREA = 150.0     # mm2, smaller regions on the belt slice are not lung
AIRWAY_MEAN = -950   # HU, regions of gas below this mean value are airways or oesophagus (aerated lung: about -830 HU)
AIRWAY_ZONE = 25.0   # mm from the midline where the trachea, the bronchi and the oesophagus are
AIRWAY_EDGE = 2.0    # mm, wall and blurred edge that are removed together with the gas


def ct_folder():
    p = argparse.ArgumentParser()
    p.add_argument("--ct", required=True, help='folder "CT DICOM data" given by the supervisor')
    return p.parse_args().ct


class CT:
    def __init__(self, folder):
        files = [f for f in Path(folder).glob("*.dcm") if "(" not in f.name]      # without copies "(2)"
        ds = sorted((pydicom.dcmread(f) for f in files), key=lambda d: float(d.ImagePositionPatient[2]))
        assert len(ds) == 94, f"expected 94 slices, found {len(ds)}"
        self.hu = np.stack([d.pixel_array * float(d.RescaleSlope) + float(d.RescaleIntercept)
                            for d in ds]).astype(np.float32)
        self.s = np.array([float(d.ImagePositionPatient[2]) for d in ds])          # height, + = towards the head
        self.dz = float(np.median(np.diff(self.s)))
        self.dy, self.dx = (float(v) for v in ds[0].PixelSpacing)
        x0, y0 = (float(v) for v in ds[0].ImagePositionPatient[:2])
        ny, nx = self.hu.shape[1:]
        self.x, self.y = x0 + np.arange(nx) * self.dx, y0 + np.arange(ny) * self.dy  # LPS, + = left / back
        self.X, self.Y = np.meshgrid(self.x, self.y)
        self.pixel = self.dx * self.dy

    def nearest(self, height):
        return int(np.argmin(abs(self.s - height)))

    def inside(self, curve):
        return Outline(curve).contains_points(np.c_[self.X.ravel(), self.Y.ravel()]).reshape(self.X.shape)

    def smooth(self, k):
        return nd.gaussian_filter(self.hu[k], SMOOTHING / self.dx)

    def shrink(self, mask):
        return nd.binary_erosion(mask, iterations=int(SKIN_LAYER / self.dx))


def disk(ct, radius_mm):
    n = int(np.ceil(radius_mm / ct.dx))
    y, x = np.mgrid[-n:n + 1, -n:n + 1]
    return x ** 2 + y ** 2 <= (radius_mm / ct.dx) ** 2


def airways(ct, k, inside, middle):
    """Trachea, large bronchi and gas in the oesophagus, with their walls."""
    labels, n = nd.label((ct.hu[k] < -700) & inside)
    mask = np.zeros_like(inside)
    for i in range(1, n + 1):
        region = labels == i
        if region.sum() * ct.pixel > 1 and abs(ct.X[region].mean() - middle) < AIRWAY_ZONE \
                and ct.hu[k][region].mean() < AIRWAY_MEAN:
            mask |= region
    return nd.binary_dilation(mask, disk(ct, AIRWAY_EDGE)) if mask.any() else mask


def lungs_in_slice(ct, k, thorax, threshold=THRESHOLD):
    """Right and left lung masks on one slice, inside the traced skin curve."""
    inner, middle = ct.shrink(thorax), ct.X[thorax].mean()
    lung = (ct.smooth(k) < threshold) & thorax & ~airways(ct, k, thorax, middle)
    labels, n = nd.label(nd.binary_opening(lung, disk(ct, 1.0)))         # cuts the thin strips left by the airways
    right, left = np.zeros_like(thorax), np.zeros_like(thorax)
    for i in range(1, n + 1):
        region = labels == i
        if region.sum() * ct.pixel < MIN_AREA or (region & ~inner).sum() > 0.02 * region.sum():
            continue                                   # small piece, or fat under the skin
        region = nd.binary_fill_holes(region)          # vessels inside the lung
        if ct.X[region].mean() < middle:               # LPS: smaller x = right side of the baby
            right |= region
        else:
            left |= region
    return right, left


def lungs_in_volume(ct, k_belt, thorax_belt, threshold=THRESHOLD):
    """Right and left lung masks on all the slices: voxels below the threshold, away from the
    skin, that are connected in 3D with the lungs found on the belt slice."""
    smooth = np.stack([ct.smooth(k) for k in range(len(ct.s))])
    inner = np.zeros(ct.hu.shape, bool)
    for k in range(len(ct.s)):
        lab, _ = nd.label(nd.binary_opening(smooth[k] > -400, iterations=2))
        size = np.bincount(lab.ravel()); size[0] = 0
        inner[k] = ct.shrink(nd.binary_fill_holes(lab == size.argmax()))
    right0, left0 = lungs_in_slice(ct, k_belt, thorax_belt, threshold)
    mask = (smooth < threshold) & inner
    middle = ct.X[thorax_belt].mean()
    for k in range(len(ct.s)):
        mask[k] = nd.binary_opening(mask[k] & ~airways(ct, k, inner[k], middle), disk(ct, 1.0))
    labels, _ = nd.label(mask, structure=np.ones((3, 3, 3)))
    ids = np.unique(labels[k_belt][right0 | left0])
    lung = np.isin(labels, ids[ids > 0])
    right, left = np.zeros_like(lung), np.zeros_like(lung)
    for k in range(len(ct.s)):
        right[k] = nd.binary_fill_holes(lung[k] & (ct.X < middle))
        left[k] = nd.binary_fill_holes(lung[k] & (ct.X >= middle))
    return right, left
