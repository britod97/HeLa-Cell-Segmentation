# -*- coding: utf-8 -*-
"""
Created on Thu Oct 22 14:26:00 2026

@author: adhh334
"""

from scipy import ndimage
from tqdm import tqdm
import numpy as np
import hela_utils


def _scale_instances(labels, factors, extra=2):
    """factors: {lid: s}. Scales each instance about its centroid, bbox-cropped."""
    # Spacing is not needed here
    out = labels.copy()                      # one copy total, not one per lid
    boxes = ndimage.find_objects(labels)         # one pass; boxes[lid-1] is that lid's bbox

    for lid, s in tqdm(factors.items()):
        box = boxes[lid - 1]
        if box is None:
            continue
        # pad the bbox enough to hold the grown instance
        sl = tuple(
            slice(max(b.start - p, 0), min(b.stop + p, n))
            for b, n in zip(box, labels.shape)
            for p in [int(np.ceil(max(s - 1, 0) * (b.stop - b.start) / 2)) + extra]
        )
        crop = out[sl]                       # view: edits write through to `out`
        m = crop == lid
        com = np.array(ndimage.center_of_mass(m))
        inv = np.eye(3) / s
        new_m = ndimage.affine_transform(
            m.astype(np.float32), inv, offset=com - inv @ com, order=1
        ) > 0.5
        crop[m] = 0
        crop[new_m & (crop == 0)] = lid      # don't overwrite neighbours
    return out


def scale_mitochondria(mito_volume, cell_volume, nuc_volume, factor):
    """" Scale instances of mitochondria by a factor"""
    mitochondria_in_cell = mito_volume*cell_volume  # Get the mitochondria inside the cell
    # border_ids = hela_utils.touches_border(mitochondria_in_cell)
    lid_list = list(np.unique(mitochondria_in_cell)[1:])   # Mitochondria IDs
    factor_list = [factor for _ in lid_list]
    factors = dict(zip(lid_list, factor_list))
    
    scaled = _scale_instances(mitochondria_in_cell, factors)
    return scaled*~nuc_volume


def _stretch_axis_instances(labels, factors, axis, spacing=(1, 1, 5), preserve_volume=True, extra=2):
    """factors: {lid: e}. Stretches each instance by e along its own major axis
    (PCA in physical units), about its centroid, bbox-cropped.

    preserve_volume=True shrinks the two minor axes by 1/sqrt(e), so only
    elongation changes and volume stays ~constant. False leaves the minor axes
    alone, so volume grows by e.
    """
    out = labels.copy()
    boxes = ndimage.find_objects(labels)
    spacing = np.asarray(spacing, dtype=float)
    S, S_inv = np.diag(spacing), np.diag(1 / spacing)

    for lid, e in tqdm(factors.items()):
        box = boxes[lid - 1]
        if box is None:
            continue
        
        # the major axis can be diagonal, so pad by the bbox diagonal, not one side
        diag = np.linalg.norm([b.stop - b.start for b in box])
        p = int(np.ceil(max(e - 1, 0) * diag / 2)) + extra
        sl = tuple(slice(max(b.start - p, 0), min(b.stop + p, n))
                   for b, n in zip(box, labels.shape))
        crop = out[sl]
        m = crop == lid
        if m.sum() < 4:                      # too few voxels for a stable PCA
            continue

        # principal axes in physical space (anisotropic voxels handled here)
        idx = np.argwhere(m)
        com = idx.mean(axis=0)               # centroid in voxel coords
        X = (idx - com) * spacing
        _, vecs = np.linalg.eigh(X.T @ X / len(X))   # ascending: last = major axis
        q = e ** -0.5 if preserve_volume else 1.0
        A_phys = vecs @ np.diag([q, q, e]) @ vecs.T

        A_vox = S_inv @ A_phys @ S           # same transform in voxel units
        inv = np.linalg.inv(A_vox)           # affine_transform maps output -> input
        new_m = ndimage.affine_transform(
            m.astype(np.float32), inv, offset=com - inv @ com, order=1
        ) > 0.5

        crop[m] = 0
        crop[new_m & (crop == 0)] = lid      # don't overwrite neighbours
    return out


# def grow_to_factor(labels, lid, factor, spacing, tol=0.005):
#     """Grow/shrink one instance to factor * original volume via EDT thresholding."""
#     m = labels == lid
#     v0 = m.sum()
#     free = (labels == 0) | m
#     d_in = ndimage.distance_transform_edt(m, sampling=spacing)
#     d_out = ndimage.distance_transform_edt(~m, sampling=spacing)
#     signed = d_in - d_out                      # >0 inside, <0 outside
#     lo, hi = -signed.max(), signed.max()
#     for _ in range(40):
#         t = (lo + hi) / 2
#         cand = (signed > t) & free
#         r = cand.sum() / v0
#         if abs(r - factor) < tol: break
#         lo, hi = (t, hi) if r > factor else (lo, t)
#     new = labels.copy()
#     new[m] = 0
#     new[cand] = lid
#     return new