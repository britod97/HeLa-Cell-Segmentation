# -*- coding: utf-8 -*-
"""
Created on Fri Dec 18 11:42:14 2026

@author: adhh334
"""
import numpy as np
from pathlib import Path
# import cv2
import matplotlib.pyplot as plt
from numpy.random import normal as z
from tqdm import tqdm
import hdf5storage


def make_ellipsoid(A, B, C):
    '''Makes an ellipsoid in a tight numpy array, with the given axes length'''
    # Just to make sure we always keep the same order
    assert A >= B >= C
    
    x, y, z = np.ogrid[0:2*A:A*1j,
                       0:2*B:B*1j,
                       0:2*C:C*1j]
    
    x0, y0, z0 = A,B,C
    
    ellipsoid = ((x-x0)/A)**2 + ((y-y0)/B)**2 + ((z-z0)/C)**2 <= 1  # True for points inside the ellipse
    
    return ellipsoid


def _pad_to_size(array, size:tuple):
    xx,yy,zz = size[0], size[1], size[2]
    
    h = array.shape[0]
    w = array.shape[1]
    d = array.shape[2]

    a = (xx - h) // 2
    aa = xx - a - h

    b = (yy - w) // 2
    bb = yy - b - w
    
    c = (zz - d) // 2
    cc = zz - c - d

    return np.pad(array, pad_width=((a, aa), (b, bb), (c,cc)), mode='constant')


def _make_nucleus(A,B,C):
    nucleus = make_ellipsoid(A,B,C)
    nucleus = _pad_to_size(nucleus, (2000,2000,300))
    return nucleus



def _direction_from_angles(u, n, alpha, beta):
    '''
    Unit vector d (mitochondrion major axis) such that
    angle(d, u) = alpha and angle(d, n) = beta, where
      u = unit vector from mito centroid towards the nucleus centroid
      n = unit surface normal of the nucleus where that line meets the surface.
    If both angles can't be met exactly, alpha is kept and beta is relaxed.
    '''
    ca, cb = np.cos(alpha), np.cos(beta)
    c = np.dot(u, n)
    s = np.sqrt(max(1 - c**2, 0))

    if s < 1e-8:  # u parallel to n: beta carries no extra info
        r = np.random.normal(size=3)
        r -= np.dot(r, u) * u
        r /= np.linalg.norm(r)
        return ca * u + np.sin(alpha) * r

    e1 = u
    e2 = (n - c * u) / s
    e3 = np.cross(e1, e2)
    y = (cb - ca * c) / s
    w2 = 1 - ca**2 - y**2
    if w2 < 0:  # incompatible alpha/beta: drop the beta constraint
        y = np.sign(y) * np.sqrt(max(1 - ca**2, 0))
        w2 = 0
    w = np.sqrt(w2) * np.random.choice([-1, 1])
    d = ca * e1 + y * e2 + w * e3
    return d / np.linalg.norm(d)


def place_one_mitochondrion(a, b, c, nucleus_volume, centroid, azimuth, elevation,
                            mito_volume=None, label=1, roll=None):
    '''
    Place one mitochondrion (ellipsoid with semi-axes a>=b>=c, in voxels) with its
    major axis along (azimuth, elevation) at `centroid` (x, y, z in voxels).
    Writes `label` into mito_volume where free (not nucleus, not another mito).
    Returns (mito_volume, fraction_of_ellipsoid_placed).
    '''
    if mito_volume is None:
        mito_volume = np.zeros(nucleus_volume.shape, dtype=np.int32)

    # Orthonormal frame: e1 = major axis, e2/e3 = median/minor (random roll)
    e1 = np.array([np.cos(elevation) * np.cos(azimuth),
                   np.cos(elevation) * np.sin(azimuth),
                   np.sin(elevation)])
    ref = np.array([0, 0, 1.0]) if abs(e1[2]) < 0.9 else np.array([1.0, 0, 0])
    p = np.cross(e1, ref); p /= np.linalg.norm(p)
    q = np.cross(e1, p)
    roll = np.random.uniform(0, 2 * np.pi) if roll is None else roll
    e2 = np.cos(roll) * p + np.sin(roll) * q
    e3 = np.cross(e1, e2)

    # Bounding box (a is the largest semi-axis), clipped to the volume
    cx = np.asarray(centroid, dtype=float)
    r = int(np.ceil(a))
    lo = np.maximum(np.floor(cx).astype(int) - r, 0)
    hi = np.minimum(np.floor(cx).astype(int) + r + 1, mito_volume.shape)
    if np.any(hi <= lo):
        return mito_volume, 0.0

    xs, ys, zs = (np.arange(l, h) for l, h in zip(lo, hi))
    X, Y, Z = np.meshgrid(xs - cx[0], ys - cx[1], zs - cx[2], indexing='ij')

    inside = ((X*e1[0] + Y*e1[1] + Z*e1[2]) / a)**2 \
           + ((X*e2[0] + Y*e2[1] + Z*e2[2]) / b)**2 \
           + ((X*e3[0] + Y*e3[1] + Z*e3[2]) / c)**2 <= 1

    sl = tuple(slice(l, h) for l, h in zip(lo, hi))
    free = inside & ~nucleus_volume[sl].astype(bool) & (mito_volume[sl] == 0)
    mito_volume[sl][free] = label

    total = inside.sum()
    return mito_volume, (free.sum() / total if total else 0.0)

def scatter_mitochondria(nucleus_volume,
                         N_mito,
                         a_params:tuple,
                         b_params:tuple,
                         c_params:tuple,
                         mitocloud_major,
                         mitocloud_median,
                         mitocloud_minor,
                         mitocloud_centroid=None,
                         alpha_params=(np.pi/2, 0),
                         beta_params=(np.pi/2, 0),
                         min_placed_fraction=0.95,
                         max_tries=100,
                         ):
    '''
    scatter mitochondria around the nucleus.
    Parameters:
        N_mito: number of mitochondria to scatter.
        Shape parameters:
            - a_params: mean and standard deviation of the major axis of mitochondria
                        as a tuple (a_m, a_s).
            - b_params: mean and standard deviation of the median axis of mitochondria
                        as a tuple (b_m, b_s).
            - c_params: mean and standard deviation of the minor axis of mitochondria
                        as a tuple (c_m, c_s).
        Mitocloud parameters:
            - mitocloud_major: length of major axis of the mitocloud
            - mitocloud_median: length of median axis of the mitocloud
            - mitocloud_minor: length of minor axis of the mitocloud
        
            - mitocloud_centroid: Moves the centroid around which mitochondria
                                  are scattered. If None, takes nucleus centroid.
                                  
            - alpha_params: mean and standard deviation of the angle between
                            the lines that join mitochondria centroids to the
                            nucleus centroid (mean = pi/2 is a clouds model).
            - beta_params: mean and standard deviation of the angle between
                           the lines that join mitochondria centroids to the
                           nucleus surface (mean = pi/2 is a clouds model).
    '''
    
    nuc = nucleus_volume.astype(bool)
    idx = np.argwhere(nuc)
    nuc_centroid = idx.mean(axis=0)
    # Nucleus semi-axes from its bounding box (assumes axis-aligned ellipsoid)
    R = (idx.max(axis=0) - idx.min(axis=0) + 1) / 2.0

    cloud_c = nuc_centroid if mitocloud_centroid is None else np.asarray(mitocloud_centroid, float)
    cloud_semi = np.array([mitocloud_major, mitocloud_median, mitocloud_minor]) / 2.0

    mito_volume = np.zeros(nuc.shape, dtype=np.int32)
    n_placed = 0

    for n in tqdm(range(1, N_mito + 1)):
        # Draw shape (keep a >= b >= c, and positive)
        a, b, c = np.sort(np.abs([z(*a_params), z(*b_params), z(*c_params)]))[::-1]
        a, b, c = max(a, 1), max(b, 1), max(c, 1)

        for _ in range(max_tries):
            # Centroid: uniform inside the cloud ellipsoid (axes aligned with x, y, z)
            v = np.random.normal(size=3)
            v /= np.linalg.norm(v)
            location = cloud_c + v * np.random.uniform() ** (1/3) * cloud_semi

            rel = location - nuc_centroid
            if np.sum((rel / R) ** 2) <= 1:                 # centroid inside nucleus
                continue
            if np.any(location < 0) or np.any(location >= nuc.shape):
                continue

            # u: centroid -> nucleus centroid; n: outward normal where that line hits the surface
            u = -rel / np.linalg.norm(rel)
            surf = rel / np.sqrt(np.sum((rel / R) ** 2))     # point on surface along the line
            normal = surf / R**2
            normal /= np.linalg.norm(normal)

            alpha = z(*alpha_params)
            beta = z(*beta_params)
            d = _direction_from_angles(u, normal, alpha, beta)
            azimuth = np.arctan2(d[1], d[0])
            elevation = np.arcsin(np.clip(d[2], -1, 1))

            trial = mito_volume.copy()   # cheap enough; use a local patch if it gets slow
            trial, frac = place_one_mitochondrion(a, b, c, nuc, location,
                                                  azimuth, elevation,
                                                  mito_volume=trial, label=n)
            if frac >= min_placed_fraction:
                mito_volume = trial
                n_placed += 1
                break

    print(f"Placed {n_placed}/{N_mito} mitochondria")
    return mito_volume


if __name__ == "__main__":
    nuc_A, nuc_B, nuc_C = 1000,1000,300    
    nucleus = _make_nucleus(nuc_A, nuc_B, nuc_C)
    
    N_mito=200
    a_params=(40, 0)
    b_params=(20, 0)
    c_params=(15, 0)
    mitocloud_major=1800
    mitocloud_median=1800
    mitocloud_minor=290
    
    mitos = scatter_mitochondria(nucleus,
                                 N_mito=N_mito,
                                 a_params=a_params,
                                 b_params=b_params,
                                 c_params=c_params,
                                 mitocloud_major=mitocloud_major,
                                 mitocloud_median=mitocloud_median,
                                 mitocloud_minor=mitocloud_minor)
    
    savedir = Path(r"G:\My Drive\Academic\PhD\HeLa\synthetic")
    ROI_name = f"Hela_{nuc_A}_{nuc_B}_{nuc_C} \
                N-{N_mito}_a-{a_params[0]}-{a_params[1]}_b-{b_params[0]}- \
                {b_params[1]}_c-{c_params[0]}-{c_params[1]}"
    
    nuc_path = savedir / f"{ROI_name}_Nucleus.mat"
    mito_path = savedir / f"{ROI_name}_Mitochondria.mat"
    
    hdf5storage.savemat(str(nuc_path), {"Hela_nuclei": mitos.astype(np.uint32)},
                        format="7.3", matlab_compatible=True, compress=True)
    
    hdf5storage.savemat(str(mito_path), {"Hela_mito": mitos.astype(np.uint32)},
                        format="7.3", matlab_compatible=True, compress=True)