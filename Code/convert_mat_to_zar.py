# -*- coding: utf-8 -*-
import os
from pathlib import Path
# os.chdir(r"E:\HeLa\HeLa-Cell-Segmentation\Code")
os.chdir(r"D:\GitHub Repos\HeLa-Cell-Segmentation")

import scipy.io
import numpy as np
from tqdm import tqdm
import h5py
import zarr
from numcodecs import Blosc

# Location of .mat files
# matlab_dir = Path(r"E:\HeLa\Data\EMPIAR-10094\Noisy\Matlab\Hela_ROI_08_30_6001_6460_221")
matlab_dir = Path(r"D:\GitHub Repos\HeLa_Cell_Data\EMPIAR-10094\Noisy\Matlab")

# Location to place .zarr files
zarr_dir = Path(r"D:\GitHub Repos\HeLa_Cell_Data\EMPIAR-10094\Noisy\Zarr")
zarr_dir.mkdir(parents=True, exist_ok=True)

compressor = Blosc(cname='zstd', clevel=7, shuffle=Blosc.BITSHUFFLE)

# ROIs = np.unique(['_'.join(ROI.split('.')[0].split('_')[:-1])
#         for ROI in os.listdir(matlab_dir)])

ROIs = os.listdir(matlab_dir)

# ROI = "ROI_26"
VALID_NOISE = {"175", "200"}   # noise level suffixes


def load_volume(file_path):
    """Return (volume, key). Works for v7.3 (HDF5) and older .mat files.
    The file contains a single volume, so the variable name is auto-detected."""
    try:
        with h5py.File(file_path, 'r') as f:
            # keep only real datasets (skip '#refs#' etc.), pick the largest
            cands = [k for k, v in f.items()
                     if isinstance(v, h5py.Dataset) and not k.startswith('#') and v.ndim >= 3]
            if not cands:
                raise ValueError(f"No 3D dataset found (keys: {list(f.keys())})")
            key = max(cands, key=lambda k: f[k].size)
            vol = f[key][()]
        # h5py reads MATLAB arrays with reversed axes
        vol = np.transpose(vol, tuple(range(vol.ndim - 1, -1, -1)))
        return vol, key
    except (OSError, NotImplementedError):
        pass  # not HDF5 -> fall back to scipy

    mat = scipy.io.loadmat(file_path)
    cands = [k for k, v in mat.items()
             if not k.startswith('__') and isinstance(v, np.ndarray) and v.ndim >= 3]
    if not cands:
        raise ValueError(f"No 3D array found (keys: {list(mat.keys())})")
    key = max(cands, key=lambda k: mat[k].size)
    return mat[key], key


for ROI in ROIs:
    matlab_ROI_dir = matlab_dir / ROI
    ROI_id = ROI[5:11]
    print(' ___________________________________________________')
    print(matlab_ROI_dir)
    for mat_file in tqdm(sorted(os.listdir(matlab_ROI_dir))):
        if not mat_file.endswith('.mat') or ROI_id not in mat_file:
            continue
        
        stem = Path(mat_file).stem
        noise = stem.split('_')[-2]
        if noise not in VALID_NOISE:
            print(f"Skipping {mat_file}: unexpected noise suffix '{noise}'")
            continue
    
        if os.path.exists(zarr_dir / (str(stem)+".zarr") ):
            print(f"Skipping {mat_file}: already converted to Zarr.")
            continue
    
        file_path = matlab_ROI_dir / mat_file
        try:
            dset, key = load_volume(file_path)
        except Exception as e:
            print(f"Could not read {file_path}: {e}")
            continue
    
        if dset.dtype == bool:
            dset = dset.astype(np.uint8)
        print(f"Loaded {mat_file} (var='{key}', shape={dset.shape}, dtype={dset.dtype}, noise={noise})")
    
        z1 = zarr.open(
            str(zarr_dir / f"{stem}.zarr"),
            mode='w',
            shape=dset.shape,
            chunks=(10, 256, 256),
            dtype=dset.dtype,
            compressor=compressor,
            zarr_format=2
        )
    
        # Copy in blocks of 10 slices (matches the chunk size along axis 0)
        for i in range(0, dset.shape[0], 10):
            z1[i:i + 10] = dset[i:i + 10]