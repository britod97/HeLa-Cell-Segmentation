# -*- coding: utf-8 -*-
"""
Created on Tue Oct 13 15:19:15 2026

@author: brito
"""

import os
from pathlib import Path
workdir = Path(r"E:\HeLa\HeLa-Cell-Segmentation\Code")
os.chdir(workdir)

# import scipy.io 
import hela_utils
import numpy as np
import matplotlib.pyplot as plt
import time
import perturb_utils
from tqdm import tqdm
from scipy.io import savemat
import shutil



def ROI_name(mat_volume_filename):
    return '_'.join(mat_volume_filename.split('_')[:-1])


# os.makedirs(savedir, exist_ok=True)

# spacing = (10,10,50)
spacing = (1,1,5)

perturbations_dir = Path(r"E:\HeLa\Data\EMPIAR-10094\Perturbations/mitochondria-scaling")
    

original_dir = Path(r"E:\HeLa\Data\EMPIAR-10094\Matlab")
files = os.listdir(original_dir)

ROIs = np.unique([ROI_name(filename) for filename in files if filename.endswith(".mat")])

# ROIs = ['Hela_ROI_07_30_7395_5114_161',
#         'Hela_ROI_08_30_6001_6460_221',
#         ]

for factor in [1.3, 1.2, 0.8, 0.7]:
    savedir = perturbations_dir / f"mitochondria-scaling-{factor}"
    # savedir = savedir_parent / f"{factor}"
    os.makedirs(savedir, exist_ok=True)
    
    for ROI in tqdm(ROIs):
        t0 = time.time()
        mitochondria = hela_utils.load_MAT_file(original_dir / (ROI+"_Mitochondria.mat"),
                                            "mitochondria")
        t1 = time.time()
        print(f"Loaded Mito. Time taken: {np.round(t1-t0,2)}s")
        
        cell = hela_utils.load_MAT_file(original_dir/ (ROI+"_Cell.mat"),
                                                "Hela_cell")
        t2 = time.time()
        print(f"Loaded Cell. Time taken: {np.round(t2-t1,2)}s")
        
        nucleus = hela_utils.load_MAT_file(original_dir / (ROI+"_Nuclei.mat"),
                                                "Hela_nuclei")
        t3 = time.time()
        print(f"Loaded Nuc. Time taken: {np.round(t3-t2,2)}s")
        
        scaled = perturb_utils.scale_mitochondria(mitochondria, cell, nucleus, factor)
        t4 = time.time()
        print(f"Scaled mitochondria. Time taken: {np.round(t4-t3,2)}s")
        
        
        savefile = f"{ROI[:11]}_mitochondria-scaling-{factor}_Mitochondria.mat"
        savemat(savedir/savefile, {"mitochondria":scaled}, do_compression=True)
        
        t5 = time.time()
        print(f"Saved. Total time taken: {np.round(t5-t0, 2)}")
        

        
        src_cell = original_dir / f"{ROI}_Cell.mat"
        dst_cell = savedir / f"{ROI[:11]}_mitochondria-scaling-{factor}_Cell.mat"
        shutil.copy2(src_cell, dst_cell)

        src_nuc = original_dir / f"{ROI}_Nuclei.mat"
        dst_nuc = savedir / f"{ROI[:11]}_mitochondria-scaling-{factor}_Nuclei.mat"
        shutil.copy2(src_nuc, dst_nuc)
        
        t6 = time.time()
        print(f"Copied Cell and Nucleus. Time taken: {np.round(t6-t5, 2)}")
    