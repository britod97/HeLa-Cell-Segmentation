# -*- coding: utf-8 -*-
"""
Created on Tue Dec  1 15:20:14 2026

@author: brito
"""

from pathlib import Path
import os
work_dir = Path(r"D:\GitHub Repos\HeLa-Cell-Segmentation\Code")
os.chdir(work_dir)

import hela_utils
import matplotlib.pyplot as plt
from plots.morphology_comparisons import compute_cell_summary



if __name__ == "__main__":
    # New Data
    data_dir = Path(r"D:\GitHub Repos\HeLa_Cell_Data\EMPIAR-10094\Noisy\GeneratedData")
    mitochondria_dir = Path(f'{data_dir}/mitochondria_props_isotropic')
    nucleus_data_path = Path(f'{data_dir}/nucleus_props_isotropic/nucleus_properties.csv')
    
    mito_data, nucleus_data = hela_utils.load_mito_data(mitochondria_dir, nucleus_data_path)
    
    cell_summary = compute_cell_summary(mito_data, nucleus_data)
    
    cell_summary["ROI_ID"] = cell_summary["ROI"].str[:6]
    cell_summary["noise_level"] = cell_summary["ROI"].str[-3:]

    # Same split for the mito data so we can find the right rows later
    mito_data["ROI_ID"] = mito_data["ROI"].str[:6]
    mito_data["noise_level"] = mito_data["ROI"].str[-3:]
    
    noise_levels = sorted(cell_summary["noise_level"].unique())
    ROI_IDs = sorted(cell_summary["ROI_ID"].unique())

    N_noise_levels = len(noise_levels)
    N_ROIs = len(ROI_IDs)
    
    for column in ["mito_count", "nucleus_volume", "W_i20"]:
        fig, ax = plt.subplots(figsize=(10,5))
        for j, roi_id in enumerate(ROI_IDs):
            # subset = mito_data[(mito_data["noise_level"] == noise) &
            #                    (mito_data["ROI_ID"] == roi_id)]
            
            id_summary = cell_summary[cell_summary["ROI_ID"] == roi_id]
            
            
            id_summary.plot("noise_level", column, ax=ax, label=roi_id)
            
        ax.set_xticks([0,1,2,3,4,5,6])#,7,8])
        ax.set_xticklabels(['0.0', '0.25', '0.5', '0.75',
                            '1.0', '1.25', '1.5'])#, '1.75', '2.0'])
        
        ax.set_ylabel(column)