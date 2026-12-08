# -*- coding: utf-8 -*-
"""
Created on Wed Nov 18 13:19:00 2026

@author: brito
"""

from pathlib import Path
import os
work_dir = Path(r"D:\GitHub Repos\HeLa-Cell-Segmentation\Code")
os.chdir(work_dir)

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import colors

import hela_utils
from morphology_comparisons import compute_cell_summary
from morphology_comparisons import flag_feature_outliers
from morphology_comparisons import flag_multivariate_outliers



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

    # Settings for the rose plots
    angle = 'centroid_angle'   # change to 'surface_angle' if needed
    n_bins = 9
    bar_width = 1
    normalised_heights = True

    noise_levels = sorted(cell_summary["noise_level"].unique())
    ROI_IDs = sorted(cell_summary["ROI_ID"].unique())

    N_noise_levels = len(noise_levels)
    N_ROIs = len(ROI_IDs)

    # squeeze=False so ax is always 2D, even if there is only 1 row or column
    fig, ax = plt.subplots(N_noise_levels, N_ROIs+1, figsize=(10, 10),
                           subplot_kw={'projection': 'polar'}, squeeze=False)

    # Coloring (same for every plot so they can be compared)
    norm = colors.Normalize(vmin=0, vmax=0.4)
    cmap = plt.cm.jet

    for i, noise in enumerate(noise_levels):
        # All noise levels going down
        for j, roi_id in enumerate(ROI_IDs):
            current_ax = ax[i, j]

            # Get the mitochondria for this ROI at this noise level
            subset = mito_data[(mito_data["noise_level"] == noise) &
                               (mito_data["ROI_ID"] == roi_id)]

            # Skip if this combination doesn't exist (e.g. failed segmentation)
            if len(subset) == 0:
                current_ax.axis('off')
                continue

            hist = np.histogram(subset[angle], bins=n_bins, range=(0, np.pi))

            radii = hist[0]
            if normalised_heights:
                radii = radii / np.sum(radii)

            theta = [(hist[1][k] + hist[1][k + 1]) / 2 for k in range(len(hist[1]) - 1)]
            width = bar_width * (np.pi / n_bins)

            C = cmap(norm(radii))

            current_ax.bar(theta, radii, width=width, bottom=0.0,
                           color=C, alpha=1, edgecolor='k', lw=1, zorder=10)

            current_ax.set_thetalim(0, np.pi)
            current_ax.set_ylim(0, 0.4)
            current_ax.set_xticks([0, np.pi / 2, np.pi])
            current_ax.set_xticklabels(['0', 'π/2', 'π'])
            current_ax.set_yticks([0.2, 0.4])
            current_ax.tick_params(axis='both', labelsize=8)
            current_ax.grid('both', lw=1, zorder=-10, alpha=0.8)

            # Column titles on the top row only
            if i == 0:
                current_ax.set_title(roi_id, fontsize=12, pad=15)

            # Row labels on the first column only
            if j == 0:
                current_ax.set_ylabel(f'noise {noise}', fontsize=12, labelpad=25)
                
        # Plot the aggregated data (all ROIs) on the far-right column
        current_ax = ax[i, N_ROIs]
        hist = np.histogram(mito_data[mito_data["noise_level"] == noise][angle], bins=n_bins, range=(0, np.pi))

        radii = hist[0]
        if normalised_heights:
            radii = radii / np.sum(radii)

        theta = [(hist[1][k] + hist[1][k + 1]) / 2 for k in range(len(hist[1]) - 1)]
        width = bar_width * (np.pi / n_bins)

        C = cmap(norm(radii))

        current_ax.bar(theta, radii, width=width, bottom=0.0,
                       color=C, alpha=1, edgecolor='k', lw=1, zorder=10)

        current_ax.set_thetalim(0, np.pi)
        current_ax.set_ylim(0, 0.4)
        current_ax.set_xticks([0, np.pi / 2, np.pi])
        current_ax.set_xticklabels(['0', 'π/2', 'π'])
        current_ax.set_yticks([0.2, 0.4])
        current_ax.tick_params(axis='both', labelsize=8)
        current_ax.grid('both', lw=1, zorder=-10, alpha=0.8)

        # Column titles on the top row only
        if i == 0:
            current_ax.set_title("All Mitochondria", fontsize=12, pad=15)
        
        

    fig.suptitle(f'{angle} of mitochondria by ROI and noise level', fontsize=14)

    # One shared colorbar for the whole figure
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    fig.subplots_adjust(right=0.88)
    cbar_ax = fig.add_axes([0.92, 0.25, 0.02, 0.5])
    cbar = fig.colorbar(sm, cax=cbar_ax)
    cbar.set_label('Normalised Frequency', rotation=270, labelpad=15)

    figure_dir = data_dir.parent / 'Figures'
    figure_dir.mkdir(parents=True, exist_ok=True)
    plt.savefig(f'{figure_dir}/rose_noise_grid_{angle}.pdf')
    plt.savefig(f'{figure_dir}/rose_noise_grid_{angle}.png', dpi=300,
                bbox_inches='tight', transparent=True)
    plt.show()
    