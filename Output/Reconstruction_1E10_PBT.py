"""
Last modified on Wed 24 Jun 2026
@author: Maria Perez-Lara, University College London, University of Warwick

Purpose: Execute the analysis and reconstruction of the Compton scattering data with high stats (10 sims 1E9 each)

We define the true data to be CZT camera output having:
- Ability to find coincident hits coming from the same gamma track
- Perfect energy and spatial resolution
- If drop_faulty is set to true, also the ability to drop backscatters (e.g. compt-phot-compt)

The realistic camera output therefore has:
- Coincident hits corresponding to the same event ID (but no individual track or particle info)
- Finite spatial resolution (500 micron pitch, no depth resolution)
- Discrimination from events producing more than one cluster in a single stage

NOTE: The number of faulty events due to backscattering drops significantly when you use solely triple coincidences.
For the future: either only use 3-stage coincidences or have time resolution between stages to build a corrected cone.
"""
from ComptCamFunctions import (
    get_position_matrix,
    get_cones,
    simple_back_projection,
    stochastic_origin_ensemble,
    model_gibbs_sampler,
    model_marginal_sampler,
    GRF_model_marginal_sampler,
    gaussian_prior,
    get_prior_mean_sd,
    get_range_sigmoid,
    SOE_median_of_means,
    get_hist_data,
    counts_from_positions,
    distal_edge_index,
    draw_from_prior,
    get_A_from_cones
)

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from mpl_toolkits.axes_grid1 import make_axes_locatable
from emcee.autocorr import integrated_time


k = 1  # empirical
Xbins = 100
Ybins = 50
Zbins = 1  # only 2D for now
Xbins_hist = 100
Ybins_hist = 50
xmin = -100  # mm
xmax = 100  # mm
ymin = -25  # mm
ymax = 25  # mm
zmin = -200
zmax = -200
r = get_position_matrix(Xbins, Ybins, Zbins, xmin, xmax, ymin, ymax, zmin, zmax)
slice_num = int(Zbins / 2)
gauss = gaussian_prior(Xbins, Ybins, Zbins, sigma_y=0.5, sigma_z=0.5)
process_realistic = True
use_median_of_means = False
proton_energies = [119]
proton_energy_test = 124
n_events_to_move = 3000
n_soe_iterations = 100000
n_sample_iterations = 200000


output_subdir = "PBT DATASETS/"

# ------------------ Read ground truth histogram
rootfile_path = output_subdir + f"pbt_merged_{proton_energy_test}MeV_hists.root"
hist_names = {
    "BraggPeak": 1,  # 1D
    "Gamma2MeV": 2,  # 2D
    "Gamma4MeV": 2,
    "Gamma5MeV": 2,
    "Gamma6MeV": 2,
     "TotalGammas": 2,
}
hist_data = get_hist_data(rootfile_path, hist_names)
values, xedges, yedges = hist_data["Gamma4MeV"]

values_list = []

for energy in proton_energies:
    rootfile_path = output_subdir + f"pbt_merged_{energy}MeV_hists.root"
    hist_names = {
        "BraggPeak": 1,  # 1D
        "Gamma2MeV": 2,  # 2D
        "Gamma4MeV": 2,
        "Gamma5MeV": 2,
        "Gamma6MeV": 2,
        "TotalGammas": 2,
    }
    hist_data_ref = get_hist_data(rootfile_path, hist_names)
    values_ref, xedges_ref, yedges_ref = hist_data_ref["Gamma4MeV"]
    values_list.append(values_ref.copy())


lambda_values = values_list[0]

#prior_mean, prior_sd = get_prior_mean_sd(values_list, Xbins, Ybins, Zbins,
#                                          Xbins_hist, Ybins_hist, xmin, xmax,
#                                          ymin, ymax, zmin, zmax)

print(len(values_list))
##
#plt.figure()
#plt.imshow(prior_sd[..., slice_num].T, cmap='gnuplot', extent=[-xmax, -xmin, ymin, ymax], origin='lower')
#cb = plt.colorbar(orientation='horizontal')
#cb.set_label(r'$\sigma_V$ (log counts)', labelpad=15)
#plt.ylabel("Y (mm)")
#plt.xlabel("X (mm)")
#plt.tight_layout()
#plt.title("Prior Log Count Standard Deviation", fontweight='bold')
#plt.show()

# ------------------- Read compt cam data
if process_realistic:
    file_path = output_subdir + f"realData_pbt_merged_{proton_energy_test}MeV_comptcam.csv"
    on = 'cm'
else:
    file_path = output_subdir + f"idealData_pbt_merged_{proton_energy_test}MeV_comptcam.csv"
    on = 'pos'

df = pd.read_csv(file_path)

df = df[(df['initEnergy'] >= 4.2) & (df["initEnergy"] < 4.6)]



# ---- Reconstructions -------
cones = get_cones(df, r, k, on=on)

A = get_A_from_cones(cones, Xbins, Ybins, Zbins)

SBP = simple_back_projection(Xbins, Ybins, Zbins, cones)

plt.figure()
plt.imshow(SBP[:, :, slice_num].T, cmap='gnuplot', extent=[-xmax, -xmin, ymin, ymax], origin='lower')
cb = plt.colorbar(orientation='horizontal')
cb.set_label(r'$N_\gamma$ (counts)', labelpad=15)
plt.xlabel("X (mm)")
plt.ylabel("Y (mm)")
plt.tight_layout()
plt.title("SBP", fontweight='bold')
plt.show()

if use_median_of_means:
    SOE = SOE_median_of_means(cones, Xbins, Ybins, Zbins, 10, n_events_to_move, n_soe_iterations, gauss)
else:
    SOE_chain, SOE_positions = stochastic_origin_ensemble(cones, Xbins, Ybins, Zbins, n_events_to_move, n_soe_iterations, gauss)
    SOE = np.mean(SOE_chain, axis=0)

ref_chain, ref_shift = model_gibbs_sampler(cones, Xbins, Ybins, Zbins, Xbins_hist, Ybins_hist, n_events_to_move, n_sample_iterations,
                                                lambda_values, xmin, xmax, ymin, ymax, zmin, zmax, beta = 0.001)

ref_chain2, ref_shift = model_gibbs_sampler(cones, Xbins, Ybins, Zbins, Xbins_hist, Ybins_hist, n_events_to_move, n_sample_iterations,
                                                lambda_values, xmin, xmax, ymin, ymax, zmin, zmax, beta = 0.001)




#ref_chain = model_gibbs_sampler(cones, Xbins, Ybins, Zbins, n_events_to_move, n_sample_iterations,
#                                lambda_values, xmin, xmax, ymin, ymax, zmin, zmax, beta = 0.01)




#ref_chain_2 = model_marginal_sampler(cones, Xbins, Ybins, Zbins, n_events_to_move, n_sample_iterations,
#                                    lambda_values, xmin, xmax, ymin, ymax, zmin, zmax, beta = 0.01)


#prior_draws = draw_from_prior(cones, Xbins, Ybins, Zbins, Xbins_hist, Ybins_hist, n_events_to_move, n_soe_iterations, values_120, xmin, xmax, ymin, ymax, zmin, zmax, 10)


ref_profiles = counts_from_positions(ref_chain, Xbins, Ybins, Zbins)


ref_profiles_2 = counts_from_positions(ref_chain, Xbins, Ybins, Zbins)

ref_mean = np.mean(ref_profiles, axis = 0)

# plt.figure()
# plt.imshow(SOE[:, :, slice_num].T, cmap='inferno',
#                   extent=[xmin, xmax, ymin, ymax], origin='lower')
# cb = plt.colorbar(orientation='horizontal')
# cb.set_label(r'Average $N_\gamma$', labelpad=15)
# plt.xlabel("X (mm)")
# plt.ylabel("Y (mm)")
# plt.tight_layout()
# plt.title("SOE", fontweight='bold')
# plt.show()

# --------------------- Results ---------------------------------------
x_hist = np.linspace(xmin + 100, xmax + 100, Xbins_hist)

x = np.linspace(xmin + 100, xmax + 100, Xbins)

f, ax = plt.subplots(2, 3, figsize=(15, 8))

# --- Top row: images with tightly-fitted colorbars ---
im1 = ax[0, 0].imshow(
    values.T,
    extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]],
    origin='lower',
    cmap='inferno'
)
div1 = make_axes_locatable(ax[0, 0])
cax1 = div1.append_axes("right", size="5%", pad=0.05)
cb1 = f.colorbar(im1, cax=cax1)
cb1.set_label(r'$N_\gamma$', labelpad=15)
ax[0, 0].set_xlabel("X (mm)")
ax[0, 0].set_ylabel("Y (mm)")
ax[0, 0].set_title("Ground truth", fontweight='bold')

im2 = ax[0, 1].imshow(
    SOE[:, :, slice_num].T,
    cmap='inferno',
    extent=[xmin, xmax, ymin, ymax],
    origin='lower'
)
div2 = make_axes_locatable(ax[0, 1])
cax2 = div2.append_axes("right", size="5%", pad=0.05)
cb2 = f.colorbar(im2, cax=cax2)
cb2.set_label(r'Average $N_\gamma$', labelpad=15)
ax[0, 1].set_xlabel("X (mm)")
ax[0, 1].set_ylabel("Y (mm)")
ax[0, 1].set_title("SOE", fontweight='bold')

im3 = ax[0, 2].imshow(
    ref_mean[:, :, slice_num].T,
    cmap='inferno',
    extent=[xmin, xmax, ymin, ymax],
    origin='lower'
)
div3 = make_axes_locatable(ax[0, 2])
cax3 = div3.append_axes("right", size="5%", pad=0.05)
cb3 = f.colorbar(im3, cax=cax3)
cb3.set_label(r'Average $N_\gamma$', labelpad=15)
ax[0, 2].set_xlabel("X (mm)")
ax[0, 2].set_ylabel("Y (mm)")
ax[0, 2].set_title("Proposed Model", fontweight='bold')

# --- Bottom row: line plots, with invisible spacer axes to match top-row width ---
ax[1, 0].plot(x_hist, np.sum(values.T, axis=0))
ax[1, 0].set_xlabel("Depth (mm)")
ax[1, 0].set_ylabel(r'Summed value over Y in ROI')
div4 = make_axes_locatable(ax[1, 0])
cax4 = div4.append_axes("right", size="5%", pad=0.05)
cax4.axis("off")

ax[1,1].plot(x, np.sum(np.asarray(SOE_chain)[n_soe_iterations // 10 :: n_soe_iterations // 100, :, 15:35, slice_num], axis = 2).T, color = "steelblue", alpha = 0.01)
ax[1, 1].step(x, np.mean(np.sum(np.asarray(SOE_chain)[n_soe_iterations // 10 :, :, 15:35, slice_num], axis = 2), axis = 0), color = "black")
ax[1, 1].set_xlabel("Depth (mm)")
ax[1, 1].set_ylabel(r'Summed value over Y in ROI')
div5 = make_axes_locatable(ax[1, 1])
cax5 = div5.append_axes("right", size="5%", pad=0.05)
cax5.axis("off")

ax[1, 2].plot(x, np.sum(ref_profiles[n_sample_iterations // 10 :: n_sample_iterations // 100, :, 15:35, slice_num], axis = 2).T, color = "steelblue", alpha = 0.01)
ax[1, 2].step(x, np.mean(np.sum(ref_profiles[n_sample_iterations // 10:, :, 15:35, slice_num], axis = 2), axis = 0), color = "black")
ax[1, 2].set_xlabel("Depth (mm)")
ax[1, 2].set_ylabel(r'Summed value over Y in ROI')
div6 = make_axes_locatable(ax[1, 2])
cax6 = div6.append_axes("right", size="5%", pad=0.05)
cax6.axis("off")

f.tight_layout()
f.suptitle("Reconstructions from Realistic Data", fontsize = 25)
f.supxlabel(f"True Energy = {proton_energy_test}, Reference Energy = {proton_energies[0]}, Useable Detector Events = {len(cones)}", y = -0.07, fontsize = 20)
plt.show()



#plt.figure()
#plt.plot(np.array(ref_shift)[100:, 0])
#plt.show()


#Calculate 90% distal edge

ref_profiles_x = np.sum(ref_profiles[:,2:98,2:48], axis = (2,3))

ref_profiles_x_2 = np.sum(ref_profiles_2[:,2:98,2:48], axis = (2,3))

soe_profiles_x = np.sum(np.asarray(SOE_chain)[:,2:98,2:48], axis = (2,3))

x_marginal_test = np.sum(values, axis = 1)

x_marginal_prior = np.sum(lambda_values, axis = 1)

peak = distal_edge_index(x_marginal_test, q=0.8)

peak_prior = distal_edge_index(x_marginal_prior, q=0.8)


#prior_peaks = xmin + 100 + np.asarray(prior_draws) *  (xmax - xmin) / Xbins

ref_peaks = xmin + 102 + distal_edge_index(ref_profiles_x, q = 0.8) *  (xmax - xmin) / Xbins

ref_peaks_2 = xmin + 102 + distal_edge_index(ref_profiles_x_2, q = 0.8) *  (xmax - xmin) / Xbins


soe_peaks = xmin + 102 + distal_edge_index(soe_profiles_x, q= 0.8) *  (xmax - xmin) / Xbins

ref_peaks = ref_peaks[n_sample_iterations // 10 : , ]

ref_peaks_2 = ref_peaks[n_sample_iterations // 10 : , ]


soe_peaks = soe_peaks[n_soe_iterations // 10 : , ]


ref_peaks.shape

plt.figure()
plt.axvline(x_hist[peak_prior], linestyle="solid", color = "grey", label = "Prior Reference")
plt.axvline(x_hist[peak], linestyle="dashed", color = "black", label = "Ground Truth")
plt.hist(ref_peaks, color="darkblue", bins = x, label= "Proposed Model", alpha = 0.5, density=True)
plt.hist(ref_peaks, color="steelblue", bins = x, alpha = 0.5, density=True)
plt.hist(soe_peaks, color="salmon", bins = x, label= "SOE", alpha = 0.5,density=True)
plt.suptitle("Histogram of 80% Distal Edge, Realistic Data")
plt.title(f"True Energy = {proton_energy_test}MeV, Reference Energy = {proton_energies[0]}MeV, Useable Detector Events = {len(cones)}", y = -0.22, x = 0.47, fontsize = 9)
plt.xlabel("Length (mm)")
plt.legend()
plt.show()


soe_ess = n_soe_iterations / integrated_time(soe_peaks, quiet = True)[0]

ref_ess = n_sample_iterations / integrated_time(ref_peaks, quiet = True)[0]

print(f"SOE Edge Location Effective Sample Size: {soe_ess:.0f}")
print(f"Our Model Edge Location Effective Sample Size: {ref_ess:.0f}")


prop_range = np.quantile(ref_peaks, [0.025, 0.975])

soe_range = np.quantile(soe_peaks, [0.025, 0.975])

print(f"True Value: {x_hist[peak]:.0f} mm")
print(f"Proposed model 95% credible interval: [{prop_range[0]:.0f} mm , {prop_range[1]:.0f} mm]")
print(f"SOE 95% credible interval: [{soe_range[0]:.0f} mm, {soe_range[1]:.0f} mm]")

x_hist[peak]
x_hist

soe_ess

integrated_time(ref_peaks, quiet=True)
