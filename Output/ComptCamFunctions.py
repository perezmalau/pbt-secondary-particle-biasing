"""
Last modified on Fri 8 May 2026
@author: Maria Perez-Lara, University College London, University of Warwick

Purpose: Read out 2 stage and 3 stage compton cam data,
taking into account different geometries for scatterer and absorber
"""

import pandas as pd
import numpy as np
import progressbar
import random
import time
import uproot4
import gstools as gs
from sklearn.cluster import DBSCAN
from scipy.optimize import curve_fit
from scipy.interpolate import RegularGridInterpolator
from scipy.stats import norm
from scipy.sparse import csr_matrix

# import sys

# ------------------------------------------------------
# ------------ PREPROCESSING FUNCTIONS -----------------
# ------------------------------------------------------

# careful after implementing this!! Works for the detector that is facing the source (absorber)
# As the scatterer is backwards, x axis is mirrored, then change the flip flag to true
# Needs N pixels and pitch of the detector in mm
# Default values based on 3x3 HEXITEC detector array (40x40 pixels and 500 micron pitch each)
def pixel_to_coordinate(i, j, Npix, pitch, flip=False):
    if flip:
        x = pitch * ((Npix-1)/2 - i)
    else:
        x = pitch * (i - (Npix-1)/2)
    y = pitch * (j - (Npix-1)/2)
    return x, y

# Perform a DBSCAN clustering algorithm in a given hexitec file
def cluster_df(df_hex, on='EventID'):
    df = df_hex.copy()
    scale = np.array([0.5, 0.5, 2.0])
    X = scale * df[['Xpix', 'Ypix', on]].values
    scan = DBSCAN(eps=1.5, min_samples=1).fit(X)
    df['ClusterID'] = scan.labels_
    df_clustered = []
    groups = df.groupby('ClusterID')
    # print("Clustering...")
    # bar = progressbar.ProgressBar(maxval=len(groups), widgets=[progressbar.Bar('=', '[', ']'), ' ',
    #                                                            progressbar.Percentage()])
    # bar.start()

    for i, (_, group) in enumerate(groups):
        Edep_group = group['Edep'].sum()
        weighted_coords = np.average(group[['Xpix', 'Ypix']].values, axis=0, weights=group['Edep'])
        Xpix_cm, Ypix_cm = np.round(weighted_coords).astype(int)
        group['Xcm'] = Xpix_cm
        group['Ycm'] = Ypix_cm
        group['Etot'] = Edep_group
        df_clustered.append(group)
    #     bar.update(i + 1)
    # bar.finish()
    df_clustered = pd.concat(df_clustered, ignore_index=True)
    # df_clustered = df_clustered.drop(columns=['ClusterID'])
    return df_clustered


# Filter only events that show E1+E2 = Esource
def energy_filter_mono(df1, df2, Esource, epsilon, category='EventID'):
    df1_first = df1.groupby(category).first()
    df2_first = df2.groupby(category).first()
    E0 = df1_first['Etot'] + df2_first['Etot']
    isPrompt = ((Esource - epsilon <= E0) & (E0 <= Esource + epsilon))
    useful_events = isPrompt[isPrompt].index.values
    filtered_hex1 = df1[df1[category].isin(useful_events)]
    filtered_hex2 = df2[df2[category].isin(useful_events)]
    return filtered_hex1, filtered_hex2


# Energy resolution function, returns resolution as a percentage of energy
def resolution(a, b, E):
    return a + (b*np.sqrt(E))

# Blurring function to account for energy resolution in geant4 data
# For S017: a=-4.348, b=1.097
#For S018: a=-2.836, b=0.853
def blur_energies(df_merged):
    dfb = df_merged.copy()
    energies1 = dfb['Etot_1'].values*1000
    resolutions1 = resolution(-4.348, 1.097, energies1)
    resolutions1[resolutions1 < 0] = 0
    blurred_energies1 = np.random.normal(energies1, resolutions1/2.355)
    energies2 = dfb['Etot_2'].values*1000
    resolutions2 = resolution(-2.836, 0.853, energies2)
    resolutions2[resolutions2 < 0] = 0
    blurred_energies2 = np.random.normal(energies2, resolutions2/2.355)
    dfb['Etot_1'] = blurred_energies1/1000
    dfb['Etot_2'] = blurred_energies2/ 1000
    return dfb

# Only keep events that have cluster sizes of less than pixlimit and only show a single cluster per event
def filter_by_clusters(df, pixlimit=10, groupby='EventID'):
    cluster_sizes = df.groupby(groupby)['ClusterID'].count()
    nclusters = df.groupby(groupby)['ClusterID'].nunique()
    eventInfo = pd.DataFrame({'ClusterSize': cluster_sizes, 'Nclusters': nclusters})
    keeper_events = eventInfo[(eventInfo['ClusterSize'] < pixlimit) & (eventInfo['Nclusters'] == 1)].index
    df_filt = df[df[groupby].isin(keeper_events)]
    df_first = df_filt.groupby('EventID').first()[['Xcm', 'Ycm', 'Etot']]
    return df_first


# ------------------------------------------------------
# ------------ 3-STAGE CAMERA FUNCTIONS ----------------
# ------------------------------------------------------

# For ideal data

# Remove events with more than one hit in ideal data
def filter_single_hits(df):   # Discard multiple interactions in a single laye
    counts = df[['EventID', 'TrackID']].value_counts()
    single = counts[counts == 1].index
    return df.set_index(['EventID', 'TrackID']).loc[single].reset_index()

# Label an event as genuine double/triple coincidence or faulty
# A faulty event in a 3-stage coincidence could be due to backscatter (e.g. compt-phot-compt)
# A faulty event in a 2-stage coincidence could be due to double compton or backscatter (phot-compt)
def classify_event(row):
    has_1 = pd.notna(row.get('Xpos_1'))
    has_2 = pd.notna(row.get('Xpos_2'))
    has_3 = pd.notna(row.get('Xpos_3'))

    stages_hit = has_1 + has_2 + has_3

    if stages_hit == 3:
        # If the first stages show absorption, there was a backscatter, not useful
        if row['Process_1'] == 'phot' or row['Process_2'] == 'phot':
            return 'Faulty'
        return 'TripleCoinc'

    elif stages_hit == 2:
        if has_1 and has_2:
            valid = row['Process_1'] == 'compt' and row['Process_2'] == 'phot'
        elif has_1 and has_3:
            valid = row['Process_1'] == 'compt' and row['Process_3'] == 'phot'
        elif has_2 and has_3:
            valid = row['Process_2'] == 'compt' and row['Process_3'] == 'phot'
        return 'DoubleCoinc' if valid else 'Faulty'

    return 'Faulty'  # single stage, shouldn't appear but just in case

# Obtain dataframe from ideal information from root file
def get_real_dataframe(root_filename, tree_name):
    with uproot4.open(root_filename) as f:
        tree = f[tree_name]
        df = tree.arrays(['EventID', 'TrackID', 'Xpos', 'Ypos', 'Zpos', 'Etot', 'Process'], library="pd")
        df['Process'] = df['Process'].astype(str)
        return df

# Merge ideal information from all 3 stages in a single dataframe using only single hit events
# Classifies coincidences as double, triple or faulty
def get_true_information(root_filename, drop_faulty=True, stages_hit=2):
    df1 = get_real_dataframe(root_filename, "G4S1TrueGammaInfo")
    df2 = get_real_dataframe(root_filename, "G4S2TrueGammaInfo")
    df3 = get_real_dataframe(root_filename, "G4S3TrueGammaInfo")

    df1_f = filter_single_hits(df1)
    df2_f = filter_single_hits(df2)
    df3_f = filter_single_hits(df3)

    merged = df1_f.merge(df2_f, on=['EventID', 'TrackID'], suffixes=('_1', '_2'), how='outer') \
        .merge(df3_f, on=['EventID', 'TrackID'], how='outer')
    merged.rename(columns={c: f'{c}_3' for c in df3_f.columns if c not in ['EventID', 'TrackID']}, inplace=True)
    # Count how many stages hit for each (EventID, TrackID)
    merged['NHits'] = (merged[[c for c in merged.columns if 'Xpos' in c]].notna().sum(axis=1))
    # Filter by number of stages hit
    merged = merged[merged['NHits'] >= stages_hit].reset_index(drop=True)
    merged['Classification'] = merged.apply(classify_event, axis=1)

    if drop_faulty:
        merged = merged[merged['Classification'] != 'Faulty']

    return merged.drop(['Classification', 'Process_1', 'Process_2', 'Process_3'], axis=1)

# For realistic detector data
# Obtain dataframe from measured information from root file
def get_measured_dataframe(root_filename, tree_name):
    with uproot4.open(root_filename) as f:
        tree = f[tree_name]
        df = tree.arrays(['EventID', 'Line', 'Col', 'Edep'], library="pd")
        df['Xpix'] = df['Col']
        df['Ypix'] = df['Line']
        df = df.drop(['Line', 'Col'], axis=1)
        return df.sort_values(by=['EventID'])

# Merge detector information from all 3 stages in a single dataframe
# performing cluster filtering and converting pixel to coordinates
def get_detector_information(rootfile, Npix=120, pitch=0.5, stages_hit=2, pixlimit=10):
    df1 = get_measured_dataframe(rootfile, "G4Sensor1Hits")
    df2 = get_measured_dataframe(rootfile, "G4Sensor2Hits")
    df3 = get_measured_dataframe(rootfile, "G4Sensor3Hits")
    df_hex1_clustered = cluster_df(df1)
    df_hex2_clustered = cluster_df(df2)
    df_hex3_clustered = cluster_df(df3)
    df1_filt = filter_by_clusters(df_hex1_clustered, pixlimit=pixlimit)
    df2_filt = filter_by_clusters(df_hex2_clustered, pixlimit=pixlimit)
    df3_filt = filter_by_clusters(df_hex3_clustered, pixlimit=pixlimit)
    merged = df1_filt.merge(df2_filt, on='EventID', suffixes=('_1', '_2'), how='outer') \
        .merge(df3_filt, on='EventID', how='outer')
    merged.rename(columns={c: f'{c}_3' for c in df3_filt.columns if c not in ['EventID']}, inplace=True)
    merged['stages_hit'] = (merged[[c for c in merged.columns if 'Xcm' in c]].notna().sum(axis=1))

    # Filter by number of stages hit
    df_all = merged[merged['stages_hit'] >= stages_hit].reset_index()
    df_all['Xcm_1'], df_all['Ycm_1'] = pixel_to_coordinate(df_all['Xcm_1'], df_all['Ycm_1'], Npix, pitch)
    df_all['Xcm_2'], df_all['Ycm_2'] = pixel_to_coordinate(df_all['Xcm_2'], df_all['Ycm_2'], Npix, pitch)
    df_all['Xcm_3'], df_all['Ycm_3'] = pixel_to_coordinate(df_all['Xcm_3'], df_all['Ycm_3'], Npix, pitch)
    return df_all.drop(['stages_hit'], axis=1)

# Incorporate energy resolution of the better 5 mm CZT detector into the simulated data
def blur_energies_3stage(df_merged, a=-2.836, b=0.853, fwhm_floor_keV=0.8):
    dfb = df_merged.copy()
    for col in ['Etot_1', 'Etot_2', 'Etot_3']:
        energies = dfb[col].values * 1000
        fwhm_keV = np.maximum(resolution(a, b, energies), fwhm_floor_keV)
        blurred_energies = np.random.normal(energies, fwhm_keV/2.355)
        dfb[col] = blurred_energies / 1000
    return dfb


# ------------------------------------------------------
# ------------ GAMMA FALLOFF FUNCTIONS ----------------
# ------------------------------------------------------

def sigmoid(x, A, k, x0, C):  # we want to find x0
    return A / (1 + np.exp(-k * (x - x0))) + C

def get_range_sigmoid(x, y, theo_range=1.34, window1=30., window2=30.):
    mask = (x >= theo_range-window1) & (x <= theo_range+window2)
    x_fit = x[mask]
    y_fit = y[mask]
    # Fit
    try:
        init_A = int(np.max(y) - np.min(y))
        init_C = int(np.min(y))
        popt, pcov = curve_fit(sigmoid, x_fit, y_fit, p0=[init_A, 1, theo_range, init_C], maxfev=5000)
        x0 = popt[2]
        x0_err = np.sqrt(pcov[2, 2])
    except(RuntimeError, ValueError):
        return np.nan, np.nan
    return x0, x0_err

# ------------------------------------------------------
# -------------- HISTOGRAM FUNCTIONS -------------------
# ------------------------------------------------------

def get_hist_data(rootfile, hist_names):
    """Reads to_numpy() output for each named histogram in one file."""
    file = uproot4.open(rootfile)
    data = {}
    for name in hist_names:
        h = file[name]
        data[name] = h.to_numpy()  # (values, edges...) tuple
    return data

def merge_hists(base_path, hist_names, n_files):
    """Sums each named histogram across n_files, keeping the first file's edges."""
    summed = {}   # name -> [values_sum, edge1, edge2, ...]

    for i in range(1, n_files + 1):
        rootfile = f"{base_path}_{i}.root"
        try:
            data = get_hist_data(rootfile, hist_names)
        except Exception as e:
            print(f"Warning: could not read {rootfile} ({e}), skipping.")
            continue

        for name, tup in data.items():
            vals, *edges = tup
            if name not in summed:
                summed[name] = [np.zeros_like(vals), *edges]  # init with edges from first file
            summed[name][0] += vals

    return summed

def get_comptcam_data(base_path,  n_files, low_energy=2, high_energy=7):
    """Reads ComptCam data from all files into a single dataframe."""
    all_ideal_dfs = []
    all_realistic_dfs = []
    n_read = 0
    for i in range(1, n_files + 1):
        rootfile = f"{base_path}_{i}.root"
        try:
            # ------- Ideal data -------
            df_true = get_true_information(rootfile, drop_faulty=True, stages_hit=3)
            df_true_cc = get_compton_scatters(df_true, on='pos').sort_values(by='EventID')
            df_true_ene = df_true_cc[(df_true_cc['initEnergy'] < high_energy) & (df_true_cc['initEnergy'] > low_energy)]
            all_ideal_dfs.append(df_true_ene)

            # ------- Realistic data -------
            df_measured = get_detector_information(rootfile, Npix=120, pitch=0.5, stages_hit=3, pixlimit=5)
            df_measured['Zcm_1'] = 2.5
            df_measured['Zcm_2'] = 31.5
            df_measured['Zcm_3'] = 60.5
            df_measured_blurred = blur_energies_3stage(df_measured)
            df_measured_cc = get_compton_scatters(df_measured_blurred, on='cm').sort_values(by='EventID')
            df_measured_ene = df_measured_cc[(df_measured_cc['initEnergy'] < high_energy) & (df_measured_cc['initEnergy'] > low_energy)]
            all_realistic_dfs.append(df_measured_ene)
            n_read += 1
        except Exception as e:
            print(f"Warning: could not read ComptCam data from {rootfile} ({e}), skipping.")
            continue

    print(f"  Merged ComptCam data from {n_read}/{n_files} files.")
    combined_df_ideal = pd.concat(all_ideal_dfs, ignore_index=True) if all_ideal_dfs else pd.DataFrame()
    combined_df_realistic = pd.concat(all_realistic_dfs, ignore_index=True) if all_realistic_dfs else pd.DataFrame()

    return combined_df_ideal, combined_df_realistic

def save_hists(summed, out_file):
    """Writes summed histograms to a new root file using uproot4's write support."""
    with uproot4.recreate(out_file) as f:
        for name, tup in summed.items():
            vals, *edges = tup
            # (values, edges...) matches np.histogram / np.histogram2d convention,
            # which uproot4 recognizes and writes as TH1D/TH2D.
            f[name] = tuple([vals, *edges])
    print(f"  Wrote {len(summed)} histograms to {out_file}")

def save_comptcam_data(df_ideal, df_realistic, out_file):
    """Writes ComptCam data to a new csv file."""
    df_ideal.to_csv("idealData_" + out_file, index=False)
    df_realistic.to_csv("realData_" + out_file, index=False)
    print(f"  Wrote ComptCam data to {out_file}")

# ------------------------------------------------------
# ------------ RECONSTRUCTION FUNCTIONS ----------------
# ------------------------------------------------------

# Get a position vector for each voxel in the imaging volume
def get_position_matrix(Xbins, Ybins, Zbins, xmin, xmax, ymin, ymax, zmin, zmax):
    x_positions = np.linspace(xmin, xmax, Xbins)
    y_positions = np.linspace(ymin, ymax, Ybins)
    z_positions = np.linspace(zmin, zmax, Zbins)
    X, Y, Z = np.meshgrid(x_positions, y_positions, z_positions, indexing='ij')
    position_matrix = np.stack([X, Y, Z], axis=-1)
    return position_matrix

# Build a gaussian prior in 3D space. X axis is constant, Y and Z axes are gaussian.
def gaussian_prior(Xbins, Ybins, Zbins, sigma_y, sigma_z, mean_y=0, mean_z=0):
    y = np.linspace(-3, 3, Ybins)
    z = np.linspace(-3, 3, Zbins)

    gaussian_y = (1 / np.sqrt(2 * np.pi * sigma_y**2)) * np.exp(-0.5 * ((y-mean_y)/sigma_y)**2)
    gaussian_z = (1 / np.sqrt(2 * np.pi * sigma_z**2)) * np.exp(-0.5 * ((z-mean_z)/sigma_z)**2)

    gaussian_2d = np.outer(gaussian_y, gaussian_z)

    array = np.tile(gaussian_2d[np.newaxis, :, :], (Xbins, 1, 1))
    return array

# get compton angles from detector information
def get_compton_angle(delta_E1, delta_E2, E0):
    m_electron=0.511
    E0 = np.where(E0 is None, delta_E1 + delta_E2, E0) # In case E0 is not provided assume full energy deposition
    Emax = E0 / (1 + (m_electron / (2 * E0)))
    cos_angle = 1 - m_electron * ((1 / (E0 - delta_E1)) - (1 / E0))
    # Mask out invalid rows (where delta_E1 >= Emax, or cos_angle out of [-1, 1])
    invalid = (delta_E1 >= Emax) | (cos_angle < -1) | (cos_angle > 1)
    angle = np.arccos(np.clip(cos_angle, -1, 1))
    return np.where(invalid, np.nan, angle)

# Function that finds the incoming photon energy in a 3 stage CC
# Find the initial kinetic energy of the particle from the first two energy deposits and second scattering angle
# Formula taken from S W Peterson et al 2010 Phys. Med. Biol. 55 6841
def initial_energy(delta_E1, delta_E2, angle_2):
    return delta_E1 + 0.5 * (delta_E2 + np.sqrt(delta_E2 ** 2 + (4 * (delta_E2 * 0.511) / (1 - np.cos(angle_2)))))

# Get the initial Compton angle for double or triple coincident data
# To get E0 from triple coincidences, I use the process described in S W Peterson et al 2010 Phys. Med. Biol. 55 6841
def get_compton_scatters(df, on='cm'):
    df_cc = df.copy()
    # Set masks to know the type of coincidences
    m1 = df_cc['Etot_1'].notna()
    m2 = df_cc['Etot_2'].notna()
    m3 = df_cc['Etot_3'].notna()
    # Classify as double or triple coincidence
    triple = m1 & m2 & m3
    double = (m1 & m2) | (m1 & m3) | (m2 & m3)
    # Initialise outputs
    df_cc['initEnergy'] = np.nan
    df_cc['comptAngle'] = np.nan
    # --- Case 1: Triple coincidences ---
    if triple.any():
        dE1 = df_cc.loc[triple, 'Etot_1']
        dE2 = df_cc.loc[triple, 'Etot_2']

        n1 = get_unit_vector(
            df_cc.loc[triple, 'X'+on+'_1'],
            df_cc.loc[triple, 'Y'+on+'_1'],
            df_cc.loc[triple, 'Z'+on+'_1'],
            df_cc.loc[triple, 'X'+on+'_2'],
            df_cc.loc[triple, 'Y'+on+'_2'],
            df_cc.loc[triple, 'Z'+on+'_2'],
        )
        n2 = get_unit_vector(
            df_cc.loc[triple, 'X'+on+'_2'],
            df_cc.loc[triple, 'Y'+on+'_2'],
            df_cc.loc[triple, 'Z'+on+'_2'],
            df_cc.loc[triple, 'X'+on+'_3'],
            df_cc.loc[triple, 'Y'+on+'_3'],
            df_cc.loc[triple, 'Z'+on+'_3'],
        )
        angles_2 = np.arccos(np.sum(n1 * n2, axis=0))
        E0 = initial_energy(dE1, dE2, angles_2)
        df_cc.loc[triple, 'initEnergy'] = E0
        df_cc.loc[triple, 'comptAngle'] = get_compton_angle(dE1, dE2, E0)
    # --- Case 2: Double coincidences ---
    if double.any():
        # Map energies in interaction order
        dE1 = df_cc['Etot_1'].where(m1, df_cc['Etot_2'])
        dE2 = df_cc['Etot_2'].where(m1 & m2, df_cc['Etot_3'])
        # Restrict to doubles only (exclude triples)
        dE1 = dE1[double & ~triple]
        dE2 = dE2[double & ~triple]
        # Assume full energy deposition
        E0 = dE1 + dE2
        df_cc.loc[double & ~triple, 'initEnergy'] = E0
        df_cc.loc[double & ~triple, 'comptAngle'] = get_compton_angle(dE1, dE2, E0)
    return df_cc.dropna(subset=['comptAngle'])


# Obtain a unit vector that points in the direction of two points (x1, y1, z1) and (x2, y2, z2)
def get_unit_vector(x1, y1, z1, x2, y2, z2):
    delta_x = x2 - x1
    delta_y = y2 - y1
    delta_z = z2 - z1
    magnitude = np.sqrt(delta_x ** 2 + delta_y ** 2 + delta_z ** 2)
    nx = delta_x / magnitude
    ny = delta_y / magnitude
    nz = delta_z / magnitude
    n = np.array([nx, ny, nz])
    return n

# x1, y1, z1 hit position in scatterer
# x2, y2, z2 hit position in absorber
# r is a set of positions in the image volume, already converted to cartesian
# k is a constant that determines the threshold (empirical)
# Returns the positions where the cone and the image volume intersect (allowing for a threshold)
# This is defined as proposed by Mundy and Herman (2011) https://aapm.onlinelibrary.wiley.com/doi/10.1118/1.3519873
def calculate_conical_surface(x1, y1, z1, x2, y2, z2, theta, r, k):
    # vectors and matrices
    r1 = np.array([x1, y1, z1])
    n = get_unit_vector(x1, y1, z1, x2, y2, z2)
    #  calculations
    diff = r - r1  # broadcast → (Y, X, Z, 3)
    dist = np.sqrt(np.sum(diff**2, axis=3))
    threshold = k * dist *np.sin(2*theta)
    # Cone equation terms
    dot = np.sum(diff * n, axis=3)
    norm_sq = np.sum(diff**2, axis=3)
    a = dot**2
    b = (np.cos(theta)**2) * norm_sq
    Strue = np.abs(b - a)  # solution matrix
    cone_positions = np.argwhere(Strue <= threshold)
    return  cone_positions

# Gets the cone positions for every event in a dataframe
def get_cones(df, r, k, on='pos'):
    t0 = time.time()

    good_events = 0
    cones = []

    bar = progressbar.ProgressBar(maxval=len(df), widgets=[progressbar.Bar('=', '[', ']'), ' ',
                                                           progressbar.Percentage()])
    bar.start()

    for i in range(len(df)):
        row = df.iloc[i]
        if np.isnan(row['X'+on+'_1']):
            x1, y1, z1 = row['X'+on+'_2'], row['Y'+on+'_2'], row['Z'+on+'_2']
            x2, y2, z2 = row['X'+on+'_3'], row['Y'+on+'_3'], row['Z'+on+'_3']
        else:
            x1, y1, z1 = row['X'+on+'_1'], row['Y'+on+'_1'], row['Z'+on+'_1']

            if np.isnan(row['X'+on+'_2']):
                x2, y2, z2 = row['X'+on+'_3'], row['Y'+on+'_3'], row['Z'+on+'_3']
            else:
                x2, y2, z2 = row['X'+on+'_2'], row['Y'+on+'_2'], row['Z'+on+'_2']
        theta = row['comptAngle']
        cone = calculate_conical_surface(x1, y1, z1, x2, y2, z2, theta, r, k)
        if cone.size == 0:
            continue
        else:
            cones.append(cone)
            good_events += 1
        bar.update(i + 1)
    bar.finish()

    print(f"Completion time {time.time() - t0:.2f} s")
    print(f"{good_events} out of {len(df)} events were successfully reconstructed.")
    return cones

def get_A_from_cones(cones, Xbins, Ybins, Zbins):
    rows = []
    cols = []


    for k, cone in enumerate(cones):
        inds = np.asarray(cone).T

        flat_inds = np.ravel_multi_index(
            inds,
            dims = (Xbins, Ybins, Zbins)
        )

        rows.extend(np.full(len(flat_inds), k))
        cols.extend(flat_inds)

    data = np.ones(len(rows))

    n_cones = len(cones)
    n_voxels = Xbins * Ybins * Zbins

    A = csr_matrix(
        (data, (rows, cols)),
        shape=(n_cones, n_voxels)
    ) 
    return(A)

# Obtain simple, unweighted backprojection image from cone calculation
def simple_back_projection(Xbins, Ybins, Zbins, cones):
    Stot = np.zeros([Xbins, Ybins, Zbins])
    for cone in cones:
        for pos in cone:
            Stot[pos[0], pos[1], pos[2]] += 1
    return Stot

# Performs stochastic origin ensemble reconstruction based on cone information
# Allows for incorporation of weighting using prior (i.e. gaussian or SBP)
# If percent_convergence is provided, the function may stop when the movement probability is below this value
def stochastic_origin_ensemble(cones, Xbins, Ybins, Zbins, N_events, N_soe,
                               weights=None, percent_convergence=None, alpha=1):
    t0 = time.time()
    probabilities = []
    all_SOEs = []
    positions = []

    # Set initial state of the SOE
    D = np.zeros([Xbins, Ybins, Zbins])
    old_positions = []
    for cone in cones:
        # we choose our first position within the current cone
        optimumPos = random.choice(cone)  # returns tuple for 3D position
        D[optimumPos[0], optimumPos[1], optimumPos[2]] += 1
        old_positions.append(optimumPos)
    all_SOEs.append(D.copy())
    # Main loop
    bar = progressbar.ProgressBar(maxval=N_soe, widgets=[progressbar.Bar('=', '[', ']'), ' ',
                                                         progressbar.Percentage()])
    bar.start()
    for j in range(N_soe):
        moves_performed = 0
        for i in range(N_events): # Loop over N events that are subject to movement per iteration
            k = random.randint(0, len(cones)-1)
            old_pos = old_positions[k]
            actual_cone = cones[k]
            new_pos = random.choice(actual_cone)  # get a random position within the cone of event k
            old_density = D[old_pos[0], old_pos[1], old_pos[2]]  # actual density at old position
            new_density = D[new_pos[0], new_pos[1], new_pos[2]]  # actual density at new position

            # Definition of priors
            if weights is not None: # If weights are provided, use them to define the prior
                old_w = weights[old_pos[0], old_pos[1], old_pos[2]]
                new_w = weights[new_pos[0], new_pos[1], new_pos[2]]
            else: # Otherwise, use flat prior
                old_w = 1
                new_w = 1
            if old_density > 0:
                ratio = ((new_density + alpha)/ old_density -1 + alpha) * (new_w / old_w)
            else:
                ratio = 1
            # acceptance_probability = min(1, ratio)
            if ratio >= random.uniform(0, 1):
                moves_performed += 1
                D[new_pos[0], new_pos[1], new_pos[2]] += 1  # update density value at new position
                D[old_pos[0], old_pos[1], old_pos[2]] -= 1  # update density value at old position
                old_positions[k] = new_pos  # update definition of old position

        positions.append(old_positions.copy())

        # Evaluate movement probability
        # TODO: incorporate notion of entropy as a means for convergence testing
        move_probability = 100*(moves_performed/N_events)
        probabilities.append(move_probability)
        if percent_convergence is not None:
            # break the loop if we reach a stable probability of acceptance, defined as a mean of <(percent_convergence)%
            # and a std < 1 for the last 500 iterations
            if j > 500:
                mean = np.mean(probabilities[j-500:j])
                std = np.std(probabilities[j-500:j])
                if (mean < percent_convergence) and (std < 1):
                    break

        all_SOEs.append(D.copy())
        bar.update(j + 1)
    bar.finish()

    print(f"Completion time {time.time() - t0:.2f} s")
    return all_SOEs, positions #, probabilities

# A Gibbs sampler for the posterior of the model using a referenc/error prior


# A Gibbs sampler for the posterior of the model using a referenc/error prior
def model_gibbs_sampler(cones, Xbins, Ybins, Zbins, Xbins_hist, Ybins_hist, N_events, N_soe,
                             lambda_values, xmin, xmax, ymin, ymax, zmin, zmax, beta = 0.3):
    t0 = time.time()
    positions = []
    shifts = []

    #prior_u = gs.Matern(dim = 2, var = 9, len_scale=0.1, nu = 0.5)
    #prior_v = gs.Matern(dim = 2, var = 0.05 ** 2, len_scale=0.1, nu = 0.5)

    #u_srf = gs.SRF(prior_u)
    #v_srf = gs.SRF(prior_v)

    x = get_position_matrix(Xbins, Ybins, Zbins, xmin, xmax, ymin, ymax, zmin, zmax)[..., :2]
    # Set initial state of the u, v, lambda
    u = np.random.normal(0, 2, [Xbins, Ybins, Zbins, 2])
    v = np.random.normal(0, 0.05, [Xbins, Ybins, Zbins])

    u_prime = np.random.normal(0, 2, [Xbins, Ybins, Zbins, 2])
    v_prime = np.random.normal(0, 0.05, [Xbins, Ybins, Zbins])
    
    x_positions = np.linspace(xmin, xmax, Xbins_hist)
    y_positions = np.linspace(ymax, ymin, Ybins_hist)

    lambda_ref = RegularGridInterpolator(
        (x_positions, y_positions),
        lambda_values,
        method="linear",
        bounds_error=False,
        fill_value=np.min(lambda_values)
    )

    #u[..., 0, 0] = u_srf.structured([x_positions, y_positions])
    #u[..., 0, 1] = u_srf.structured([x_positions, y_positions])

    #v[..., 0] = v_srf.structured([x_positions, y_positions])

    lambda_moves = 0

    lam = lambda_ref(x - u) * np.exp(v)
    old_positions = []
    for cone in cones:
        # we choose our first position within the current cone
        optimumPos = random.choice(cone)  # returns tuple for 3D position
        old_positions.append(optimumPos)
    # Main loop
    bar = progressbar.ProgressBar(maxval=N_soe, widgets=[progressbar.Bar('=', '[', ']'), ' ',
                                                         progressbar.Percentage()])
    bar.start()
    for j in range(N_soe):
        moves_performed = 0
        for i in range(N_events): # Loop over N events that are subject to movement per iteration
            k = random.randint(0, len(cones)-1)
            old_pos = old_positions[k]
            actual_cone = cones[k]
            new_pos = random.choice(actual_cone)  # get a random position within the cone of event k

            ratio = lam[tuple(new_pos)] / lam[tuple(old_pos)]
            # acceptance_probability = min(1, ratio)
            if ratio >= random.uniform(0, 1):
                moves_performed += 1
                old_positions[k] = new_pos  # update definition of old position

        u_prime = np.random.normal(0, 2, [Xbins, Ybins, Zbins, 2])
        v_prime = np.random.normal(0, 0.05, [Xbins, Ybins, Zbins])
        

        
        u_new = u * (1 - beta) ** 0.5 + u_prime * beta ** 0.5
        v_new = v * (1 - beta) ** 0.5 + v_prime * beta ** 0.5
        
        lam_new = lambda_ref(x - u_new) * np.exp(v_new)

        log_ratio = len(cones) * (np.log(np.sum(lam_new)) - np.log(np.sum(lam)))
        

        for k in range(len(cones)):
            pos = old_positions[k]
            log_ratio += np.log(lam_new[tuple(pos)]) - np.log(lam[tuple(pos)])

        if log_ratio >= np.log(random.uniform(0, 1)):
            u, v, lam = u_new, v_new, lam_new
            lambda_moves += 1


        # Evaluate movement probability
        # TODO: incorporate notion of entropy as a means for convergence testing
        move_probability = 100*(moves_performed/N_events)

        positions.append(old_positions.copy())

        shift = u[Xbins // 2, Ybins //2, 0]
        shifts.append(shift)
        
        bar.update(j + 1)
    bar.finish()

    print(f"Completion time {time.time() - t0:.2f} s")
    print(f"event moves: {moves_performed:.0f}")
    print(f"event move probability: {move_probability:.2f}%")
    print(f"lambda moves: {lambda_moves:.0f}")
    return positions, shifts

def get_prior_mean_sd(values_list, Xbins, Ybins, Zbins, Xbins_hist, Ybins_hist, xmin, xmax, ymin, ymax, zmin, zmax):

    x = get_position_matrix(Xbins, Ybins, Zbins, xmin, xmax, ymin, ymax, zmin, zmax)[..., :2]
    x_positions = np.linspace(xmin, xmax, Xbins_hist)
    y_positions = np.linspace(ymax, ymin, Ybins_hist)
    shifts = [np.array([0, 0])] #np.array([0, 5]), np.array([0, -5]) ]

    log_lambda_list = []
    for values in values_list:
        log_lambda = RegularGridInterpolator(
                (x_positions, y_positions),
                np.log(values + 10),
                method="linear",
                bounds_error=False,
                fill_value=np.min(np.log(values + 10))
            )
        for shift in shifts:
            log_lambda_list.append(log_lambda(x - shift))
    lambda_array = np.asarray(log_lambda_list)
    prior_mean = lambda_array.mean(axis = 0)
    prior_sd = np.ptp(lambda_array, axis=0) / 4

    return prior_mean, prior_sd



def model_marginal_sampler(cones, Xbins, Ybins, Zbins, N_events, N_soe,
                            prior_mean, prior_sd,
                            xmin, xmax, ymin, ymax, zmin, zmax, beta = 0.3):
    t0 = time.time()
    positions = []

    x_positions = np.linspace(xmin, xmax, Xbins)
    y_positions = np.linspace(ymax, ymin, Ybins)
    

    #prior_u = gs.Matern(dim = 2, var = 9, len_scale=0.1, nu = 0.5)
    #prior_v = gs.Matern(dim = 2, var = 1, len_scale=5, nu = 0.5)

    #u_srf = gs.SRF(prior_u)
    #v_srf = gs.SRF(prior_v)

    x = get_position_matrix(Xbins, Ybins, Zbins, xmin, xmax, ymin, ymax, zmin, zmax)[..., :2]
    # Set initial state of the u, v, lambda

    log_lambda = RegularGridInterpolator(
                    (x_positions, y_positions),
                    prior_mean,
                    method="linear",
                    bounds_error=False,
                    fill_value=np.min(prior_mean)
                )

    u = np.random.normal(0, 3, [Xbins, Ybins, Zbins, 2])
    v = np.random.normal(0, 1, [Xbins, Ybins, Zbins])

    #u_prime = np.random.normal(0, 3, [Xbins, Ybins, Zbins, 2])
    v_prime = np.random.normal(0, 1, [Xbins, Ybins, Zbins])
    

    #u[..., 0, 0] = u_srf.structured([x_positions, y_positions])
    #u[..., 0, 1] = u_srf.structured([x_positions, y_positions])

    #v[..., 0] = v_srf.structured([x_positions, y_positions])

    lambda_moves = 0

    lam = np.exp(log_lambda(x - u)[..., 0] + prior_sd * v)
    lam_flat = lam.ravel() #flatten array for quicker indexing
    old_positions = []


    masks = []
    for cone in cones:
        # we choose our first position within the current cone
        optimumPos = random.choice(cone)  # returns tuple for 3D position
        old_positions.append(optimumPos)
        masks.append(tuple(np.asarray(cone).T))

    A = get_A_from_cones(cones, Xbins, Ybins, Zbins)

    cone_sums = A @ (lam_flat / lam_flat.sum())
    
    # Main loop
    bar = progressbar.ProgressBar(maxval=N_soe, widgets=[progressbar.Bar('=', '[', ']'), ' ',
                                                         progressbar.Percentage()])
    bar.start()
    for j in range(N_soe):
        moves_performed = 0
        for k in range(len(cones)): # Loop over N events that are subject to movement per iteration
            
            old_pos = old_positions[k]
            actual_cone = cones[k]
            weights = lam[masks[k]]
            idx = np.random.choice(len(weights), p=weights/weights.sum())
            new_pos = actual_cone[idx] # get a random position within the cone of event k

 
            moves_performed += 1
            old_positions[k] = new_pos  # update definition of old position

        u_prime = np.random.normal(0, 3, [Xbins, Ybins, Zbins, 2])
        v_prime = np.random.normal(0, 1, [Xbins, Ybins, Zbins])

        #v_prime[..., 0] = v_srf.structured([x_positions, y_positions])
        

        
        u_new = u * (1 - beta) ** 0.5 + u_prime * beta ** 0.5
        v_new = v * (1 - beta) ** 0.5 + v_prime * beta ** 0.5
        
        lam_new = np.exp(log_lambda(x - u_new)[..., 0] + prior_sd * v_new)
        lam_new_flat = lam_new.ravel()

        log_ratio = len(cones) * (np.log(np.sum(lam_new)) - np.log(np.sum(lam)))
        
        cone_sums_new = A @ (lam_new_flat / lam_new_flat.sum())

        log_ratio += np.sum(
            np.log(cone_sums_new) -
            np.log(cone_sums)
        )
        if log_ratio >= np.log(random.uniform(0, 1)):
            v, lam, lam_flat, cone_sums = v_new, lam_new, lam_new_flat, cone_sums_new
            lambda_moves += 1


        # Evaluate movement probability
        # TODO: incorporate notion of entropy as a means for convergence testing
        move_probability = 100*(moves_performed/N_events)

        positions.append(old_positions.copy())


        bar.update(j + 1)
    bar.finish()

    print(f"Completion time {time.time() - t0:.2f} s")
    print(f"event moves: {moves_performed:.0f}")
    print(f"event move probability: {move_probability:.2f}%")
    print(f"lambda moves: {lambda_moves:.0f}")
    return positions


def GRF_model_marginal_sampler(cones, Xbins, Ybins, Zbins, Xbins_hist, Ybins_hist, N_events, N_soe,
                             lambda_values, xmin, xmax, ymin, ymax, zmin, zmax, beta = 0.3):
    t0 = time.time()
    positions = []
    shifts = [] 

    prior_u = gs.Matern(dim = 2, var = 9, len_scale=3, nu = 0.5)
   #prior_v = gs.Matern(dim = 2, var = 0.05 ** 2, len_scale=1, nu = 0.5)

    u_srf = gs.SRF(prior_u)
    #v_srf = gs.SRF(prior_v)

    x = get_position_matrix(Xbins, Ybins, Zbins, xmin, xmax, ymin, ymax, zmin, zmax)[..., :2]
    # Set initial state of the u, v, lambda
    u = np.random.normal(0, 3, [Xbins, Ybins, Zbins, 2])
    v = np.random.normal(0, 0.1, [Xbins, Ybins, Zbins])

    u_prime = np.random.normal(0, 3, [Xbins, Ybins, Zbins, 2])
    v_prime = np.random.normal(0, 0.1, [Xbins, Ybins, Zbins])
    
    x_positions = np.linspace(xmin, xmax, Xbins_hist)
    y_positions = np.linspace(ymax, ymin, Ybins_hist)

    lambda_ref = RegularGridInterpolator(
        (x_positions, y_positions),
        lambda_values,
        method="linear",
        bounds_error=False,
        fill_value=np.min(lambda_values)
    )

    u[..., 0, 0] = u_srf.structured([x_positions, y_positions])
    u[..., 0, 1] = u_srf.structured([x_positions, y_positions])

    #v[..., 0] = v_srf.structured([x_positions, y_positions])

    lambda_moves = 0

    lam = lambda_ref(x - u) * np.exp(v)
    lam_flat = lam.ravel() #flatten array for quicker indexing
    old_positions = []


    masks = []
    for cone in cones:
        # we choose our first position within the current cone
        optimumPos = random.choice(cone)  # returns tuple for 3D position
        old_positions.append(optimumPos)
        masks.append(tuple(np.asarray(cone).T))

    A = get_A_from_cones(cones, Xbins, Ybins, Zbins)

    cone_sums = A @ lam_flat
    
    # Main loop
    bar = progressbar.ProgressBar(maxval=N_soe, widgets=[progressbar.Bar('=', '[', ']'), ' ',
                                                         progressbar.Percentage()])
    bar.start()
    for j in range(N_soe):
        moves_performed = 0
        for k in range(len(cones)): # Loop over N events that are subject to movement per iteration
            
            old_pos = old_positions[k]
            actual_cone = cones[k]
            weights = lam[masks[k]]
            idx = np.random.choice(len(weights), p=weights/weights.sum())
            new_pos = actual_cone[idx] # get a random position within the cone of event k

 
            moves_performed += 1
            old_positions[k] = new_pos  # update definition of old position

        u_prime[..., 0, 0] = u_srf.structured([x_positions, y_positions])
        u_prime[..., 0, 1] = u_srf.structured([x_positions, y_positions])
        
        #v_prime[..., 0] = v_srf.structured([x_positions, y_positions])
        
        v_prime = np.random.normal(0, 0.1, [Xbins, Ybins, Zbins])

        
        u_new = u * (1 - beta) ** 0.5 + u_prime * beta ** 0.5
        v_new = v * (1 - beta) ** 0.5 + v_prime * beta ** 0.5
        
        lam_new = lambda_ref(x - u_new) * np.exp(v_new)
        lam_new_flat = lam_new.ravel()

        log_ratio = len(cones) * (np.log(np.sum(lam_new)) - np.log(np.sum(lam)))
        
        cone_sums_new = A @ lam_new_flat

        log_ratio += np.sum(
            np.log(cone_sums_new) -
            np.log(cone_sums)
        )
        if log_ratio >= np.log(random.uniform(0, 1)):
            u, v, lam_flat, cone_sums = u_new, v_new, lam_new_flat, cone_sums_new
            lambda_moves += 1


        # Evaluate movement probability
        # TODO: incorporate notion of entropy as a means for convergence testing
        move_probability = 100*(moves_performed/N_events)

        positions.append(old_positions.copy())

        shift = u[Xbins // 2, Ybins //2, 0]
        shifts.append(shift)
        
        bar.update(j + 1)
    bar.finish()

    print(f"Completion time {time.time() - t0:.2f} s")
    print(f"event moves: {moves_performed:.0f}")
    print(f"event move probability: {move_probability:.2f}%")
    print(f"lambda moves: {lambda_moves:.0f}")
    return positions, shifts

def counts_from_positions(positions_list, Xbins, Ybins, Zbins):
    D = np.zeros([len(positions_list), Xbins, Ybins, Zbins])
    for i, positions in enumerate(positions_list):
        for pos in positions:
            D[i, pos[0], pos[1], pos[2]] += 1
    return(D)

def distal_edge_index(profile, q = 0.9):
    if profile.ndim == 2:
        idx = profile.shape[1] - 1 - np.argmax(
        profile[:, ::-1] >= q * profile.max(axis=1, keepdims=True),
        axis=1)
    else:
        idx = profile.size - 1 - np.argmax(
            profile[::-1] >= q * profile.max()
        )
    return idx


def draw_from_prior(cones, Xbins, Ybins, Zbins, Xbins_hist, Ybins_hist, N_events, N_soe,
                             lambda_values, xmin, xmax, ymin, ymax, zmin, zmax, n_entries):
    t0 = time.time()
    shifts = []

    mean_u = np.zeros(2)
    cov_u = np.array([[2, 0], [0, 2]])

    mean_sys = np.zeros(2)
    cov_sys = np.array([[10,0],[0,10]])

    x = get_position_matrix(Xbins, Ybins, Zbins, xmin, xmax, ymin, ymax, zmin, zmax)[..., :2]
    # Set initial state of the u, v, lambda
    sys = np.random.multivariate_normal(mean_sys, cov_sys, size = 1)
    u = np.random.multivariate_normal(mean_u, cov_u, size = (Xbins, Ybins, Zbins))
    v = np.random.normal(0, 0.03, size = (Xbins, Ybins, Zbins))

    x_positions = np.linspace(xmin, xmax, Xbins_hist)
    y_positions = np.linspace(ymax, ymin, Ybins_hist)

    lambda_ref = RegularGridInterpolator(
        (x_positions, y_positions),
        lambda_values,
        method="linear",
        bounds_error=False,
        fill_value=np.min(lambda_values)
    )

    lambda_moves = 0

    lam = lambda_ref(x - u - sys) * np.exp(v)
    old_positions = []
    for cone in cones:
        # we choose our first position within the current cone
        optimumPos = random.choice(cone)  # returns tuple for 3D position
        old_positions.append(optimumPos)
    # Main loop
    bar = progressbar.ProgressBar(maxval=N_soe, widgets=[progressbar.Bar('=', '[', ']'), ' ',
                                                         progressbar.Percentage()])
    bar.start()
    for j in range(N_soe):

        sys = np.random.multivariate_normal(mean_sys, cov_sys, size = 1)
        u = np.random.multivariate_normal(mean_u, cov_u, size = (Xbins, Ybins, Zbins))
        v = np.random.normal(0, 0.03, size = (Xbins, Ybins, Zbins))
         
        lam = lambda_ref(x - u - sys) * np.exp(v)
        
        lam_x = lam.sum(axis = (1,2))
        gammas = np.random.multinomial(len(cones), pvals = lam_x / lam_x.sum())
        shifts.append(distal_edge_index(gammas, q=0.8))
        bar.update(j + 1)
    bar.finish()

    print(f"Completion time {time.time() - t0:.2f} s")
    print(f"lambda moves: {lambda_moves:.0f}")
    return shifts


# Performs the SOE n_reps times to obtain the mean SOE each time, and returns the median of the means
def SOE_median_of_means(cones, Xbins, Ybins, Zbins, n_reps,
                        n_evts, n_soe, weights=None,
                        percent_convergence=None, alpha=1):
    all_chains = []
    for i in range(n_reps):
        SOE_chain = stochastic_origin_ensemble(cones,
                                               Xbins, Ybins, Zbins,
                                               N_events=n_evts,
                                               N_soe=n_soe,
                                               weights=weights,
                                               percent_convergence=percent_convergence,
                                               alpha=alpha
                                               )
        SOE = np.mean(SOE_chain, axis=0) # or to look at the last one only, use SOE_chain[-1]
        all_chains.append(SOE)

    MoM_SOE = np.median(all_chains, axis=0)
    return MoM_SOE