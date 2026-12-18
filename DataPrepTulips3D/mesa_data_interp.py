# import bpy
import numpy as np
import sys, os
import pickle

# from time import time
# import matplotlib.pyplot as plt
# from matplotlib.colors import Normalize, LogNorm
# from scipy.interpolate import interp1d

import mesaPlot as mp
from scipy.interpolate import interp1d

from . import blackbody
from . import colormodels
from . import roche_lobe
from . import mass_transfer_particles
from . import core_burning
from . import web_export
from . import mixing_types

# import Data1D.Data1D
from DataPrepTulips3D.output_formats import *

# import DataPrepTulips3D as DP

# from .blender_keys_prep import *
from . import blender_keys_prep as key

def save_to_texture(d, directory):
    # directory = os.path.join(directory, "VDB")
    # os.makedirs(directory, exist_ok=True)
    # We have several dimensions to save into textures. A texture has 2 dim (called 
    # Texture dimension below) and using a sequence of images we have a 3rd 
    # dimension (this dimension we call the file dimension).

    # First save all the data that depends on time and radius
    # Texture dimensions: nr_radial_points x 1
    # File dimension: time index

    for label in d[key.prof_labels]:
        print(f"Texture save of {label=}")
        # Make a directory for every profile
        prof_directory = os.path.join(directory, label)
        os.makedirs(prof_directory, exist_ok=True)
        # Get the index of the profile
        label_index = d[key.prof_labels].index(label)
        # Get the data
        d_label = d[key.data_prof_t_r][label_index, :, :]
        # Loop over time index
        for time_index in range(d_label.shape[0]):
            # Set the filename. For blender the numbering with dots seem important
            # so you can load it in as an image texture sequence using a # for image
            # number.
            filename_full = f"data.{str(time_index)}" #.zfill(4)
            # And add the filename convention to the dict
            d[key.dir_structure].update(\
                {key.data_t_r_filename: "data.0.exr"})

            # Calculate colors
            d_2d = set_color_map_tulips(d_label[time_index, :])
            # Add a dimension to the 1d array otherwise it will not save to a texture
            # -1 will inherit the dimension of the given array (d_label[time_index, :])
            # which is nr_radial_points
            d_2d = np.reshape(d_2d, (1, -1, 4))
            # Savind the texture:
            save_texture(d_2d, os.path.join(prof_directory, filename_full))#save_colormapped_texture

    # Now save the chemical profiles, which depend on time, radius and theta
    # Texture dimensions: nr_radial_points x theta_points
    # File dimension: time index
    # chem_abun_id[time, radius, theta]
    #
    shape = d[key.data_chem_abun_id].shape
    if shape[2] == 0:
        # No per-species composition profile available at all (e.g. no
        # real MESA profile files for this run - see
        # loadMesaProfileFromHistoryZones, which returns chem_abun_id with
        # zero isotopes/theta-slots in that case) - nothing meaningful to
        # bake, and baking it anyway would silently divide by zero (an
        # all-empty slice's own max() is 0) into a NaN-filled texture, the
        # same class of bug point_mass_index's own exclusion comment
        # documents elsewhere in this file.
        print("  X No per-species composition profile available - skipping chem_abun bake")
    else:
        prof_directory = os.path.join(directory, "chem_abun")
        prof_directory_col = os.path.join(directory, "chem_abun_color")
        os.makedirs(prof_directory, exist_ok=True)
        os.makedirs(prof_directory_col, exist_ok=True)
        for t in range(shape[0]):
            d_2, d_max = set_2D_data_to_R_channel(d[key.data_chem_abun_id][t,:,:])
            filename_full = f"chem_data_{round(d_max,4)}_nrTh{shape[2]}_.{str(t)}" #.zfill(4)
            save_texture(d_2, os.path.join(prof_directory, filename_full))

            d_3 = set_color_map_chem_abun(d[key.data_chem_abun_id][t,:,:])
            filename_full = f"color_chem_data_nrTh{shape[2]}_.{str(t)}" #.zfill(4)
            save_texture(d_3, os.path.join(prof_directory_col, filename_full))
            d[key.dir_structure].update(\
                    {key.chem_abun_filename: f"color_chem_data_nrTh{shape[2]}_.0.exr"})

    # Now save the Roche lobe shape grids (theta x phi, per frame), one per
    # star - see roche_lobe.py / blender_keys_prep.py. Unlike the chem_abun
    # block above (which normalizes each frame independently, fine for a
    # categorical abundance-species ID), this data is a physical radius that
    # must convert back to Rsun *consistently across the whole animation* -
    # so normalization uses ONE max value across ALL frames+directions
    # (like the plain data_t scalar path uses one max across the whole time
    # series), not a fresh per-frame max, and that single max_value is
    # recorded once in dir_structure rather than embedded per-frame in the
    # filename.
    for shape_key, filename_key, subdir_name in [
        (key.data_rochelobe_shape_1, key.rochelobe_shape_filename_1, "rochelobe_1"),
        (key.data_rochelobe_shape_2, key.rochelobe_shape_filename_2, "rochelobe_2"),
    ]:
        if shape_key not in d:
            continue
        rl_array = d[shape_key]  # (n_frames, n_theta, n_phi), Rsun
        rl_max = float(np.max(rl_array))
        n_theta_rl, n_phi_rl = rl_array.shape[1], rl_array.shape[2]
        rl_directory = os.path.join(directory, subdir_name)
        os.makedirs(rl_directory, exist_ok=True)
        for t in range(rl_array.shape[0]):
            d_2d = np.zeros((n_theta_rl, n_phi_rl, 4))
            d_2d[:, :, 0] = rl_array[t, :, :] / rl_max
            d_2d[:, :, 3] = 1.
            filename_full = f"rochelobe_data_nrTh{n_theta_rl}_nrPhi{n_phi_rl}_.{str(t)}"
            save_texture(d_2d, os.path.join(rl_directory, filename_full))
        d[key.dir_structure].update({
            filename_key: {
                # filename includes the subdir_name/ prefix (unlike the
                # bare-filename convention chem_abun uses, where the
                # consuming code hardcodes "chem_abun_color/" separately) -
                # keeps the dir_structure entry self-contained, one join
                # away from a full path via os.path.join(texture_dir, ...).
                "filename": f"{subdir_name}/rochelobe_data_nrTh{n_theta_rl}_nrPhi{n_phi_rl}_.0.exr",
                "max_value": rl_max,
                "n_theta": n_theta_rl,
                "n_phi": n_phi_rl,
                "n_frames": rl_array.shape[0],
            }
        })
        print(f"  Baked Roche lobe shape sequence: {subdir_name} (max={rl_max:.4f} Rsun, "
              f"{rl_array.shape[0]} frames, {n_theta_rl}x{n_phi_rl} grid)")

    # Now save the full Roche potential "landscape" (height-field grid over
    # the whole orbital plane) - see roche_lobe.roche_potential_surface_grid.
    # Values are dimensionless and uniformly negative (a potential, not a
    # physical distance like the shape grids above) - normalize by
    # max(abs(value)) across the WHOLE animation (one consistent divisor,
    # same reasoning as the Roche lobe shape grids and L1_dist_from_CM: the
    # Blender side needs to reconstruct a real height consistently frame to
    # frame, not have the normalization silently shift per frame).
    if key.data_rochelobe_potential_grid in d:
        pot_array = d[key.data_rochelobe_potential_grid]  # (n_frames, n_y, n_x), dimensionless Phi
        pot_absmax = float(np.max(np.abs(pot_array)))
        n_y_pot, n_x_pot = pot_array.shape[1], pot_array.shape[2]
        pot_directory = os.path.join(directory, "rochelobe_potential")
        os.makedirs(pot_directory, exist_ok=True)
        for t in range(pot_array.shape[0]):
            d_2d = np.zeros((n_y_pot, n_x_pot, 4))
            d_2d[:, :, 0] = pot_array[t, :, :] / pot_absmax
            d_2d[:, :, 3] = 1.
            filename_full = f"potential_data_nrX{n_x_pot}_nrY{n_y_pot}_.{str(t)}"
            save_texture(d_2d, os.path.join(pot_directory, filename_full))
        d[key.dir_structure].update({
            key.rochelobe_potential_filename: {
                "filename": f"rochelobe_potential/potential_data_nrX{n_x_pot}_nrY{n_y_pot}_.0.exr",
                "max_value": pot_absmax,
                "n_x": n_x_pot,
                "n_y": n_y_pot,
                "n_frames": pot_array.shape[0],
                "x_range": d[key.potential_x_range],
                "y_range": d[key.potential_y_range],
            }
        })
        print(f"  Baked Roche potential surface grid (absmax={pot_absmax:.4f}, "
              f"{pot_array.shape[0]} frames, {n_x_pot}x{n_y_pot} grid)")

    # Now save the L2/L3 "outer" equipotential rings (see
    # roche_lobe.equipotential_boundary_xy) - each is a (n_frames, n_theta, 2)
    # array of (x,y) Rsun positions (NOT a scalar radius-from-a-fixed-center
    # like the L1 lobe shape grids above - the merged shape isn't star-shaped
    # from any single fixed center for realistic mass ratios, so both x AND y
    # are baked directly per ring point). Packed R=x, G=y (each independently
    # abs-max normalized - x and y have different natural scales) in a single
    # (1, n_theta, 4) image per frame, same per-frame-EXR-sequence convention
    # as the shape grids/potential grid above.
    for ring_key, subdir_name, filename_key in (
        (key.data_rochelobe_l2_ring, "rochelobe_l2_ring", key.rochelobe_l2_ring_filename),
        (key.data_rochelobe_l3_ring, "rochelobe_l3_ring", key.rochelobe_l3_ring_filename),
    ):
        if ring_key not in d:
            continue
        ring_array = d[ring_key]  # (n_frames, n_theta, 2), Rsun
        x_absmax = float(np.max(np.abs(ring_array[:, :, 0])))
        y_absmax = float(np.max(np.abs(ring_array[:, :, 1])))
        n_theta_ring = ring_array.shape[1]
        ring_directory = os.path.join(directory, subdir_name)
        os.makedirs(ring_directory, exist_ok=True)
        for t in range(ring_array.shape[0]):
            d_2d = np.zeros((1, n_theta_ring, 4))
            d_2d[0, :, 0] = ring_array[t, :, 0] / x_absmax
            d_2d[0, :, 1] = ring_array[t, :, 1] / y_absmax
            d_2d[0, :, 3] = 1.
            filename_full = f"ring_data_nrTheta{n_theta_ring}_.{str(t)}"
            save_texture(d_2d, os.path.join(ring_directory, filename_full))
        d[key.dir_structure].update({
            filename_key: {
                "filename": f"{subdir_name}/ring_data_nrTheta{n_theta_ring}_.0.exr",
                "x_max_value": x_absmax,
                "y_max_value": y_absmax,
                "n_theta": n_theta_ring,
                "n_frames": ring_array.shape[0],
            }
        })
        print(f"  Baked equipotential ring: {subdir_name} (x_absmax={x_absmax:.4f}, "
              f"y_absmax={y_absmax:.4f} Rsun, {ring_array.shape[0]} frames, {n_theta_ring} points)")

    # Now save the mass-transfer-stream particle pool (see
    # loadMesaData/mass_transfer_particles.py) - one EXR per POOL KEYFRAME
    # (not per resampled MESA frame - far fewer of these, see that
    # computation's own comment), each packing that keyframe's whole
    # (n_particles, n_local_steps+1) trajectory set as R=x, G=y, B=z
    # (independently abs-max normalized, same reasoning as the L2/L3 rings
    # above) and A = the alive mask (1 while flying, 0 once
    # captured/fell-back/escaped) - so the addon can cull a particle once
    # it's dead instead of it visibly freezing in place at its death
    # position.
    if key.data_particle_pool_trajectory in d:
        pool_traj = d[key.data_particle_pool_trajectory]  # (n_keyframes, n_particles, n_local_steps+1, 3)
        pool_alive = d.pop("_particle_pool_alive_mask")   # (n_keyframes, n_particles, n_local_steps+1)
        n_keyframes, n_particles_pool, n_steps_plus_1, _ = pool_traj.shape
        x_absmax = float(np.max(np.abs(pool_traj[:, :, :, 0])))
        y_absmax = float(np.max(np.abs(pool_traj[:, :, :, 1])))
        z_absmax = float(np.max(np.abs(pool_traj[:, :, :, 2]))) or 1.  # z can be ~0 for a purely in-plane launch
        pool_directory = os.path.join(directory, "particle_pool")
        os.makedirs(pool_directory, exist_ok=True)
        for kf in range(n_keyframes):
            d_2d = np.zeros((n_particles_pool, n_steps_plus_1, 4))
            d_2d[:, :, 0] = pool_traj[kf, :, :, 0] / x_absmax
            d_2d[:, :, 1] = pool_traj[kf, :, :, 1] / y_absmax
            d_2d[:, :, 2] = pool_traj[kf, :, :, 2] / z_absmax
            d_2d[:, :, 3] = pool_alive[kf, :, :]
            filename_full = f"particle_pool_nrP{n_particles_pool}_nrStep{n_steps_plus_1}_.{kf}"
            save_texture(d_2d, os.path.join(pool_directory, filename_full))
        d[key.dir_structure].update({
            key.particle_pool_filename: {
                "filename": f"particle_pool/particle_pool_nrP{n_particles_pool}_nrStep{n_steps_plus_1}_.0.exr",
                "x_max_value": x_absmax,
                "y_max_value": y_absmax,
                "z_max_value": z_absmax,
                "n_particles": n_particles_pool,
                "n_local_steps": n_steps_plus_1 - 1,
                "n_keyframes": n_keyframes,
                "keyframe_indices": d[key.particle_pool_keyframe_indices],  # already a plain list - see loadMesaData's own .tolist()
                "local_dt": d[key.particle_pool_local_dt],
                "launch_speed": d[key.particle_pool_launch_speed],
            }
        })
        print(f"  Baked particle pool: {n_keyframes} keyframes, {n_particles_pool} particles/keyframe, "
              f"{n_steps_plus_1 - 1} local steps")

    # Now save all data only dependent on time
    data_dir_dict = {}
    for index, (_key, data) in enumerate(d[key.data_t].items()):
        if _key == "logTeff":
            filename_full = "colored_"+_key
            # d_2d = np.reshape(data, (1, -1))
            d_2d = set_color_map_blackbody(data)
            d_2d = np.reshape(d_2d, (1, -1, 4))
            save_texture(d_2d, os.path.join(directory, filename_full))
            data_dir_dict.update({"colored_"+_key: {"filename":filename_full+".exr", "max_value":d_max}})

            d_2d, d_max = set_1D_data_to_R_channel(data)
            filename_full = f"data_{round(d_max,4)}_"+_key
            save_texture(d_2d, os.path.join(directory, filename_full))
            data_dir_dict.update({_key: {"filename":filename_full+".exr", "max_value":d_max}})
        elif _key == "logTeff_color":
            print("Colored already done")
        elif _key in ["log_abs_mdot", "lg_mstar_dot_1", "lg_mstar_dot_2",
                      "lg_mtransfer_rate", "lg_system_mdot_1", "lg_system_mdot_2",
                      "lg_wind_mdot_1", "lg_wind_mdot_2"]:
            # Same "log10 of a mass-loss/transfer rate" shape as
            # log_abs_mdot/lg_mstar_dot_1/2 above (same always-negative-
            # in-practice assumption, same real exception near a run's
            # final rows) - the alpha/beta-channel and wind-channel
            # columns added for the mass-transfer-type breakdown (Ben:
            # "there should be outputs for the different types of mass
            # transfer") need the identical abs-max-with-sign-preserved
            # fix, not the generic plain-max branch below (confirmed by
            # reproducing this exact "Array not normed to one" crash with
            # these five added to the generic branch instead).
            # These are log10 of a mass-loss/transfer rate, so "should"
            # always be negative (any realistic rate is << 1 Msun/yr) - but
            # this assumption genuinely breaks at a run's very final rows
            # when time_scale_type="model_number" at NATIVE resolution
            # (t_resolution == t_resolution_orig, i.e. every raw row kept,
            # no resampling/skipping at all): confirmed directly against
            # binary_spin_contact_8.4days_5Msun_3.125Msun_v2's own raw
            # history1.data - lg_mstar_dot_1 genuinely reads ~+2.3 to +2.4
            # (i.e. an absurd ~250+ Msun/yr) on the last several (repeated,
            # retry-duplicated) rows before the run's own min_timestep_limit
            # termination - a real numerical artifact of the solver failing
            # near the very end, not a bug in THIS code, but real enough
            # data that crashing the entire dataprep run over it is too
            # fragile ("linear"/"log_to_end" scaling never hit this because
            # their own resampling/find_closest search happens to land
            # short of these exact final rows - "model_number" at native
            # resolution keeps literally every row, including these).
            #
            # Fixed the same way L1_dist_from_CM/L2_dist_from_CM below
            # handle genuinely sign-varying data: abs-max normalize with
            # the SIGN PRESERVED (not forced negative), storing a positive
            # max_value - Blender's own reconstruction (sampled*max_value)
            # is already agnostic to whether max_value is positive or
            # negative, so this needs no downstream/addon-side change at
            # all, just a more robust encoding here.
            d_absmax = float(np.max(np.abs(data)))
            if not np.all(data < 0.):
                n_bad = int(np.sum(data >= 0.))
                print(f"  ! {n_bad} value(s) of '{_key}' are >= 0 (expected always-negative log-rate) - "
                      f"likely a solver artifact right at this run's own termination, not resampling this "
                      f"code did - storing with sign preserved (abs-max encoding) instead of crashing.")
            d_2d = np.zeros((1, len(data), 4))
            d_2d[0, :, 0] = data / d_absmax
            d_2d[0, :, 3] = 1.
            filename_full = f"data_{round(d_absmax,4)}_"+_key

            save_texture(d_2d, os.path.join(directory, filename_full))
            data_dir_dict.update({_key: {"filename":filename_full+".exr", "max_value":d_absmax}})
        elif _key in ("phi_l1_softened", "phi_l2_softened", "phi_l3_softened"):
            # Uniformly negative (like the main potential grid) - NOT
            # sign-swinging like L1_dist_from_CM, but the generic branch's
            # plain max(data) normalization is still wrong here: max(data)
            # for all-negative data is the value CLOSEST to zero, so
            # data/max(data) can land well outside [-1,1] and even flip
            # sign for the more-negative frames. abs-max keeps every frame
            # in [-1,1] with sign preserved, same fix as the main potential
            # grid's own baking block above.
            d_absmax = float(np.max(np.abs(data)))
            d_2d = np.zeros((1, len(data), 4))
            d_2d[0, :, 0] = data / d_absmax
            d_2d[0, :, 3] = 1.
            filename_full = f"data_{round(d_absmax,4)}_"+_key
            save_texture(d_2d, os.path.join(directory, filename_full))
            data_dir_dict.update({_key: {"filename":filename_full+".exr", "max_value":d_absmax}})
        elif _key in ("L1_dist_from_CM", "L2_dist_from_CM", "L3_dist_from_CM"):
            # Unlike log_abs_mdot (always negative) or everything in the
            # generic branch below (always positive), this genuinely swings
            # sign (positive on star 1's side of the CM, negative on star
            # 2's) - normalizing by plain max(data) (the generic branch's
            # approach) can drive most frames to a large NEGATIVE normalized
            # value (e.g. -24x, if one frame happens to sit near +0 while
            # most others are strongly negative) - safe as a linear
            # transform in principle, but empirically caused badly wrong
            # sampled values in Blender (well outside plain reconstruction
            # error, likely the image texture pipeline not tolerating such
            # a wide/lopsided value range gracefully). Normalizing by
            # max(abs(data)) instead keeps every frame's value within
            # [-1, 1] - still a signed value, sign preserved exactly,
            # reconstructed the same way (normalized * max_value) - just a
            # safer divisor.
            d_absmax = float(np.max(np.abs(data)))
            d_2d = np.zeros((1, len(data), 4))
            d_2d[0, :, 0] = data / d_absmax
            d_2d[0, :, 3] = 1.
            filename_full = f"data_{round(d_absmax,4)}_"+_key
            save_texture(d_2d, os.path.join(directory, filename_full))
            data_dir_dict.update({_key: {"filename":filename_full+".exr", "max_value":d_absmax}})
        else:
            d_2d, d_max = set_1D_data_to_R_channel(data)
            filename_full = f"data_{round(d_max,4)}_"+_key
            save_texture(d_2d, os.path.join(directory, filename_full))
            data_dir_dict.update({_key: {"filename":filename_full+".exr", "max_value":d_max}})


        # if key == "logTeff":
        #     filename_full = f"data_{key}"+ext
        #     # d_2d = np.reshape(data, (1, -1))/np.max(data)
        #     d_2d = np.zeros((1, len(data), 4))
        #     d_2d[0, :, 0] = data/np.max(data)
        #     d_2d[0, :, 3] = 1.
        
        #     save_texture(d_2d, os.path.join(directory, filename_full))
        # elif key == "logTeff_color":
        #     filename_full = f"data_{key}"+ext
        #     # print(data)
        #     d_2d = np.reshape(data, (1, -1, 4))/np.max(data)
        #     save_texture(d_2d, os.path.join(directory, filename_full))
    d[key.dir_structure].update(\
            {key.data_t_filename_and_max: data_dir_dict})


    return d

def save_to_pickle(data_dict, filename_path_no_ext, add_ext=None):
    '''Saves a dict into a pickle file'''
    # dbfile = open(filepath, 'ab')
    if add_ext == None:
        filename_path = filename_path_no_ext
    else:
        filename_path = filename_path_no_ext+add_ext

    if not os.path.isfile(filename_path):
        print(f"Saving pickle file to: ", filename_path)
        dbfile = open(filename_path, 'wb')
        pickle.dump(data_dict, dbfile)
        dbfile.close()
    else:
        print("File not found: ", filename_path)

def load_from_pickle(filepath):
    '''Reads a dict from a pickle file'''
    dbfile = open(filepath, 'rb')    
    data_dict = pickle.load(dbfile)
    return data_dict

def save(data_dict, directory, filename_base):
    save_to_pickle(data_dict, os.path.join(directory, filename_base))
    save_to_texture(data_dict, directory)



def convertMesaData(mesa_LOGS_directory, t_resolution, r_resolution,\
                    save_to_dir, pickle_filename = "MESA_data_dict.pkl",\
                    time_scale_type="log_to_end",\
                    filename_history = None, verbose_timing = False, \
                    profiles=[], r_grid_name="mass", is_binary=False, binary_nr=1,\
                    n_theta_rochelobe=128, n_phi_rochelobe=24,\
                    n_x_potential=64, n_y_potential=64, potential_softening=0.1,\
                    export_web_bundle=True, web_bundle_filename=None,\
                    extra_metadata=None):

    # binary_nr = 1 or 2
    # extra_metadata: optional dict of arbitrary run-wide SCALAR constants
    # (not per-frame data_t arrays) to carry into the web bundle's
    # manifest - e.g. {"mass_transfer_alpha": 0.1, "mass_transfer_beta":
    # 0.4, "mass_transfer_delta": 0.1, "mass_transfer_gamma": 1.5} for a
    # run with non-conservative mass transfer. These are fixed
    # &binary_controls inlist values, not something derivable from MESA's
    # own output, so the caller supplies them directly. See
    # web_export.py's _collect_leaf (manifest["extra_metadata"]).

    pickle_file = os.path.join(save_to_dir, pickle_filename)

    if os.path.isfile(pickle_file):
        print("Dir exists, doing nothing")
        d = load_from_pickle(pickle_file)
    else:
        d = loadMesaData(mesa_LOGS_directory, t_resolution, r_resolution,\
                        time_scale_type,\
                        filename_history, verbose_timing, \
                        profiles, r_grid_name,\
                        n_theta_rochelobe, n_phi_rochelobe,\
                        n_x_potential, n_y_potential, potential_softening)
        d.update({key.dir_structure:{"pickle_filename": pickle_filename}})
        d.update({key.is_binary: is_binary})
        d.update({key.binary_nr: binary_nr})
        d.update({key.extra_metadata: extra_metadata or {}})

        text_dir = "textures"
        texture_dir = os.path.join(save_to_dir, text_dir)
        d[key.dir_structure].update({key.texture_dir: text_dir})
        d = save_to_texture(d, texture_dir)

        save_to_pickle(d, pickle_file)

    # Besides the Blender-addon output above (pickle + EXR textures),
    # also write the same data out as a .tulips3dweb bundle for the
    # TULIPS-3D-WEB browser viewer - see web_export.py's own docstring for
    # why this is a separate, much smaller format rather than shipping the
    # pickle/EXR directly. Guarded by its own file-exists check (independent
    # of the pickle_file guard above) so re-running convertMesaData() on a
    # dataset that was prepped BEFORE this feature existed still backfills
    # the bundle from the already-loaded pickle, without needing to redo
    # any of the (expensive) MESA parsing/resampling/Roche-lobe work above.
    if export_web_bundle:
        if web_bundle_filename is None:
            web_bundle_filename = os.path.splitext(pickle_filename)[0] + ".tulips3dweb"
        web_bundle_path = os.path.join(save_to_dir, web_bundle_filename)
        if os.path.isfile(web_bundle_path):
            print("Web bundle exists, doing nothing")
        else:
            web_export.export_for_web_dict(d, web_bundle_path)

    return d

def loadMesaData(mesa_LOGS_directory, t_resolution, r_resolution,\
                time_scale_type="log_to_end",\
                filename_history = None, verbose_timing = False, \
                profiles=[], r_grid_name="mass",\
                n_theta_rochelobe=24, n_phi_rochelobe=24,\
                n_x_potential=64, n_y_potential=64, potential_softening=0.1):
    """
    Loads MESA data, sets it to a specified resolution and saves it 
    into a dictionairy. All values are set to the same grid (given by
    t_resolution, r_resolution). The returned dict. contains profile data 
    that is a function of radius and time (data_prof_t_r) and data that 
    only depends on time (data_t). It also contains r_max, which gives
    the maximum radius of profile data (depending on the choosen r_grid_name)
    and can be used with r_resolution to recontruct the radial values.
    Note that all data is forced to have a value at the radial value at 0.

    Parameters:
    mesa_LOGS_directory (str): directory of the LOGS file
    t_resolution (int): the amount of time steps you want the output to have
    r_resolution (int): the amount of radial steps you want the output to have
    filename_history (str): if the history file has a non-standard filename, indicate it here
    profiles (list of str): optionally you can list the profiles you want yourself
    r_grid_name (str): the grid profile you want to use
    verbose_timing (bool): if you want more output, set to true

    Returns:
    mesa_data: dict containing the MESA data
    """

    if len(profiles) == 0:
        # "mixing_type" (Ben: "the MESA data also contains mixing data
        # (convection, overshooting, etc.) ... add a profile view ... that
        # shows the different mixings in the model") - MESA's own
        # dominant-mixing-process-per-zone column, an integer code. Which
        # integer means what CHANGED at MESA release r15140 (see
        # mixing_types.py for both full tables and the per-run version
        # detection that picks the right one - this docstring no longer
        # lists the mapping directly since it's not one fixed mapping).
        # Categorical, like the chemical-species IDs below (NOT a
        # continuous physical quantity) - loadMesaProfile special-cases
        # its own radial resampling to nearest-neighbour for this column,
        # same reasoning as chem_abun's own "interpolating IDs is
        # meaningless" comment.
        profiles = ['mass', 'logT', 'logRho', 'he4'] + ["en", "mixing_type"]

    if verbose_timing: _ = time()

    # Create MESA object
    m = mp.MESA() 

    # Figure out the history file to use
    if filename_history:
        f = os.path.join(mesa_LOGS_directory, filename_history)
    else:
        f = os.path.join(mesa_LOGS_directory, "history.data")

    # Load the mesa history data
    m.loadHistory(filename_in = f)

    # Which of the two MESA mixing_type integer-code numberings (they
    # differ either side of MESA release r15140 - see mixing_types.py)
    # this run's own "mixing_type" column (if requested) uses - decided
    # once per run, from the version_number MESA itself stamps into
    # history.data's header, since a run's MESA version doesn't change
    # mid-run.
    mixing_type_table = mixing_types.table_for_version_number(m.hist.head["version_number"])

    _age_indices = np.round(np.linspace(0, len(m.hist.star_age) - 1, t_resolution)).astype(int)
    _age_indices = rescale_time(_age_indices, m, time_scale_type=time_scale_type)
    new_age_grid = m.hist.star_age[_age_indices]

    if verbose_timing: print("Timing load mesa file: ", time()-_)

    t_resolution_orig = len(m.hist.star_age)
    print("Original/new time resolution: ", t_resolution_orig, len(new_age_grid))

    # Load the Teff data of the star
    print("Loading Teff")
    logTeff_values, logTeff_colors = loadMesaTeffData(m, age_indices=_age_indices)

    # Some MESA runs have no time-resolved profile series at all (no
    # profiles.index - e.g. profile_interval=-1, only a single final-state
    # profile written elsewhere - see MESA_data/example_models_rob's own
    # investigation) - loadMesaProfile's very first step (_find_profile)
    # would otherwise crash immediately in mesaPlot's own
    # _loadProfileIndex. Fall back to reconstructing whichever requested
    # profile quantities have a "zoned profile" proxy baked into the
    # history file instead (see loadMesaProfileFromHistoryZones);
    # everything else (mass/logT/logRho/he4/chemical composition/...) is
    # simply dropped rather than guessed at.
    has_profile_files = _has_profile_series(mesa_LOGS_directory)
    if has_profile_files:
        print("Loading Profiles")
        data_array_prof, chem_array, R_star_from_grid, R_star_from_grid_Rsun, elem_list, chem_abun_id, profiles, radial_remap_rsun \
                                             = loadMesaProfile(m , mesa_LOGS_directory, \
                                                        r_resolution = r_resolution,\
                                                        profile_names=profiles, \
                                                        r_grid_name=r_grid_name, \
                                                        age_indices = _age_indices)
    else:
        print("  X No profiles.index found in this LOGS directory - this run has no "
              "time-resolved profile data. Falling back to history-file zone data "
              "(burn/mixing regions) for whichever requested profile quantities are "
              "derivable that way.")
        data_array_prof, chem_array, R_star_from_grid, R_star_from_grid_Rsun, elem_list, chem_abun_id, profiles, radial_remap_rsun \
                                             = loadMesaProfileFromHistoryZones(m, \
                                                        r_resolution = r_resolution,\
                                                        age_indices = _age_indices, \
                                                        profile_names=profiles)

    print("Loading History")
    _data_t = loadMesaHistory(m, age_indices=_age_indices)

    _data_t.update({"logTeff": logTeff_values, "logTeff_color": logTeff_colors, "Rmax": R_star_from_grid[0,:], "Rmax_Rsun": R_star_from_grid_Rsun[0,:], "age": new_age_grid})

    # Core burning stage (Ben: "MESA tracks the core temperature and
    # density and it plots this showing which type of burning is
    # happening (H, He, C and O). Could you also extract this core
    # burning information from MESA models? Could you add this to the
    # prepped data?") - classified from this star's own core T/Rho
    # against the same fixed ignition-boundary curves MESA's own pgstar
    # TRho_Profile plot draws - see core_burning.py's own docstring for
    # the full derivation. Two possible column names for the exact same
    # quantity (confirmed identical values directly) - not every MESA
    # run's own history_columns.list includes both; prefer the more
    # readable "log_center_*" but fall back to "log_cntr_*" (confirmed
    # missing entirely for binary_norot_15days_12Msun_10Msun, whose own
    # history_columns.list only has the abbreviated spelling).
    _T_key = "log_center_T" if "log_center_T" in _data_t else "log_cntr_T"
    _Rho_key = "log_center_Rho" if "log_center_Rho" in _data_t else "log_cntr_Rho"
    if _T_key in _data_t and _Rho_key in _data_t:
        _data_t.update({
            "core_burning_stage": core_burning.classify_core_burning(
                _data_t[_T_key], _data_t[_Rho_key])
        })
        print(f"  Added core_burning_stage (from {_T_key}/{_Rho_key})")
    else:
        print("  X did not find log_center_T/log_cntr_T (or Rho) - core_burning_stage not added")

    # Surface rotation rate (Ben: visualize the stars' rotation as an arrow
    # above each star, longer when rotation is faster, absent entirely when
    # there's no rotation data). Not a history column in this project's MESA
    # output (loadMesaHistory's own "omega"/"v_rot" entries above are a dead
    # code path - see tulips3d-rotation-data-investigation memory) - the
    # only real rotation data is the PROFILE-level 'omega' column (rad/s),
    # confirmed present with real, evolving values whenever rotation_flag
    # was on for this run. Reduced to one scalar-per-time value (the
    # surface value) rather than baked as a full per-radius texture like
    # 'mass'/'logT'/etc., since only "how fast is this star spinning right
    # now" is needed for an arrow's length - see loadMesaProfileScalarSurface.
    omega_surf = None
    if has_profile_files:
        print("Loading rotation (profile 'omega', surface value)")
        omega_surf = loadMesaProfileScalarSurface(m, mesa_LOGS_directory, "omega", _age_indices)
    else:
        print("  X No profile files - skipping rotation (omega_surf needs real profile data)")
    if omega_surf is not None:
        _data_t.update({"omega_surf": omega_surf})
        print("  Added omega_surf (surface angular velocity, rad/s)")

    # Instantaneous orbital angular velocity (Ben: an option to visually
    # rotate the whole binary system around the CM over time, following the
    # true orbital motion). Circular-orbit assumption (matches every real
    # run in this project - "eccentricity" has never been found as an
    # actual history column, i.e. loadMesaHistory's own eccentricity entry
    # is always absent here, same dead-column situation as its omega/
    # v_rot/j_tot entries): omega_orb = 2*pi/period.
    #
    # NOT integrated over real elapsed time here (an earlier version did
    # this, producing a cumulative phase in radians) - tried and rejected:
    # since star_age spans the star's whole main-sequence lifetime while
    # the interesting mass-transfer phase is only its last sliver, the
    # log_to_end-resampled time grid jumps by TENS OF MILLIONS OF YEARS
    # between the first couple of frames, over which the system genuinely
    # completes on the order of BILLIONS of real orbits at an ~8-day
    # period - numerically fine (float64 handles it) but visually useless:
    # animating smoothly through those early frames would show a chaotic
    # blur of accumulated rotation baked into one small Time Index step.
    # Ben's fix: don't integrate real time at all - store just the raw,
    # per-frame instantaneous rate here (baked/normalized to [0,1] like any
    # other data_t scalar by the existing save_to_texture generic branch,
    # no special handling needed), and let the ADDON accumulate visible
    # rotation as a function of TIME INDEX STEPS instead of real seconds -
    # scaled by this shape (so the system visibly speeds up/slows down in
    # sync with the true relative orbital speed) but with an
    # artist-controlled overall rate (rotations per Time Index step) - see
    # generate_nodes.add_orbital_rotation_driver in the TULIPS-3D repo.
    if "period_days" in _data_t:
        period_sec = _data_t["period_days"] * 86400.0
        omega_orb = 2. * np.pi / period_sec  # rad/s
        _data_t.update({"omega_orb": omega_orb})
        print("  Added omega_orb (instantaneous orbital angular velocity, rad/s)")

    # Whether a "companion" implied by MESA's own binary history columns is
    # actually close enough to ever matter - a run can carry
    # star_1_mass/star_2_mass/binary_separation/point_mass_index columns
    # purely because it was built on MESA binary-module boilerplate (copying
    # a binary work directory as a convenient template) while really being
    # evolved as an effectively single star, with the "companion" parked at
    # an astronomically irrelevant distance (e.g.
    # MESA_data/production/example_models_rob_single: companion frozen at
    # the SAME mass as star 1, separation ~2.5 MILLION Rsun the entire run -
    # over 1000x this star's own closest-ever separation/radius ratio in a
    # genuinely interacting run like example_models_rob_binary, which tops
    # out at ~890x even at its narrowest). Require the separation to come
    # within this many stellar radii at its closest point in the run before
    # trusting any of the binary-specific detection below - otherwise a
    # non-interacting placeholder companion gets rendered as a real (if
    # zero-radius) second star in the web viewer.
    MAX_NONINTERACTING_SEPARATION_TO_RADIUS_RATIO = 2000
    _has_interacting_companion = True
    # Only trust this ratio when we actually have a real radius to compare
    # against - a run with no profile files falls back to history-zone
    # data (loadMesaProfileFromHistoryZones) and can legitimately have
    # R_star_from_grid_Rsun be all-zero if its history file also lacks
    # log_R. Without that guard, dividing by the np.maximum(..., 1e-10)
    # floor would make the ratio enormous for EVERY run missing radius
    # data, silently mis-flagging even a genuinely close, interacting
    # binary as "non-interacting" with no way to tell the two situations
    # apart - safer to just skip the check (keep trusting the column-
    # presence detection below, the pre-this-fix behavior) when we can't
    # actually measure it.
    if "binary_separation" in _data_t and np.max(R_star_from_grid_Rsun[0, :]) > 0:
        _sep_to_radius = _data_t["binary_separation"] / np.maximum(R_star_from_grid_Rsun[0, :], 1e-10)
        _min_sep_to_radius = float(np.min(_sep_to_radius))
        if _min_sep_to_radius > MAX_NONINTERACTING_SEPARATION_TO_RADIUS_RATIO:
            _has_interacting_companion = False
            print(f"  ! binary_separation never comes within "
                  f"{MAX_NONINTERACTING_SEPARATION_TO_RADIUS_RATIO}x this star's own radius "
                  f"(closest: {_min_sep_to_radius:.0f}x) - treating as a non-interacting/absent "
                  f"companion, not a real binary")

    # Roche lobe geometry (physically-accurate equipotential surface, not
    # just the Eggleton-formula scalar MESA already gives us in rl_1/rl_2) -
    # only possible/meaningful for a binary with both masses and the orbital
    # separation available. See roche_lobe.py for the actual math. Computed
    # for BOTH stars in every pass (regardless of whether mesa_LOGS_directory
    # is star 1's or star 2's own LOGS dir) since MESA's binary history
    # columns (masses, separation, r1, r2) are already replicated in both
    # stars' own history files - same reasoning as why r1 AND r2 already end
    # up in _data_t above regardless of which star this is.
    data_rochelobe_shape_1 = None
    data_rochelobe_shape_2 = None
    if _has_interacting_companion and all(k in _data_t for k in ("star_1_mass", "star_2_mass", "binary_separation", "r1")):
        m1 = _data_t["star_1_mass"]
        m2 = _data_t["star_2_mass"]
        sep = _data_t["binary_separation"]  # Rsun
        q1 = m2 / m1  # star 1's own lobe: companion(2)/self(1)
        q2 = m1 / m2  # star 2's own lobe: companion(1)/self(2)

        r_grid_1, x_l1 = roche_lobe.roche_lobe_radius_grid(q1, n_theta_rochelobe, n_phi_rochelobe)
        r_grid_2, _ = roche_lobe.roche_lobe_radius_grid(q2, n_theta_rochelobe, n_phi_rochelobe)
        data_rochelobe_shape_1 = r_grid_1 * sep[:, None, None]  # Rsun
        data_rochelobe_shape_2 = r_grid_2 * sep[:, None, None]  # Rsun

        # L1's position relative to the center of mass, in Rsun, signed along
        # the same X axis convention the two stars already use (star 1 sits
        # at -r1, star 2 at +r2 - see add_geo_nodes_profile's distance_sign
        # in the TULIPS-3D addon): x_l1 is measured from star 1 toward star
        # 2, so L1's absolute position is star 1's own position (-r1) plus
        # that offset.
        L1_dist_from_1 = x_l1 * sep  # Rsun, from star 1 toward star 2
        _data_t.update({"L1_dist_from_CM": -_data_t["r1"] + L1_dist_from_1})
        print("  Added Roche lobe shape grids and L1_dist_from_CM")

        # Potential AT L1, using the same softening as the potential-surface
        # height field (roche_potential_surface_grid below) so a curve drawn
        # at this exact height lands precisely on that surface's own L1
        # elevation - not the true unsoftened critical potential, which
        # would be a hair off from where the softened landscape actually
        # sits. Dimensionless, uniformly negative (like the potential grid
        # itself) - baked via the same abs-max convention as L1_dist_from_CM
        # is NOT appropriate here (that one swings sign; this one doesn't),
        # see the "phi_l1_softened" branch in save_to_texture below instead.
        _data_t.update({
            "phi_l1_softened": roche_lobe.roche_potential_softened(x_l1, 0., 0., q1, potential_softening)
        })
        print("  Added Phi(L1) (softened)")

        # L2/L3 (outer Lagrange points, beyond star 2 / star 1 respectively
        # along the line joining the stars) - exact critical points via
        # root-finding (unlike L4/L5, there's no closed form). Computed for
        # ALL frames up front so the potential-surface domain (x_range/
        # y_range below) can be widened to comfortably contain them (Ben:
        # "increase the potential wireframe further in the +/-x directions",
        # later "make the grid cover the L2 and L3 curves") - unlike L4/L5's
        # fixed position, x_l2/x_l3 depend on q1, which varies over the run
        # as mass transfer proceeds, so the margin has to be based on the
        # actual worst-case extent seen in THIS run, not a universal
        # constant.
        x_l2 = roche_lobe.find_L2(q1)
        x_l3 = roche_lobe.find_L3(q1)
        phi_l1_true = roche_lobe.roche_potential(x_l1, 0., 0., q1)  # unsoftened - for the equipotential backoff below
        phi_l2_true = roche_lobe.roche_potential(x_l2, 0., 0., q1)
        phi_l3_true = roche_lobe.roche_potential(x_l3, 0., 0., q1)
        _data_t.update({
            "phi_l2_softened": roche_lobe.roche_potential_softened(x_l2, 0., 0., q1, potential_softening),
            "phi_l3_softened": roche_lobe.roche_potential_softened(x_l3, 0., 0., q1, potential_softening),
        })
        print("  Added Phi(L2)/Phi(L3) (softened)")

        # L2/L3's position relative to the CM, in Rsun - same signed
        # convention as L1_dist_from_CM above, for a small marker object at
        # each (Ben: "make a marker for the L2 and L3 locations just as for
        # the L1"). Both are always on the same side of the CM regardless
        # of q (x_l2>1 always -> always beyond star 2's side; x_l3<0 always
        # -> always beyond star 1's side) so, unlike L1_dist_from_CM, these
        # never swing sign - still baked via the same abs-max branch below
        # for consistency/safety, not because it's strictly required here.
        _data_t.update({
            "L2_dist_from_CM": x_l2 * sep - _data_t["r1"],
            "L3_dist_from_CM": x_l3 * sep - _data_t["r1"],
        })
        print("  Added L2_dist_from_CM/L3_dist_from_CM")

        # L2/L3 "outer" equipotential rings - a closed contour just inside
        # (Phi a small fraction below) each critical value, since the EXACT
        # critical potential is itself a degenerate/pinched contour (same
        # reasoning as the theta=0 pole special-case in
        # roche_lobe_radius_grid, just pinching at the L2/L3 point instead
        # of L1). Uses roche_lobe.equipotential_boundary_xy per frame (not
        # vectorizable across frames like the rest of this module - it does
        # a flood-fill + boundary trace per frame - but fast, a few ms per
        # frame even at n_grid=140). Falls back to the previous frame's ring
        # on a rare failure (e.g. an unexpectedly extreme mass ratio pushing
        # the region to touch the search-grid edge) rather than crashing the
        # whole data-prep run over one frame.
        #
        # Computed HERE (before x_range/y_range below) using a generous,
        # independent search domain - not the final display domain, which
        # is only known once the rings' own extent is known (a chicken-and-
        # egg problem otherwise).
        #
        # n_theta_equipot/backoff_frac tuned together (Ben: "the other two
        # [equipotential lines] are not going through L2 and L3... it would
        # be nice to show the equipotential lines that include L2 and L3").
        # Verified empirically (not just by inspection) which of the two
        # actually limits how close the ring can get to the true L2/L3
        # point: contrary to the initial assumption, it's n_theta - the
        # ANGULAR sample density around the loop - not n_grid (the
        # flood-fill's own resolution). At the previous n_theta=200,
        # min-distance-to-L2 stayed stuck around ~0.03-0.06 (separation
        # units) no matter how far backoff_frac was pushed down or n_grid
        # was raised, because no sampled point happened to land near the
        # narrow neck; raising n_theta to 2000 (cheap - a few tens of ms
        # per frame even at n_grid's own default 320) let a real sample
        # point land within ~0.005-0.01 of the true point once backoff_frac
        # was also tightened. Can't reach exactly 0 - see this block's own
        # first comment/equipotential_boundary_xy's docstring: the EXACT
        # critical potential through a saddle point (L2/L3, same as L1) is
        # a genuinely self-intersecting/degenerate contour, not a simple
        # closed loop a flood-fill boundary trace can represent - so this
        # is "as close as numerically well-posed", not a remaining tuning
        # gap.
        n_theta_equipot = 2000
        backoff_frac = 0.001  # small: stays close to the true critical value while avoiding its exact (degenerate) pinch
        # Ben, after the n_theta/backoff tightening above: "the resolution of
        # the equipotentials going through L2 and L3 is very low" - this is a
        # SEPARATE issue from the L2/L3-proximity one above: the ring's own
        # SHAPE is visibly jagged/staircased on screen (equipotential_boundary_xy's
        # docstring already covers why: _moore_boundary_trace walks pixel-to-
        # pixel on the flood-filled grid, so its raw output is grid-quantized).
        # Measured directly (roche_lobe module, small-scale testing):
        # raising n_grid past its default 320 barely helps once >~640 (the
        # per-point deviation from a heavily-smoothed reference plateaus
        # around 640, doesn't improve further even at 1920 - it's not a
        # spatial-grid-resolution problem, arc-length resampling to n_theta
        # points doesn't fix a staircase either, exactly as the docstring
        # already notes). smooth_window (the circular moving-average) is the
        # real lever: raising it from the default 9 to 41 roughly halves the
        # worst-case per-point deviation. Going much higher (81-150) smooths
        # further but starts eating back the L2/L3-proximity gain from the
        # n_theta/backoff_frac tightening just above (min-distance-to-L2
        # grows ~2-4x at smooth_window=41 vs. 9, tested across q=0.3-5.0) -
        # 41 was chosen as the point past which returns diminish while still
        # staying well inside the tightened band (comfortably tighter than
        # the pre-tightening baseline of ~0.03-0.06).
        smooth_window_equipot = 41
        ring_search_pad = 1.0  # generous margin beyond x_l2/x_l3 for the search grid itself (independent of the final display x_pad below)
        ring_domain_x = (float(x_l3.min() - ring_search_pad), float(x_l2.max() + ring_search_pad))
        ring_domain_y = (-3.0, 3.0)  # generous fixed range - verified safe across q=0.1-10 (this project's actual MESA range)
        (_, l4_y), (l5_x, l5_y) = roche_lobe.l4_l5_positions()
        seed_xy = (0.5, l4_y)  # L4 - the domain's own potential max away from the two singularities, always "inside"
        n_frames_binary = len(q1)
        ring_l2 = np.zeros((n_frames_binary, n_theta_equipot, 2))
        ring_l3 = np.zeros((n_frames_binary, n_theta_equipot, 2))
        for t in range(n_frames_binary):
            phi_target_l2 = phi_l2_true[t] - backoff_frac * abs(phi_l2_true[t] - phi_l1_true[t])
            phi_target_l3 = phi_l3_true[t] - backoff_frac * abs(phi_l3_true[t] - phi_l1_true[t])
            try:
                ring_l2[t] = roche_lobe.equipotential_boundary_xy(
                    q1[t], phi_target_l2, ring_domain_x, ring_domain_y, seed_xy,
                    n_theta=n_theta_equipot, smooth_window=smooth_window_equipot)
            except ValueError as e:
                print(f"  X L2 ring failed at frame {t} ({e}) - reusing previous frame")
                ring_l2[t] = ring_l2[t-1] if t > 0 else 0.
            try:
                ring_l3[t] = roche_lobe.equipotential_boundary_xy(
                    q1[t], phi_target_l3, ring_domain_x, ring_domain_y, seed_xy,
                    n_theta=n_theta_equipot, smooth_window=smooth_window_equipot)
            except ValueError as e:
                print(f"  X L3 ring failed at frame {t} ({e}) - reusing previous frame")
                ring_l3[t] = ring_l3[t-1] if t > 0 else 0.
        data_rochelobe_l2_ring = ring_l2 * sep[:, None, None]  # Rsun (scales both x and y)
        data_rochelobe_l3_ring = ring_l3 * sep[:, None, None]
        print(f"  Added L2/L3 equipotential rings ({n_frames_binary} frames, {n_theta_equipot} points each)")

        # Full Roche potential "landscape" (a height-field surface plot of
        # the whole potential, not just the single Roche-lobe equipotential
        # contour above) - a visualization aid, prototype stage (Ben: "using
        # the MESA data, reproduce the 3d plotted full roche potential in
        # Blender"). Shared between both stars (like the Roche lobe shape
        # grids), computed once here using q1 (star 1 at the origin, the
        # convention roche_potential_surface_grid/l4_l5_positions assume).
        # x_range/y_range cover the ACTUAL computed extent of the L2/L3
        # rings above (which, thanks to equipotential_boundary_xy's small
        # backoff, can reach marginally past x_l2/x_l3 themselves) unioned
        # with the L4/L5-based extent, so the grid is guaranteed - by
        # construction, not by a hopeful margin guess - to fully contain
        # both rings (Ben: "make the grid cover the L2 and L3 curves").
        margin_y = 1.3  # L4/L5's own margin, per Ben's original request - kept as a floor even where the rings don't reach this far
        pad = 0.3  # a bit further than whichever (ring or L4/L5) extent ends up larger, in both x and y
        x_min = min(float(ring_l2[:, :, 0].min()), float(ring_l3[:, :, 0].min()), float(x_l3.min()))
        x_max = max(float(ring_l2[:, :, 0].max()), float(ring_l3[:, :, 0].max()), float(x_l2.max()))
        y_min = min(float(ring_l2[:, :, 1].min()), float(ring_l3[:, :, 1].min()), l5_y * margin_y)
        y_max = max(float(ring_l2[:, :, 1].max()), float(ring_l3[:, :, 1].max()), l4_y * margin_y)
        x_range = (x_min - pad, x_max + pad)
        y_range = (y_min - pad, y_max + pad)
        potential_grid = roche_lobe.roche_potential_surface_grid(
            q1, x_range, y_range, n_x=n_x_potential, n_y=n_y_potential, softening=potential_softening)[0]
        data_rochelobe_potential_grid = potential_grid  # dimensionless (G(M1+M2)=1, a=1) - NOT yet scaled to physical units
        print(f"  Added Roche potential surface grid (x_range={x_range}, y_range={y_range})")

        # Mass-transfer-stream particle pool (Ben: "I want the donor to
        # emit particles towards the accretor... governed by the potential
        # you calculated" - then: "start with a slow launch seed so that
        # particles get captured (through a rosette) onto the accretor" -
        # then, after the rosette-producing Coriolis term turned out to
        # make capture highly q-sensitive: "let's take out the Coriolis
        # force, that should simplify things. The first thing I want is to
        # show the mass transfer between the stars"). Corotating-frame
        # trajectories under gravity alone by default (include_coriolis
        # left at its own default, False) - see mass_transfer_particles.py's
        # own module docstring for the full reasoning/history. Baked at a
        # small number of representative "pool keyframes" (n_pool_keyframes
        # below), NOT one full trajectory rebake per resampled MESA frame -
        # q only drifts slowly frame-to-frame (mass transfer is gradual),
        # so a per-frame rebake at this project's usual t_resolution~1000
        # would cost several GB for no visual benefit. The particle COUNT
        # actually visible at any moment is meant to track mdot at full
        # existing time resolution instead (a live, Blender-side thinning
        # of this same baked pool - see
        # mass_transfer_particles.bake_particle_pool's own docstring) -
        # that's the part that actually needs every frame, not the
        # trajectory shape itself. dt/n_local_steps/capture_radius all left
        # at bake_particle_pool's own (validated) defaults, not overridden
        # here.
        n_pool_keyframes = min(30, n_frames_binary)
        pool_keyframe_indices = np.unique(np.linspace(0, n_frames_binary - 1, n_pool_keyframes).astype(int))
        pool = mass_transfer_particles.bake_particle_pool(q1[pool_keyframe_indices], n_particles_per_frame=30, seed=0)
        # Rsun, same per-keyframe separation scaling as the L2/L3 rings above
        # (dimensionless CR3BP units -> physical units, one sep value per
        # pool keyframe since sep itself drifts slowly too over the run).
        data_particle_pool_trajectory = pool["trajectory"] * sep[pool_keyframe_indices][:, None, None, None]
        # alive mask (1 while flying, 0 once captured/fell back/escaped) -
        # baked into the texture's alpha channel at save time, not stored
        # separately, but computed here from alive_until/n_local_steps.
        n_local_steps = pool["trajectory"].shape[2] - 1
        step_idx = np.arange(n_local_steps + 1)[None, None, :]
        data_particle_pool_alive_mask = (step_idx <= pool["alive_until"][:, :, None]).astype(np.float32)
        print(f"  Baked mass-transfer particle pool ({len(pool_keyframe_indices)} pool keyframes, "
              f"{pool['trajectory'].shape[1]} particles/keyframe, {n_local_steps} local steps, "
              f"{100.*(pool['death_reason']=='captured').mean():.0f}% captured)")
    else:
        print("  X Skipped Roche lobe geometry (not enough binary data present)")
        data_rochelobe_potential_grid = None
        data_rochelobe_l2_ring = None
        data_rochelobe_l3_ring = None
        x_range, y_range = None, None
        data_particle_pool_trajectory = None
        data_particle_pool_alive_mask = None
        pool_keyframe_indices = None

    print(_age_indices)
    print(type(_age_indices))
    print(type(_age_indices[0]))
    print()

    # Which star (if any) is a MESA point-mass companion - no real stellar
    # model, no LOGS/history/profile data of its own at all (e.g.
    # MESA_data/example_models_rob/binary: evolve_both_stars=.false.,
    # star 2 is an 8.8 Msun point mass, point_mass_index constant at 2 for
    # the whole run). 0 (MESA's own "neither star" value) when the column
    # is absent entirely, matching every normal full-binary run in this
    # project. Read as a run-wide SCALAR (not baked into _data_t as a
    # per-frame array) - see blender_keys_prep.py's own point_mass_index
    # doc comment for why.
    point_mass_star = 0
    if _has_interacting_companion and "point_mass_index" in m.hist.keys():
        _pmi_values = np.unique(m.hist.point_mass_index)
        if len(_pmi_values) > 1:
            print(f"  ! point_mass_index is NOT constant over this run ({_pmi_values}) - "
                  f"using its value at the final model")
            point_mass_star = int(m.hist.point_mass_index[-1])
        else:
            point_mass_star = int(_pmi_values[0])
        if point_mass_star != 0:
            print(f"  Star {point_mass_star} is a point-mass companion (point_mass_index={point_mass_star})")

    result = {\
            "info":"",\
            "MESA_file": mesa_LOGS_directory,\
            "filename_history":filename_history,\
            "r_label": r_grid_name,\
            "age": new_age_grid,\
            "age_indices": list(_age_indices),\
            key.prof_labels: profiles,\
            key.chem_elem_labels: elem_list,\
            key.t_resolution: t_resolution, \
            key.t_resolution_orig: t_resolution_orig, \
            key.time_scale_type: time_scale_type, \
            key.r_resolution: r_resolution,\
            key.point_mass_index: point_mass_star,\
            key.data_prof_t_r: data_array_prof,\
            key.data_chem_t_r: chem_array,\
            key.data_chem_abun_id: chem_abun_id,\
            key.data_r_max: R_star_from_grid,\
            key.data_r_max_Rsun: R_star_from_grid_Rsun,\
            key.data_t: _data_t\
            }
    if radial_remap_rsun is not None:
        # See loadMesaProfile's own comment - the true (non-uniform)
        # physical radius in Rsun at each (time, r-index) grid point,
        # since the grid itself is uniform in r_grid_name's coordinate
        # (e.g. enclosed mass), not radius. web_export.py keys this off
        # the raw "data_radial_remap_rsun" dict key directly (not a
        # blender_keys_prep.py key constant), matching what
        # TULIPS-3D-WEB's profileView.js/radialScale.js already read.
        result["data_radial_remap_rsun"] = radial_remap_rsun
    # See mixing_types.py - which of the two MESA mixing_type int->name
    # tables this run's own "mixing_type" column (if present) uses. Raw
    # string key (not a blender_keys_prep.py constant), matching
    # "data_radial_remap_rsun" above - web_export.py reads it the same way.
    result["mixing_type_table"] = mixing_type_table
    if data_rochelobe_shape_1 is not None:
        result.update({
            key.data_rochelobe_shape_1: data_rochelobe_shape_1,
            key.data_rochelobe_shape_2: data_rochelobe_shape_2,
            key.nr_theta_points_rochelobe: n_theta_rochelobe,
            key.nr_phi_points_rochelobe: n_phi_rochelobe,
        })
    if data_rochelobe_potential_grid is not None:
        result.update({
            key.data_rochelobe_potential_grid: data_rochelobe_potential_grid,
            key.nr_x_points_potential: n_x_potential,
            key.nr_y_points_potential: n_y_potential,
            key.potential_x_range: x_range,
            key.potential_y_range: y_range,
            key.data_rochelobe_l2_ring: data_rochelobe_l2_ring,
            key.data_rochelobe_l3_ring: data_rochelobe_l3_ring,
            key.nr_theta_points_equipotential: n_theta_equipot,
        })
    if data_particle_pool_trajectory is not None:
        result.update({
            key.data_particle_pool_trajectory: data_particle_pool_trajectory,
            "_particle_pool_alive_mask": data_particle_pool_alive_mask,  # internal-only, not baked directly - see save_to_texture
            # .tolist() (not the raw int64 array) - the addon assigns every
            # top-level key as a Blender custom ID-property
            # (Object.__setitem__), and a bare numpy INTEGER array hits a
            # different (untested-by-any-other-key-in-this-project, since
            # every other baked array here is float64) code path there that
            # raises "numpy.int64 has no len()" - a plain list of native
            # Python ints sidesteps it entirely, same as "age_indices" above.
            key.particle_pool_keyframe_indices: pool_keyframe_indices.tolist(),
            key.particle_pool_n_particles: data_particle_pool_trajectory.shape[1],
            key.particle_pool_n_local_steps: n_local_steps,
            key.particle_pool_local_dt: pool["local_dt"],
            key.particle_pool_launch_speed: mass_transfer_particles.DEFAULT_LAUNCH_SPEED,
        })
    return result

def _has_profile_series(mesa_LOGS_directory):
    '''Whether this LOGS directory has an actual time-resolved profile
    series (a profiles.index file, plus whichever profileN.data files it
    indexes) that mesaPlot's own loadProfile()/_find_profile() can read.
    Some MESA runs are deliberately configured with profile_interval=-1
    (never write a profile DURING the run) and only write a single
    final-state profile elsewhere via write_profile_when_terminate (e.g.
    a "profile_end.data" that profiles.index never indexed at all) - see
    MESA_data/example_models_rob's own investigation. Checking for
    profiles.index directly (rather than, say, try/except-ing
    _find_profile) is simplest and matches exactly what mesaPlot's own
    _loadProfileIndex needs: a bare np.genfromtxt(f + "/profiles.index"),
    which raises if the file is missing.'''
    return os.path.isfile(os.path.join(mesa_LOGS_directory, "profiles.index"))


def _find_profile(m, mesa_LOGS_directory, time_ind=0):
    '''Loads (into m.prof, mesaPlot's own shared-state convention) whichever
    saved MESA profile is closest to age_indices' time_ind-th history row,
    and returns it. Module-level (not a closure) so both loadMesaProfile and
    loadMesaProfileScalarSurface can share the exact same profile-lookup
    behavior.'''
    model_number = m.hist.model_number[time_ind]
    m.loadProfile(num=model_number, f=mesa_LOGS_directory, silent=True)
    return m.prof


def loadMesaProfileScalarSurface(m, mesa_LOGS_directory, column_name, age_indices):
    '''Reads one profile column's SURFACE value (zone=1, i.e. index 0 in
    MESA's own raw profile ordering - profiles list the surface first and
    the center last, before any radius-ascending flip like loadMesaProfile
    does for its r-grid interpolation) at each of the given age_indices.
    Returns a plain 1D array of length len(age_indices) - NOT a full
    per-radius grid like loadMesaProfile - suitable for storing directly in
    a data_t-style scalar-per-time dict (e.g. for a quantity that's more
    naturally "one representative value per timestep" than a whole radial
    profile, like a star's surface rotation rate).

    Returns None (with an explanatory print) if column_name isn't present
    in the profile data at all, or if every value comes out non-positive
    (e.g. rotation physics was off for this run, or the star never actually
    spun up) - so save_to_texture's plain max-normalization doesn't divide
    by zero. Callers should only add the result to data_t when it's not
    None, exactly mirroring loadMesaHistory's "column not found -> key
    simply absent, no placeholder" idiom for optional data.'''
    _prof = _find_profile(m, mesa_LOGS_directory, time_ind=age_indices[0])
    if column_name not in _prof.data.dtype.names:
        print(f"  X did not find profile column '{column_name}' - skipping "
              f"(rotation physics was probably off for this run)")
        return None

    values = np.zeros(len(age_indices))
    for i, t in enumerate(age_indices):
        prof = _find_profile(m, mesa_LOGS_directory, time_ind=t)
        values[i] = prof.data[column_name][0]  # zone 1 = surface

    if np.max(values) <= 0:
        print(f"  X profile column '{column_name}' is all zero/negative - "
              f"skipping (star isn't actually rotating in this run)")
        return None

    return values


# Which convertMesaData-facing profile names have a "zoned profile"
# substitute bakeable from the history file alone (see
# _loadZoneDataFromHistory), and which (qtop, type) history-column prefix
# family backs each one.
_HISTORY_ZONE_FAMILIES = {
    "en": ("burn_qtop_", "burn_type_"),
    "mixing_type": ("mix_qtop_", "mix_type_"),
}


def loadMesaProfileFromHistoryZones(m, r_resolution, age_indices, profile_names):
    """Fallback for loadMesaProfile() when this run has no time-resolved
    profile series at all (_has_profile_series() is False - e.g. a run
    with profile_interval=-1 that only ever wrote one final-state
    profile, never indexed in a profiles.index). Reconstructs whichever
    of the requested profile_names have a low-resolution profile proxy
    baked into the history file itself, as MESA's own zoned burn/mix
    region columns (burn_qtop_N/burn_type_N for "en", mix_qtop_N/
    mix_type_N for "mixing_type" - see _loadZoneDataFromHistory, which
    this generalizes from the existing loadMesaEnergyData). Genuine
    structural profile quantities (mass/logT/logRho/he4/...) have no such
    proxy and are simply dropped, with a clear message, rather than
    guessed at - likewise chemical composition, which the history file
    only carries as single-point center_*/surface_* values (see
    MESA_data/example_models_rob's own investigation), not a zoned
    profile like burn/mix.

    Returns the exact same 7-tuple shape as loadMesaProfile (data_array,
    chem_array, R_star_from_grid, R_star_from_grid_Rsun, elem_list,
    chem_abun_id, profile_names) so loadMesaData can treat either path
    the same way - chem_array/chem_abun_id/elem_list all come back EMPTY
    (zero isotopes - no composition profile is available at all here),
    which save_to_texture already knows to skip (same "absent -> just
    skip" idiom used throughout this pipeline for optional data).

    "mass" is special-cased (NOT dropped like logT/logRho/he4/... below):
    every per-frame grid this function builds is already, BY CONSTRUCTION,
    uniform in enclosed-MASS (burn_qtop_N/mix_qtop_N are mass fractions,
    see _loadZoneDataFromHistory), so the enclosed mass at grid index i is
    exactly known - not a proxy/approximation at all, just the grid's own
    coordinate. This "mass" row is what the web viewer's default "Enclosed
    Mass" radial mode reads to position each point (see TULIPS-3D-WEB's
    profileView.js massProfileIndex) - omitting it (the original bug here)
    silently fell through to that viewer's OTHER, uniform-RADIUS fallback
    positioning instead, which is wrong for a mass-uniform grid: it
    visually spread out the core-concentrated burning/mixing zones over
    far more of the apparent RADIUS than they actually occupy (Ben: "the
    energy generation seems to be red for over half the radius ... this
    should be focussed much more in the core")."""
    available = [
        name for name in profile_names
        if name == "mass" or (name in _HISTORY_ZONE_FAMILIES and _history_zone_data_available(m, _HISTORY_ZONE_FAMILIES[name][0]))
    ]
    for name in profile_names:
        if name in available:
            continue
        reason = ("this run's history file doesn't have that zone family either"
                   if name in _HISTORY_ZONE_FAMILIES else
                   "no zoned profile proxy exists for it in the history file at all "
                   "(only 'mass', 'en' and 'mixing_type' do)")
        print(f"  X '{name}' not available without real profile files - {reason} - dropping")
    profile_names = available

    if not profile_names:
        raise RuntimeError(
            "No profile files AND no history-file zone data (burn_qtop_*/mix_qtop_*) "
            "found either - nothing to build a profile from at all. Add "
            "'mixing_regions 40'/'burning_regions 40' to this run's history_columns.list "
            "(requires a rerun), or provide real profile files."
        )

    n_t = len(age_indices)
    data_array = np.zeros((len(profile_names), n_t, r_resolution))
    R_star_from_grid = np.zeros((len(profile_names), n_t))
    R_star_from_grid_Rsun = np.zeros((len(profile_names), n_t))

    # There's no per-zone Rsun info in the burn/mix history columns at all
    # (qtop is a MASS fraction, not a radius) - fall back to the single
    # whole-star surface radius (Rsun) the history file has directly, same
    # value broadcast across every included profile row (same redundancy
    # web_export.py's own docstring already notes for the normal
    # real-profile path).
    if "log_R" in m.hist.keys():
        r_rsun_t = 10. ** m.hist.log_R[age_indices]
    else:
        print("  X No log_R history column either - R_star_from_grid_Rsun will be all zero")
        r_rsun_t = np.zeros(n_t)

    sm = m.hist.star_mass
    for i_name, name in enumerate(profile_names):
        if name == "mass":
            # The grid's own coordinate (see this function's own
            # docstring) - not read from any burn/mix zone columns at
            # all, just the same [0, star_mass] span every OTHER row's
            # own _loadZoneDataFromHistory call independently rebuilds
            # its grid over for this same frame.
            for i, t in enumerate(age_indices):
                data_array[i_name, i, :] = np.linspace(0., sm[t], num=r_resolution)
                R_star_from_grid[i_name, i] = sm[t]
            R_star_from_grid_Rsun[i_name, :] = r_rsun_t
            continue
        qtop_prefix, qtype_prefix = _HISTORY_ZONE_FAMILIES[name]
        interp_kind = "nearest" if name == "mixing_type" else "linear"
        for i, t in enumerate(age_indices):
            _R_max, _prop = _loadZoneDataFromHistory(m, t, r_resolution, qtop_prefix, qtype_prefix, interp_kind=interp_kind)
            data_array[i_name, i, :] = _prop
            R_star_from_grid[i_name, i] = _R_max
        R_star_from_grid_Rsun[i_name, :] = r_rsun_t

    elem_list = []
    chem_array = np.zeros((0, n_t, r_resolution))
    chem_abun_id = np.zeros((n_t, r_resolution, 0))

    # There's no per-zone Rsun info in the burn/mix history columns at
    # all (see this function's own docstring) - no real radial remap is
    # derivable here, so the web/addon viewers keep using their existing
    # uniform-spacing fallback for this run (the "mass" row above already
    # makes Enclosed Mass mode correct; Physical Radius mode stays an
    # approximation for runs with no real profile files).
    radial_remap_rsun = None

    return data_array, chem_array, R_star_from_grid, R_star_from_grid_Rsun, elem_list, chem_abun_id, profile_names, radial_remap_rsun


def loadMesaProfile(m, mesa_LOGS_directory, profile_names, \
                    r_resolution,
                    r_grid_name, age_indices):
    """Reads in a profile data from a mesa file"""

    find_profile = _find_profile

    _prof = find_profile(m, mesa_LOGS_directory)
    r_grid = _prof.data[r_grid_name][:]
    print("Profile data keys:", _prof.data.dtype.names)
    print()

    chem_prof = True
    if chem_prof:
        p = mp.plot(rcparams_fixed=False)
        elem_list = p._listAbun(_prof)
        # Remove "neut", "prot", and ionized hydrogen from the list of isotopes
        if "neut" in elem_list:
            elem_list.remove("neut")
        if "prot" in elem_list:
            elem_list.remove("prot")
        if "h1_1" in elem_list:
            elem_list.remove("h1_1")

    # Not every MESA run's own profile_columns.list enables every column
    # convertMesaData's default `profiles` list asks for (e.g. "mixing_type"
    # is absent entirely for some older/differently-configured runs, like
    # binary_spin_contact_8.4days_5Msun_3.125Msun_v2's) - drop any requested
    # name this run genuinely doesn't have (same "column not found -> just
    # absent, no placeholder" idiom loadMesaHistory already uses for its own
    # optional columns), rather than crash or ship a column that's secretly
    # all-NaN. "en" is exempt - it's computed by loadMesaEnergyData, not a
    # raw profile column, so it's never actually looked up by name here.
    profile_names = [
        pname for pname in profile_names
        if pname == "en" or pname in _prof.data.dtype.names
    ]

    # DOING THE PROFILES
    print("Working on profile data")

    # This will contain the MESA data in the new resolutions
    data_array = np.zeros((len(profile_names), len(age_indices), r_resolution))

    # This will contain the max Radius at each time index
    R_star_from_grid = np.zeros((len(profile_names), len(age_indices)))
    R_star_from_grid_Rsun = np.zeros((len(profile_names), len(age_indices)))

    for i_prof_name, pname in enumerate(profile_names):
        for i, t in enumerate(age_indices):
            if pname == "en":
                _R_max, _prop = loadMesaEnergyData(m, t, r_resolution)
            else:
                prof = find_profile(m, mesa_LOGS_directory, time_ind=t)
                _r = prof.data[r_grid_name][:]
                _r_Rsun = 10**prof.data["logR"][:] # log_R ! log10 radius in Rsun units

                _prop = prof.data[pname][:]

                # If the order is descending, flip the arrays
                if _r[0] > _r[-1]: 
                    _r = np.flip(_r)
                    _r_Rsun = np.flip(_r_Rsun)
                    _prop = np.flip(_prop)
                # If there is no element at r=0.0, add it
                if _r[0] != 0.: 
                    _r = np.concatenate([[0.],_r])
                    _r_Rsun = np.concatenate([[0.],_r_Rsun])
                    _prop = np.concatenate([[_prop[0]],_prop])

                _new_r = np.linspace(min(_r), max(_r), num=r_resolution)

                # print(i_prof_name, prop.shape)
                # mixing_type is a categorical code (see this function's
                # caller for the full 0-10 mapping) - linearly interpolating
                # between e.g. "no_mixing"=0 and "convective_mixing"=1 would
                # invent a meaningless 0.5, so resample it to the nearest
                # existing zone instead, same as chem_abun's own species IDs.
                interp_kind = "nearest" if pname == "mixing_type" else "linear"
                f = interp1d(_r, _prop, kind=interp_kind, bounds_error=False, fill_value=np.nan)
                _prop = f(_new_r)
                _R_max = max(_r)

                f = interp1d(_r, _r_Rsun, bounds_error=False, fill_value=np.nan)
                _r_Rsun = f(_new_r)
                _R_max_Rsun = max(_r_Rsun)

            R_star_from_grid[i_prof_name,i] = _R_max
            R_star_from_grid_Rsun[i_prof_name,i] = _R_max_Rsun
            data_array[i_prof_name,i,:] = _prop

    # The true (non-uniform) physical radius in Rsun at each (time,
    # r-index) grid point - needed because the grid above is built
    # uniform in r_grid_name's own coordinate (e.g. "mass"/enclosed mass
    # by default), NOT uniform in radius. Burning/mixing/composition are
    # all heavily concentrated in a small MASS fraction that is an even
    # smaller RADIUS fraction (most of a star's mass sits in its dense
    # core), so without this remap the web/addon viewers' "Physical
    # Radius (Rsun)" mode plots this profile data as if grid index i
    # were at a uniformly-spaced radius i/(r_resolution-1)*R_max, which
    # smears core-concentrated quantities out over far more of the
    # apparent radius than they actually occupy (Ben: "the webapp shows
    # the nuclear burning the same way as for enclosed mass ... it is
    # not enclosed so close to the core" - confirmed by comparing against
    # the raw profile's own eps_nuc-vs-radius, which is concentrated
    # within less than 0.3% of the star's radius). Computed once per time
    # index here (independent of which profile_names were requested -
    # same r_grid_name/logR columns every pname's own loop iteration
    # above reads), normalized per-frame to max==1.0 at the outer
    # boundary - the convention TULIPS-3D-WEB's profileView.js already
    # expects (see export_for_web.py's own data_radial_remap_rsun
    # comment).
    radial_remap_rsun = np.zeros((len(age_indices), r_resolution))
    for i, t in enumerate(age_indices):
        prof = find_profile(m, mesa_LOGS_directory, time_ind=t)
        _r = prof.data[r_grid_name][:]
        _r_Rsun = 10**prof.data["logR"][:]
        if _r[0] > _r[-1]:
            _r = np.flip(_r)
            _r_Rsun = np.flip(_r_Rsun)
        if _r[0] != 0.:
            _r = np.concatenate([[0.], _r])
            _r_Rsun = np.concatenate([[0.], _r_Rsun])
        _new_r = np.linspace(min(_r), max(_r), num=r_resolution)
        f = interp1d(_r, _r_Rsun, bounds_error=False, fill_value=np.nan)
        _r_Rsun_grid = f(_new_r)
        _max = np.nanmax(_r_Rsun_grid)
        radial_remap_rsun[i, :] = _r_Rsun_grid / _max if _max > 0 else 0.

    # DOING THE CHEM
    print("Working on Chem. abundance data")

    # This will contain the MESA data in the new resolutions
    chem_array = np.zeros((len(elem_list), len(age_indices), r_resolution))

    # This will contain the max Radius at each time index
    # R_star_from_grid = np.zeros((len(elem_list), len(age_indices)))

    for i_prof_name, pname in enumerate(elem_list):
        for i, t in enumerate(age_indices):
            prof = find_profile(m, mesa_LOGS_directory, time_ind=t)
            _r = prof.data[r_grid_name][:]
            _prop = prof.data[pname][:]

            # If the order is descending, flip the arrays
            if _r[0] > _r[-1]: 
                _r = np.flip(_r)
                _prop = np.flip(_prop)
            # If there is no element at r=0.0, add it
            if _r[0] != 0.: 
                _r = np.concatenate([[0.],_r])
                _prop = np.concatenate([[_prop[0]],_prop])

            _new_r = np.linspace(min(_r), max(_r), num=r_resolution)

            # print(i_prof_name, prop.shape)
            f = interp1d(_r, _prop, bounds_error=False, fill_value=np.nan)
            _prop = f(_new_r)
            _R_max = max(_r)

            # R_star_from_grid[i_prof_name,i] = _R_max
            chem_array[i_prof_name,i,:] = _prop

    
    # We will sum away the different chemical profile labels. So we need an array that has indices 
    # abundances_cummulative[chem.prof., time index, radial index].
    abundances_cummulative = np.zeros(chem_array.shape)#(_chem_data.shape[1], _chem_data.shape[2]))
    # We need to know the number of theta indices. Used to be threaded
    # through as a real parameter (see the commented-out reference below),
    # hardcoded to 50 since - matches n_theta_rochelobe/n_phi_rochelobe's
    # own role elsewhere in this module; promote back to a convertMesaData
    # kwarg if a caller ever needs a different chemical-pie theta
    # resolution than 50.
    nr_Th = 50#ob[key.nr_theta_points]
    # Iterate over the time indices
    for t in range(chem_array.shape[1]):
        for r in range(chem_array.shape[2]):
            abun = chem_array[:, t, r] * nr_Th # The abundances at t, r scaled by the nr of theta points
            # abundances = np.array([i for i in v[:, r_index]])*nr_Th
            # abundances = v*nr_Th # We multiply with nr_Th since it will be in ratio to the theta indices
            abundances_cummulative[:, t, r] = np.array([np.sum(abun[0:i+1]) for i in range(len(abun))]) 

            # abundances_cummulative[t, :] = np.array([
            #     np.array([np.sum(abundances[0:i+1, r_index]) 
            #         for i in range(len(abundances[:, r_index]))]) 
            #         for r_index in range(len(abundances[0, :]))])
    

    # list_color = []
    # cmap = CMAP_BASE
    # CMAP_DEFAULT = cmr.get_sub_cmap("cmr.pride", 0, 0.8)
    # cmap = plt.get_cmap(CMAP_DEFAULT, len(labels))

    # We make a new array with indices chem_abun_id[time, radius, theta]
    # And it contains the chemical species ID of the element filling up the (r, th)
    # of the star pie
    chem_abun_id = np.zeros((abundances_cummulative.shape[1], abundances_cummulative.shape[2], nr_Th))
    for t in range(chem_array.shape[1]):
        # Only depends on t, not on r_index/th_index - hoisted out of both
        # inner loops (was re-sliced r_resolution*nr_Th times per t for no
        # reason, pure performance, same values every time).
        v = abundances_cummulative[:, t, :]
        for r_index in range(chem_array.shape[2]):
            for th_index in range(nr_Th):
                # r_index = mesh.attributes['vert_col_radial_index'].data[vert_i_mesh].value
                # th_index = mesh.attributes['vert_col_th_index'].data[vert_i_mesh].value
                chem_abun_id[t, r_index, th_index] = np.searchsorted(v[:, r_index], th_index)
                # vert_color = CMAP_RGBA[idx]
                # list_color.append(vert_color)
        # abundances_cummulative

    return data_array, chem_array, R_star_from_grid, R_star_from_grid_Rsun, elem_list, chem_abun_id, profile_names, radial_remap_rsun



def _history_zone_data_available(m, qtop_prefix):
    '''Clean presence check for a history-file "zoned profile" family (e.g.
    "burn_qtop_"/"mix_qtop_" - see _loadZoneDataFromHistory) - just looks
    for the first zone's column, no exception raised either way. Unlike
    loadMesaEnergyData's own hard-crash-if-missing behaviour (appropriate
    there: that function only ever runs after the caller already
    explicitly asked for "en"), this is for deciding UP FRONT, for an
    arbitrary list of requested profile names, which ones are even worth
    attempting - see loadMesaProfileFromHistoryZones.'''
    return (qtop_prefix + "1") in m.hist.data.dtype.names


def _loadZoneDataFromHistory(m, time_index, r_resolution, qtop_prefix, qtype_prefix, interp_kind="linear"):
    '''Shared implementation behind loadMesaEnergyData (qtop_prefix=
    "burn_qtop_", qtype_prefix="burn_type_") and
    loadMesaProfileFromHistoryZones's own "mixing_type" handling
    (qtop_prefix="mix_qtop_", qtype_prefix="mix_type_") - MESA's
    "mixing_regions 40"/"burning_regions 40" history-column macros each
    expand into up to 40 (qtop, type) pairs per model: a coarse, zoned
    "profile" of mass-coordinate boundaries (qtop, as a fraction of
    star_mass) tagged with a process-type code, baked directly into the
    history file - usable as a profile substitute even for a run that
    never wrote real time-resolved MESA profiles at all (see
    MESA_data/example_models_rob's own investigation: profile_interval=-1
    there means there's no profiles.index/profileN.data series to
    resample, only this history-embedded zone data and a single final
    snapshot profile).

    Returns (R_max, prop_on_r_grid) - same shape as loadMesaProfile's own
    per-(profile_name, age_index) inner-loop result, just computed from
    the history file instead of a real profile. interp_kind: passed
    straight through to interp1d - "linear" (default, matches
    loadMesaEnergyData's own original behaviour for "en") for a genuinely
    continuous quantity, "nearest" for a categorical zone-type code like
    "mixing_type" (same "don't invent a meaningless fractional category"
    reasoning loadMesaProfile's own real-profile path already applies to
    that exact column).'''
    sm = m.hist.star_mass

    num_zones = int([xx.split('_')[2] for xx in m.hist.data.dtype.names if qtop_prefix in xx][-1])
    # Per time stamp we will have radii and values, which we list in these variables:
    list_r = [np.abs(m.hist.data[qtop_prefix + str(region)][time_index] * sm[time_index]) for region in range(1, num_zones + 1)]
    list_E = [m.hist.data[qtype_prefix + str(region)][time_index] for region in range(1, num_zones + 1)]

    # We make one data array
    _d = np.array([list_r, list_E])
    # We need to remove duplicates at the end where value==-9999
    _mask = _d[1] != -9999
    # Our cleaned up arrays containing the radii and burning values
    _r, _prop = _d[0][_mask], _d[1][_mask] # Now you have data you can interpolate f = interp1d(r, v, kind='cubic')

    # If the order is descending, flip the arrays
    if _r[0] > _r[-1]: 
        _r = np.flip(_r)
        _prop = np.flip(_prop)
    # If there is no element at r=0.0, add it
    if _r[0] != 0.: 
        _r = np.concatenate([[0.],_r])
        _prop = np.concatenate([[_prop[0]],_prop])

    _new_r = np.linspace(min(_r), max(_r), num=r_resolution)
    f = interp1d(_r, _prop, kind=interp_kind, bounds_error=False, fill_value=np.nan)
    _prop = f(_new_r)
    _R_max = max(_r)

    return _R_max, _prop #v, r# E_value, E_grid


def loadMesaEnergyData(m, time_index, r_resolution, verbose_timing=False):
    '''Reads in Energy production data from a mesa file'''

    # We need these indices for the burning data
    qtop = "burn_qtop_"
    qtype = "burn_type_"

    # A check if data is avaliable
    try:
        m.hist.data[qtop + "1"]
    except ValueError:
        raise KeyError(
            "No field " + qtop + "* found, add mixing_regions 40 and burning_regions 40 to your history_columns.list")

    if verbose_timing: _ = time()

    return _loadZoneDataFromHistory(m, time_index, r_resolution, qtop, qtype)


def loadMesaTeffData(mesa_object, age_indices, verbose_timing=False):
    '''Reads in Teff data from a mesa file'''

    sm = mesa_object.hist.star_mass
    time_indices = len(sm)
    logTeff_values = []
    logTeff_colors = []

    for t in age_indices:
        T = mesa_object.hist.log_Teff[t]
        logTeff_values.append(T)

        # And make a colour of the logTeff
        _c = [i/255 for i in colormodels.irgb_from_xyz(blackbody.blackbody_color(10**T))]

        # Add the alpha channel
        logTeff_colors.append(_c + [1.])

    return np.array(logTeff_values), np.array(logTeff_colors)

def loadMesaHistory(mesa_object, age_indices):
    labels = ["omega", "v_rot", "j_tot"]
    labels += ["period_days", "binary_separation", "eccentricity", "v_orb_1", "v_orb_2", "rl_1", "rl_2", "log_abs_mdot", "lg_mstar_dot_1", "lg_mstar_dot_2"]#, "star_1_radius", "star_2_radius"]
    labels += ["star_1_mass", "star_2_mass"]  # needed for the Roche-lobe mass ratio (roche_lobe.py)
    # Per-channel mass-transfer breakdown (Ben: "there should be outputs
    # for the different types of mass transfer") - lg_system_mdot_1/2 are
    # MESA's own per-star "mass lost from the system due to inefficient
    # mass transfer" rate: at whichever star is currently donor_index,
    # that's the ALPHA channel (fast wind from the donor's vicinity); at
    # the other star, it's the BETA channel (isotropic re-emission from
    # the accretor's vicinity) - see binary_mdot.f90's own
    # mdot_system_transfer(d_i)=mtransfer_rate*alpha /
    # mdot_system_transfer(a_i)=mtransfer_rate*beta. donor_index is
    # included so the consumer can tell which column means which channel
    # at any given frame (it can flip, e.g. after a mass-ratio reversal).
    # lg_wind_mdot_1/2 is each star's own ordinary stellar wind mass loss -
    # a separate "type" of mass loss, not one of alpha/beta/delta/gamma.
    # There is no default MESA history column for the DELTA channel
    # (circumbinary coplanar toroid, b% mdot_system_cct) - it isn't
    # exposed as a loggable column at all, only derivable as
    # mass_transfer_delta * mtransfer_rate (see convertMesaData's
    # extra_metadata for the delta constant itself; lg_mtransfer_rate
    # here is that mtransfer_rate). GAMMA isn't a mass-loss channel (it
    # only sets the toroid's angular-momentum lever arm, already folded
    # into jdot_ml/jdot_missing_wind) - exposed only as a scalar constant.
    # point_mass_index deliberately NOT included: it's always 0 for every
    # run in this project (neither star is ever a point mass/BH) - a
    # genuinely constant-zero data_t column divides by its own max()==0 in
    # save_to_texture's generic branch, silently producing a NaN-filled
    # texture rather than crashing (confirmed: no real information lost by
    # dropping it here, since donor_index alone already lets a consumer
    # tell donor from accretor).
    labels += ["lg_mtransfer_rate", "lg_system_mdot_1", "lg_system_mdot_2", "lg_wind_mdot_1", "lg_wind_mdot_2", "fixed_xfer_fraction", "eff_xfer_fraction", "donor_index"]
    labels += ["log_L"]  # luminosity, needed for the HR diagram (log_L vs logTeff - see TULIPS-3D-WEB's hrDiagram.js)
    # needed for core_burning.classify_core_burning below - two aliases
    # for the exact same quantity (confirmed identical values directly),
    # since not every MESA run's own history_columns.list includes both:
    # single_11Msun's does, but binary_norot_15days_12Msun_10Msun's own
    # (inherited from the create_binary_with_rotation work directory
    # template) only has the abbreviated log_cntr_* spelling - whichever
    # is actually present gets picked up below by loadMesaData.
    labels += ["log_center_T", "log_center_Rho", "log_cntr_T", "log_cntr_Rho"]

    sm = mesa_object.hist.star_mass
    time_indices = len(sm)
    data_t = {}
    logTeff_values = []
    logTeff_colors = []

    # print("Keys history: ", mesa_object.hist.keys())

    # print("History keys available: ", mesa_object.hist.keys())
    for lab in labels:
        if lab in mesa_object.hist.keys():
            print(f"  Loading {lab}")
            _d = []
            for t in age_indices:
                _d.append(mesa_object.hist[lab][t])
            data_t.update({lab: np.array(_d)})
        else:
            print(f"  X did not find {lab}")

    if all(k in data_t for k in ("binary_separation","v_orb_1", "v_orb_2")):
        # Using r1/r2 = v1/v2 and r1+r2=r
        v1 = data_t["v_orb_1"]
        v2 = data_t["v_orb_2"]
        r = data_t["binary_separation"]
        r1 = v1/(v1+v2) * r
        r2 = v2/(v2+v1) * r

        data_t.update({"r1":r1, "r2":r2})

        print("  Added r1 and r2")

    return data_t






def rescale_time(indices, m, time_scale_type="model_number"):
    """Rescale the time.
    
    Rescale time indices depending on the time_type.
    
    Parameters
    ----------    
    indices : np.array or list of int
        Containing selected indices.
    m : mesa Object
    time_scale_type : str
        One of `model_number`, `linear`, or `log_to_end`. For `model_number`, the time follows the moment when a new MESA model was saved. For `linear`, the time follows linear steps in star_age. For `log_to_end`, the time axis is tau = log10(t_final - t), where t_final is the final star_age of the model.
    
    Returns
    -------
    ind_select : list
        New list of indices that reflect the rescaling in time.
    """

    def find_closest(value, ary):
        return int(np.abs(ary - value).argmin())

    age = m.hist.star_age
    if time_scale_type == "model_number":
        return [int(i) for i in np.array(indices)]
    elif time_scale_type == "linear":
        val_select = np.linspace(age[indices[0]], age[indices[-1]], len(indices))
        ind_select = [find_closest(val, age) for val in val_select]
        return ind_select
    elif time_scale_type == "log_to_end":
        time_diff = (age[-1] - age)
        # Avoid invalid values for log
        time_diff[time_diff <= 0] = 1e-5
        logtime = np.log10(time_diff)
        # Find indices
        val_select = np.linspace(logtime[indices[0]], logtime[indices[-1]], len(indices))
        ind_select = [find_closest(val, logtime) for val in val_select]
        return ind_select
    else:
        raise ValueError('Invalid time_type. Choose one of "model_number", "linear", or "log_to_end"')


