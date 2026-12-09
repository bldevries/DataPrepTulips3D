import os
from DataPrepTulips3D.mesa_data_interp import convertMesaData
from DataPrepTulips3D.web_export import export_for_web_combined


import os
from DataPrepTulips3D.mesa_data_interp import convertMesaData

T_RES_LIST = [100, 500, 1000]



for T_RES in T_RES_LIST:
    # ###################################
    # ## binary_spin_contact_8.4days_5Msun_3.125Msun_v2
    # ###################################

    BASE = "binary_spin_contact_8.4days_5Msun_3.125Msun_v2"
    OUT_BASE = os.path.join("binary_spin_contact_8.4days_5Msun_3.125Msun_v2", f"prepped_t{T_RES}")
    # out_dir2 = os.path.join("binary_van_Eva", f"prepped/star{2}")

    variants = {}
    for time_scale_type in ("log_to_end", "linear", "model_number"):
        stars = {}
        for nr, logs, hist in [(1, "LOGS1", "history1.data"), (2, "LOGS2", "history2.data")]:
            out_dir = os.path.join(OUT_BASE, f"t{T_RES}_{time_scale_type}", f"star{nr}")
            os.makedirs(out_dir, exist_ok=True)

            d = convertMesaData(
                mesa_LOGS_directory=os.path.join(BASE, logs),
                t_resolution=T_RES,
                r_resolution=100,
                save_to_dir=out_dir,
                filename_history=hist,
                time_scale_type=time_scale_type,
                is_binary=True,
                binary_nr=nr,
                )
            stars[nr] = d
        variants[time_scale_type] = stars

    export_for_web_combined(variants, os.path.join(OUT_BASE, f"MESA_data_dict_t{T_RES}.tulips3dweb"), is_binary=True)


    # ###################################
    # ## BINARY WITH SEPERATE LOGS
    # ###################################

    BASE = "binary_van_Eva"
    OUT_BASE = os.path.join("binary_van_Eva", f"prepped_t{T_RES}")
    # out_dir2 = os.path.join("binary_van_Eva", f"prepped/star{2}")

    variants = {}
    for time_scale_type in ("log_to_end", "linear", "model_number"):
        stars = {}
        for nr, logs, hist in [(1, "LOGS1", "history1.data"), (2, "LOGS2", "history2.data")]:
            out_dir = os.path.join(OUT_BASE, f"t{T_RES}_{time_scale_type}", f"star{nr}")
            os.makedirs(out_dir, exist_ok=True)

            d = convertMesaData(
                mesa_LOGS_directory=os.path.join(BASE, logs),
                t_resolution=T_RES,
                r_resolution=100,
                save_to_dir=out_dir,
                filename_history=hist,
                time_scale_type=time_scale_type,
                is_binary=True,
                binary_nr=nr,
                )
            stars[nr] = d
        variants[time_scale_type] = stars

    export_for_web_combined(variants, os.path.join(OUT_BASE, f"MESA_data_dict_t{T_RES}.tulips3dweb"), is_binary=True)


    # ###################################
    ## single_11Msun_van_Eva
    # ###################################

    MESA_LOGS = os.path.join("single_11Msun_van_Eva","LOGS")
    OUT_BASE = os.path.join("single_11Msun_van_Eva", f"prepped_t{T_RES}")
    os.makedirs(OUT_BASE, exist_ok=True)

    variants = {}
    for time_scale_type in ("log_to_end", "linear", "model_number"):
        OUT_DIR = os.path.join(OUT_BASE, f"t{T_RES}_{time_scale_type}")
        os.makedirs(OUT_DIR, exist_ok=True)

        d = convertMesaData(
            mesa_LOGS_directory=MESA_LOGS,
            t_resolution=T_RES,
            r_resolution=100,
            save_to_dir=OUT_DIR,
            time_scale_type=time_scale_type,
        )

        variants[time_scale_type] = d

    export_for_web_combined(variants, os.path.join(OUT_BASE, f"MESA_data_dict_t{T_RES}.tulips3dweb"), is_binary=False)

    print("Done:", list(d.keys()))


# # ###################################
# # ## binary_ecc_wind_20days_12Msun_10Msun_v2
# # ###################################

# BASE = "binary_ecc_wind_20days_12Msun_10Msun_v2"
# OUT_BASE = os.path.join("binary_ecc_wind_20days_12Msun_10Msun_v2", f"prepped_t{T_RES}")

# variants = {}
# for time_scale_type in ("log_to_end", "linear", "model_number"):
#     stars = {}
#     for nr, logs, hist in [(1, "LOGS1", "history1.data"), (2, "LOGS2", "history2.data")]:
#         out_dir = os.path.join(OUT_BASE, f"t{T_RES}_{time_scale_type}", f"star{nr}")
#         os.makedirs(out_dir, exist_ok=True)

#         d = convertMesaData(
#             mesa_LOGS_directory=os.path.join(BASE, logs),
#             t_resolution=T_RES,
#             r_resolution=100,
#             save_to_dir=out_dir,
#             filename_history=hist,
#             time_scale_type=time_scale_type,
#             is_binary=True,
#             binary_nr=nr,
#             )
#         stars[nr] = d
#     variants[time_scale_type] = stars

# export_for_web_combined(variants, os.path.join(OUT_BASE, f"MESA_data_dict_t{T_RES}.tulips3dweb"), is_binary=True)



# # ###################################
# ## example_models_rob_single
# # ###################################

# MESA_LOGS = os.path.join("example_models_rob_single","single","11","LOGS")
# OUT_BASE = os.path.join("example_models_rob_single", f"prepped_t{T_RES}")
# os.makedirs(OUT_BASE, exist_ok=True)

# variants = {}
# for time_scale_type in ("log_to_end", "linear", "model_number"):
#     OUT_DIR = os.path.join(OUT_BASE, f"t{T_RES}_{time_scale_type}")
#     os.makedirs(OUT_DIR, exist_ok=True)

#     d = convertMesaData(
#         mesa_LOGS_directory=MESA_LOGS,
#         t_resolution=T_RES,
#         r_resolution=100,
#         save_to_dir=OUT_DIR,
#         time_scale_type=time_scale_type,
#     )

#     variants[time_scale_type] = d

# export_for_web_combined(variants, os.path.join(OUT_BASE, f"MESA_data_dict_t{T_RES}.tulips3dweb"), is_binary=False)

# print("Done:", list(d.keys()))

# # ###################################
# ## BINARY POINT MASS
# # ###################################

# MESA_LOGS = os.path.join("example_models_rob_binary","binary","11","LOGS")
# OUT_BASE = os.path.join("example_models_rob_binary", f"prepped_t{T_RES}")
# os.makedirs(OUT_BASE, exist_ok=True)

# variants = {}
# for time_scale_type in ("log_to_end", "linear", "model_number"):
#     OUT_DIR = os.path.join(OUT_BASE, f"t{T_RES}_{time_scale_type}")
#     os.makedirs(OUT_DIR, exist_ok=True)

#     d = convertMesaData(
#         mesa_LOGS_directory=MESA_LOGS,
#         t_resolution=T_RES,
#         r_resolution=100,
#         save_to_dir=OUT_DIR,
#         time_scale_type=time_scale_type,
#     )

#     variants[time_scale_type] = d

# export_for_web_combined(variants, os.path.join(OUT_BASE, f"MESA_data_dict_t{T_RES}.tulips3dweb"), is_binary=False)

# print("Done:", list(d.keys()))
