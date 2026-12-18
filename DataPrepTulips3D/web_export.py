"""Writes a MESA_data_dict (the same dict convertMesaData() returns and
save_to_pickle()/save_to_texture() consume for the Blender addon) out as a
self-contained .tulips3dweb bundle - the format the TULIPS-3D-WEB browser
viewer (repos/TULIPS-3D-WEB) loads directly, no Blender, no EXR, no pickle
parsing in JS.

Why a bespoke tiny format at all, instead of shipping the pickle/EXR
textures directly: the pickle already holds every array needed in raw
numpy form, the EXR textures are a Blender-geometry-nodes-specific derived
artifact a browser has no use for, and pickle itself isn't safely
parseable in JS (numpy's pickling uses its own C reduce protocol). So:
re-serialize the handful of arrays the web viewer actually needs into
manifest.json (dtype/shape/byte-range per array) + one concatenated
data.bin, zipped together - directly analogous to how glTF separates JSON
metadata from a binary buffer.

Two bundle shapes, both sharing that one data.bin layout:

- export_for_web_dict() (format_version 1): ONE dataset, ONE
  time_scale_type (and, for a binary, ONE star) per bundle - the original
  shape, still produced by TULIPS-3D-WEB/tools/export_for_web.py's CLI for
  backfilling/one-off re-exports.
- export_for_web_combined() (format_version 2): every time_scale_type
  convertMesaData() was run for (Ben: "bundle the linear, log_to_end and
  model_number data ... into one ... bundle and give the user ... the
  choice"), and, for a binary, BOTH stars (Ben: "if it is a binary, just
  bundle the two stars into one ... bundle since the user can now switch
  between Profile and Binary view") - ONE file a user drops on the web
  app to get everything. Array names are namespaced per time_scale_type
  (and star, for a binary) so they all still fit in one flat
  manifest.arrays table - see TULIPS-3D-WEB's src/bundleLoader.js for how
  the browser side resolves one (time_scale_type[, star]) selection back
  down to the same shape export_for_web_dict() produces directly.
"""
import json
import os
import zipfile

import numpy as np

from . import blender_keys_prep as key

FORMAT_VERSION = 1
FORMAT_VERSION_COMBINED = 2


def _as_f32(arr):
    return np.ascontiguousarray(arr, dtype=np.float32)


def _make_array_writer(arrays, buf):
    """Returns an add_array(name, arr) closure that appends `arr` (as
    float32) to `buf` and records its offset/length/shape into `arrays` -
    shared by export_for_web_dict() and export_for_web_combined(), which
    otherwise each defined this identically."""
    def add_array(name, arr):
        a = _as_f32(arr)
        offset = len(buf)
        buf.extend(a.tobytes())
        arrays[name] = {"dtype": "float32", "shape": list(a.shape), "offset": offset, "length": a.nbytes}
    return add_array


def _collect_leaf(d, prefix, add_array):
    """Builds the per-(time_scale_type[, star]) manifest dict for `d`,
    writing its arrays via add_array(name, arr) with `prefix.` prepended
    to every array name (prefix="" for the unprefixed format_version-1
    case - see export_for_web_dict below)."""
    def pname(suffix):
        return f"{prefix}.{suffix}" if prefix else suffix

    manifest = {
        "binary_nr": int(d[key.binary_nr]) if d.get(key.is_binary) else None,
        "t_resolution": int(d[key.t_resolution]),
        "t_resolution_orig": int(d.get(key.t_resolution_orig, d[key.t_resolution])),
        "time_scale_type": d.get(key.time_scale_type, "unknown"),
        "r_resolution": int(d[key.r_resolution]),
        "r_label": d.get("r_label", "mass"),
        "prof_labels": list(d[key.prof_labels]),
        "chem_elem_labels": list(d.get(key.chem_elem_labels, [])),
        # Run-wide scalar constants (e.g. mass_transfer_alpha/beta/delta/
        # gamma) - see convertMesaData's own extra_metadata kwarg.
        "extra_metadata": dict(d.get(key.extra_metadata, {})),
        # 0 = neither star is a point mass (the normal case), 1 or 2 = that
        # star is a MESA point-mass companion with no real stellar model
        # of its own - see blender_keys_prep.py's own point_mass_index doc
        # comment and mesa_data_interp.py's detection code.
        "point_mass_index": int(d.get(key.point_mass_index, 0)),
    }

    # --- radial profile data (always present) ---
    add_array(pname(key.data_prof_t_r), d[key.data_prof_t_r])  # (n_labels, t, r)
    # A run with no real profile files (only history-file zone data - see
    # mesa_data_interp.py's loadMesaProfileFromHistoryZones) still has a
    # data_chem_abun_id key, just genuinely zero-width (no per-species
    # composition data exists at all for that case) - skip writing it
    # out entirely rather than shipping a useless 0-byte array the web
    # viewer would otherwise (incorrectly) treat as "chemical composition
    # data is available" (see TULIPS-3D-WEB's own profileView.js, which
    # keys this off n_theta_chem being absent/0).
    if key.data_chem_abun_id in d and d[key.data_chem_abun_id].shape[2] > 0:
        add_array(pname(key.data_chem_abun_id), d[key.data_chem_abun_id])  # (t, r, n_theta_chem)
        manifest["n_theta_chem"] = int(d[key.data_chem_abun_id].shape[2])

    # Outer stellar radius in Rsun per frame - every DataPrepTulips3D
    # vintage stores this redundantly across all prof_labels rows; row 0
    # matches what the Blender addon itself reads (R_star_from_grid[0, :]).
    r_max_rsun = np.asarray(d[key.data_r_max_Rsun])
    add_array(pname("r_max_rsun"), r_max_rsun[0, :] if r_max_rsun.ndim == 2 else r_max_rsun)

    # The true (non-uniform) radius-in-Rsun at each (time, r-index) grid
    # point, where the grid itself is built on a uniform ENCLOSED-MASS
    # coordinate (r_label="mass") - this is what "Rsun mode" actually
    # samples; absent in older DataPrepTulips3D-vintage pickles (handled
    # client-side with a documented uniform-spacing fallback - see
    # TULIPS-3D-WEB's src/radialScale.js).
    manifest["has_radial_remap"] = "data_radial_remap_rsun" in d
    if manifest["has_radial_remap"]:
        add_array(pname("data_radial_remap_rsun"), d["data_radial_remap_rsun"])  # (t, r)

    # Which of the two MESA mixing_type integer-code numberings (they
    # differ either side of MESA release r15140 - see
    # DataPrepTulips3D.mixing_types) this run's own "mixing_type" profile
    # column, if present, uses. Defaults to "post_r15140" for any pickle
    # that predates this key (every run this project has actually shipped
    # via the web app so far is post_r15140 anyway - see
    # mesa_data_interp.py's loadMesaData for the per-run detection).
    manifest["mixing_type_table"] = d.get("mixing_type_table", "post_r15140")

    # --- every data_t scalar-per-frame field, generically ---
    data_t_keys = []
    for k, arr in d[key.data_t].items():
        add_array(pname(f"data_t.{k}"), arr)
        data_t_keys.append(k)
    manifest["data_t_keys"] = data_t_keys

    # --- binary-only baked geometry (Roche lobes, potential, rings) ---
    manifest["has_rochelobe"] = key.data_rochelobe_shape_1 in d
    if manifest["has_rochelobe"]:
        add_array(pname(key.data_rochelobe_shape_1), d[key.data_rochelobe_shape_1])
        add_array(pname(key.data_rochelobe_shape_2), d[key.data_rochelobe_shape_2])
        manifest["nr_Th_RL"] = int(d[key.nr_theta_points_rochelobe])
        manifest["nr_Phi_RL"] = int(d[key.nr_phi_points_rochelobe])

    manifest["has_potential_grid"] = key.data_rochelobe_potential_grid in d
    if manifest["has_potential_grid"]:
        add_array(pname(key.data_rochelobe_potential_grid), d[key.data_rochelobe_potential_grid])
        manifest["nr_x_potential"] = int(d[key.nr_x_points_potential])
        manifest["nr_y_potential"] = int(d[key.nr_y_points_potential])
        manifest["potential_x_range"] = list(d[key.potential_x_range])
        manifest["potential_y_range"] = list(d[key.potential_y_range])

    manifest["has_equipotential_rings"] = key.data_rochelobe_l2_ring in d
    if manifest["has_equipotential_rings"]:
        add_array(pname(key.data_rochelobe_l2_ring), d[key.data_rochelobe_l2_ring])
        add_array(pname(key.data_rochelobe_l3_ring), d[key.data_rochelobe_l3_ring])
        manifest["nr_Th_equipot"] = int(d[key.nr_theta_points_equipotential])

    return manifest


def _write_bundle(manifest, arrays, buf, out_path):
    manifest["arrays"] = arrays
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    # ZIP_STORED (no compression), not ZIP_DEFLATED: this bundle is read
    # from a LOCAL file the user drops on the page, not downloaded over a
    # network, so on-disk size barely matters - but decompression speed
    # does. Node's zlib (what a quick `JSZip.loadAsync` timing test in
    # this project's own tooling uses) wraps native C zlib and inflated a
    # combined binary bundle's ~570MB data.bin in ~3.5s; the SAME file in
    # an actual browser - where JSZip has no native zlib to call into and
    # falls back to its own pure-JS inflate - took well over a minute and
    # was still not done (confirmed via a real Puppeteer test: every
    # debug hook past the loadBundle() call stayed unset for 80+
    # seconds). Switching to STORED makes reading an entry a plain
    # byte-range copy instead, independent of this gap - essential once a
    # combined bundle (Ben: "bundle the linear, log_to_end and
    # model_number data ... into one") can be hundreds of MB.
    with zipfile.ZipFile(out_path, "w", zipfile.ZIP_STORED) as zf:
        zf.writestr("manifest.json", json.dumps(manifest))
        zf.writestr("data.bin", bytes(buf))
    size_mb = os.path.getsize(out_path) / 1e6
    print(f"Wrote {out_path} ({size_mb:.1f} MB, {len(arrays)} arrays)")


def export_for_web_dict(d, out_path):
    """Writes `d` (an in-memory MESA_data_dict, as returned by
    convertMesaData()/load_from_pickle()) to `out_path` as a single-
    time_scale_type, single-star .tulips3dweb bundle (format_version 1)."""
    arrays = {}  # name -> {dtype, shape, offset, length}
    buf = bytearray()
    add_array = _make_array_writer(arrays, buf)

    manifest = _collect_leaf(d, "", add_array)
    manifest["format_version"] = FORMAT_VERSION
    manifest["is_binary"] = bool(d.get(key.is_binary, False))
    manifest["binary_nr"] = int(d[key.binary_nr]) if d.get(key.is_binary) else None

    _write_bundle(manifest, arrays, buf, out_path)
    print(f"  is_binary={manifest['is_binary']}, t_resolution={manifest['t_resolution']}")
    return out_path


def export_for_web_combined(variants, out_path, is_binary=False):
    """Writes ONE .tulips3dweb bundle (format_version 2) covering every
    time_scale_type DataPrepTulips3D was run for, and - for a binary -
    both stars at once.

    `variants`: {time_scale_type: d} for a single star, or
    {time_scale_type: {1: d_star1, 2: d_star2}} for a binary (d = a
    MESA_data_dict, as returned by convertMesaData()/load_from_pickle()).
    """
    arrays = {}
    buf = bytearray()
    add_array = _make_array_writer(arrays, buf)

    time_scale_types = list(variants.keys())
    manifest = {
        "format_version": FORMAT_VERSION_COMBINED,
        "is_binary": bool(is_binary),
        "time_scale_types": time_scale_types,
        "variants": {},
    }

    for ts, d_or_pair in variants.items():
        if is_binary:
            d1, d2 = d_or_pair[1], d_or_pair[2]
            m1 = _collect_leaf(d1, f"{ts}.star1", add_array)
            m2 = _collect_leaf(d2, f"{ts}.star2", add_array)
            manifest["variants"][ts] = {"star1": m1, "star2": m2}
        else:
            manifest["variants"][ts] = _collect_leaf(d_or_pair, ts, add_array)

    _write_bundle(manifest, arrays, buf, out_path)
    print(f"  is_binary={is_binary}, time_scale_types={time_scale_types}")
    return out_path


def combine_from_prepped_dirs(variant_dirs, out_path, is_binary=False, pickle_filename="MESA_data_dict.pkl"):
    """Convenience wrapper around export_for_web_combined() that loads
    each variant from an already-prepped directory's pickle (as
    convertMesaData() writes it) rather than requiring the caller to keep
    every in-memory dict around.

    `variant_dirs`: {time_scale_type: save_to_dir} for a single star, or
    {time_scale_type: {1: save_to_dir_star1, 2: save_to_dir_star2}} for a
    binary.
    """
    from .mesa_data_interp import load_from_pickle  # local import: avoids a circular import with mesa_data_interp, which imports this module

    variants = {}
    for ts, d_or_dirs in variant_dirs.items():
        if is_binary:
            variants[ts] = {nr: load_from_pickle(os.path.join(dir_, pickle_filename)) for nr, dir_ in d_or_dirs.items()}
        else:
            variants[ts] = load_from_pickle(os.path.join(d_or_dirs, pickle_filename))

    return export_for_web_combined(variants, out_path, is_binary=is_binary)


def prepare_web_bundle(mesa_LOGS_directory, t_resolution, r_resolution, save_to_dir,
                        filename_history=None,
                        time_scale_types=("log_to_end", "linear", "model_number"),
                        out_filename=None,
                        r_grid_name="mass", profiles=None,
                        n_theta_rochelobe=128, n_phi_rochelobe=24,
                        n_x_potential=64, n_y_potential=64, potential_softening=0.1,
                        extra_metadata=None,
                        export_individual_web_bundles=False,
                        pickle_filename="MESA_data_dict.pkl"):
    """One-call, run-everything-then-combine convenience wrapper around
    convertMesaData() + export_for_web_combined() (Ben: "you run it
    several times for different time scales and stars and then combine
    it. I want another function that always runs all three time scale
    options and if it is a binary it always does both stars ... by
    default combines all these into a combined .tulips3dweb file ... so
    the user can just run this one function and have all time scales and
    both stars (if present) in the tulips3dweb file combined and ready to
    go") - replaces the hand-rolled double loop (over time_scale_type,
    then star) every dataset in tutorials/example_scripts.py otherwise
    repeats near-verbatim.

    `mesa_LOGS_directory`: a single LOGS directory path for a single star,
    or {1: star1_LOGS_dir, 2: star2_LOGS_dir} for a binary - which shape
    you pass is itself what decides is_binary (mirroring convertMesaData's
    own binary_nr convention), so there's no separate is_binary flag that
    could end up out of sync with it. For a binary with a MESA point-mass
    companion (no real stellar model/LOGS for the other star at all - see
    mesa_data_interp.py's own point_mass_index auto-detection), a
    single-key dict ({1: star1_LOGS_dir}, or {1: star1_LOGS_dir, 2: None})
    is also accepted and treated exactly like passing that one path
    directly - lets you use the same dict-shaped call as a real two-star
    binary even though there's only one real LOGS directory to give it.

    `filename_history`: matching shape - a single filename (or None, same
    as convertMesaData's own default) for a single star, or
    {1: hist1_filename, 2: hist2_filename} for a binary.

    `save_to_dir`: everything this call writes goes under here - one
    t{t_resolution}_{time_scale_type}[/star{nr}] subdirectory per
    convertMesaData() call (exactly mirroring tutorials/example_scripts.py's
    own existing layout), plus the final combined bundle itself (default
    name "MESA_data_dict_t{t_resolution}.tulips3dweb", same convention
    export_for_web_combined()'s own callers already use).

    `export_individual_web_bundles`: convertMesaData() always also writes
    its own per-variant, single-time_scale_type, format_version-1 bundle
    as a side effect (see its own export_web_bundle kwarg) - redundant
    clutter once this function is also writing the one combined bundle
    covering everything, so it's off by default here; pass True to keep
    those too.

    Every other keyword is passed straight through to each convertMesaData()
    call, identically for every (time_scale_type, star) combination - see
    convertMesaData's own docstring/signature for what they do.

    Returns the written combined bundle's path.
    """
    from .mesa_data_interp import convertMesaData  # local import: avoids a circular import with mesa_data_interp, which imports this module

    is_binary = isinstance(mesa_LOGS_directory, dict)
    # Which star number (1 or 2) the single real star actually is, for the
    # convertMesaData() call in the non-binary branch below - 1 for an
    # ordinary single star (a plain string mesa_LOGS_directory never says
    # otherwise), or whichever key a single-key binary dict named (see the
    # point-mass-companion collapse below) - e.g. {2: logs_dir} shouldn't
    # silently get tagged binary_nr=1.
    single_star_binary_nr = 1
    if is_binary:
        present = {nr: p for nr, p in mesa_LOGS_directory.items() if p}
        assert present and set(present.keys()) <= {1, 2}, \
            f"binary mesa_LOGS_directory must have 1 or 2 keys from {{1, 2}}, got {sorted(mesa_LOGS_directory.keys())}"
        assert filename_history is None or isinstance(filename_history, dict), \
            f"binary filename_history must be a {{1: ..., 2: ...}} dict (or None) to match a dict mesa_LOGS_directory, got {type(filename_history).__name__}"
        if len(present) == 1:
            # Only one real star's LOGS - a binary with a MESA point-mass
            # companion (e.g. production/example_models_rob_binary: no
            # LOGS2 at all, since star 2 has no real stellar model of its
            # own - see mesa_data_interp.py's own point_mass_index auto-
            # detection, which reads this straight off star 1's own
            # history.data with no extra argument needed). Still natural
            # to reach for the same {1: ..., 2: ...}-shaped call as a real
            # two-star binary here (e.g. {1: star1_LOGS_dir} or
            # {1: star1_LOGS_dir, 2: None}) even though there's nothing to
            # process for the other star - collapses to exactly the plain
            # single-star path below (is_binary=False, no binary_nr,
            # matching how convertMesaData itself is called for this
            # case).
            single_star_binary_nr, mesa_LOGS_directory = next(iter(present.items()))
            if isinstance(filename_history, dict):
                filename_history = filename_history.get(single_star_binary_nr)
            is_binary = False
    if profiles is None:
        profiles = []

    if out_filename is None:
        out_filename = f"MESA_data_dict_t{t_resolution}.tulips3dweb"
    out_path = os.path.join(save_to_dir, out_filename)

    def _convert_one(logs_dir, hist, out_dir, time_scale_type, binary_nr):
        os.makedirs(out_dir, exist_ok=True)
        return convertMesaData(
            mesa_LOGS_directory=logs_dir,
            t_resolution=t_resolution,
            r_resolution=r_resolution,
            save_to_dir=out_dir,
            pickle_filename=pickle_filename,
            time_scale_type=time_scale_type,
            filename_history=hist,
            profiles=profiles,
            r_grid_name=r_grid_name,
            is_binary=is_binary,
            binary_nr=binary_nr,
            n_theta_rochelobe=n_theta_rochelobe, n_phi_rochelobe=n_phi_rochelobe,
            n_x_potential=n_x_potential, n_y_potential=n_y_potential,
            potential_softening=potential_softening,
            export_web_bundle=export_individual_web_bundles,
            extra_metadata=extra_metadata,
        )

    variants = {}
    for time_scale_type in time_scale_types:
        if is_binary:
            variants[time_scale_type] = {
                nr: _convert_one(
                    mesa_LOGS_directory[nr],
                    (filename_history or {}).get(nr),
                    os.path.join(save_to_dir, f"t{t_resolution}_{time_scale_type}", f"star{nr}"),
                    time_scale_type, nr,
                )
                for nr in (1, 2)
            }
        else:
            variants[time_scale_type] = _convert_one(
                mesa_LOGS_directory, filename_history,
                os.path.join(save_to_dir, f"t{t_resolution}_{time_scale_type}"),
                time_scale_type, single_star_binary_nr,
            )

    export_for_web_combined(variants, out_path, is_binary=is_binary)
    print(f"prepare_web_bundle: wrote {out_path} (is_binary={is_binary}, "
          f"time_scale_types={list(time_scale_types)})")
    return out_path
