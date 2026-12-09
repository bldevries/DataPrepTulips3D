# Running DataPrepTulips3D on a MESA run

This tutorial walks through turning a finished MESA run into the
pickle + EXR-texture data that the TULIPS-3D Blender addon reads, for
both a single star and a binary system.

## 1. What you need before you start

**A finished MESA run's `LOGS` directory**, containing:

- A history file (`history.data` by default, or a custom name - for a
  binary run MESA typically names these `history1.data`/`history2.data`,
  one per star).
- The saved profile files (`profile1.data`, `profile2.data`, ...) and the
  `profiles.index` file MESA writes alongside them. These are what MESA
  produces by default whenever profiles are being saved during the run
  (the normal case) - you don't need to change any run-time settings to
  get them.

You do **not** need eccentricity, rotation, or any other specific
`&controls`/history-column setting turned on - DataPrepTulips3D detects
what's actually present in your history file and skips anything that
isn't there (rotation arrows, Roche lobe geometry, mass-transfer data,
etc. are all optional and silently omitted if the underlying MESA columns
are missing - see section 5).

**A Python environment**. From this repo's own top-level directory (the
one containing `setup.py`):

```bash
pip install -e .
```

This pulls in everything DataPrepTulips3D actually needs
(`numpy`, `scipy`, `matplotlib`, `Pillow`, `mesaPlot`, `openexr_numpy` -
`mesaPlot` reads the MESA data itself, `Pillow`/`openexr_numpy` write the
output textures).

## 2. The one function you need: `convertMesaData`

Everything goes through a single entry point:

```python
from DataPrepTulips3D.mesa_data_interp import convertMesaData

d = convertMesaData(
    mesa_LOGS_directory="/path/to/your/run/LOGS",
    t_resolution=100,
    r_resolution=100,
    save_to_dir="/path/to/where/you/want/the/output",
    time_scale_type="log_to_end",
)
```

- `mesa_LOGS_directory`: your MESA run's `LOGS` folder.
- `t_resolution`: how many time steps to resample the run down to (the
  addon animates over these, so this is effectively "how many frames").
- `r_resolution`: how many radial steps each profile (temperature,
  density, composition, ...) gets resampled to.
- `save_to_dir`: where the output goes - gets created if it doesn't
  exist. This becomes the directory you later point the TULIPS-3D
  addon's sidebar at.
- `time_scale_type`: how the `t_resolution` time steps are spaced across
  the run - see section 4.

This single call reads the history + profile data, computes all the
derived quantities the addon (and the web viewer - see below) visualize
(Teff coloring, chemical composition, luminosity, core temperature/
density, and - for a binary - Roche lobe shapes, the Roche potential
landscape, mass-transfer rate, L1/L2/L3 points), and writes out:

- `<save_to_dir>/MESA_data_dict.pkl` - the actual data, pickled.
- `<save_to_dir>/textures/` - the same data, ALSO baked into `.exr`
  images (one per quantity, one pixel column per time step) - this is
  the form the Blender addon actually samples at render time.
- `<save_to_dir>/MESA_data_dict.tulips3dweb` - the same data again, this
  time repackaged for the `TULIPS-3D-WEB` browser viewer (a separate,
  Blender-free app in the `TULIPS-3D-WEB` repo) - see
  `DataPrepTulips3D.web_export` for the format. Written automatically;
  pass `export_web_bundle=False` to `convertMesaData` to skip it.

  If you run `convertMesaData` for more than one `time_scale_type` (or,
  for a binary, both stars) into sibling `save_to_dir`s - the normal
  pattern, see section 4 below - call `web_export.export_for_web_combined()`
  once afterwards (or the convenience `combine_from_prepped_dirs()`, which
  loads straight from each `save_to_dir`'s own pickle) to also write ONE
  combined `.tulips3dweb` bundle covering all of them, directly in the
  shared parent `prepped_data/` directory. That combined bundle is what a
  user should actually drop on the TULIPS-3D-WEB page - dropping it gives
  a "Time Scale" dropdown to switch between every `time_scale_type` it
  covers, and, for a binary, both the Profile and Binary views from that
  one file, with no separate per-variant/per-star upload needed. See
  `testing/scripts/run_dataprep_binary_8.4days_5Msun_3.125Msun_van_Eva.py`
  (in the top-level `tulips3d` project) for a complete worked example.

  The web viewer also draws three sidebar diagrams straight off this same
  data, each appearing automatically whenever its underlying MESA history
  columns are present (and hidden entirely otherwise, same graceful-
  omission policy as Roche lobes etc. - see section 5): an HR diagram
  (`log_L` vs `logTeff`), a core-burning T-Rho diagram (`log_center_T`/
  `log_cntr_T` vs `log_center_Rho`/`log_cntr_Rho`), and a mass-transfer-
  rate-vs-time diagram (`log_abs_mdot`) - the last one, for a binary, also
  drives a particle stream flowing from the donor through the L1 point
  onto the accretor in the 3D Binary view itself, scaled by the same
  `log_abs_mdot`. None of this needs any extra `convertMesaData` option -
  it's automatic whenever the relevant history columns exist.

**Caching**: if `<save_to_dir>/MESA_data_dict.pkl` already exists,
`convertMesaData` does NOT re-process your MESA run - it just loads that
existing pickle (and, separately, backfills a `.tulips3dweb` bundle next
to it if one isn't already there too). If you want to redo a run (e.g.
with a different `t_resolution`), delete the old `save_to_dir` first, or
use a different `save_to_dir`.

## 3. Single star

```python
import os
from DataPrepTulips3D.mesa_data_interp import convertMesaData

MESA_LOGS = "/path/to/your/run/LOGS"
OUT_DIR = "/path/to/prepped_data/my_star"

os.makedirs(OUT_DIR, exist_ok=True)

d = convertMesaData(
    mesa_LOGS_directory=MESA_LOGS,
    t_resolution=200,
    r_resolution=100,
    save_to_dir=OUT_DIR,
    time_scale_type="log_to_end",
)
print("Done:", list(d.keys()))
```

Point the TULIPS-3D addon's "Star options" sidebar directory field at
`OUT_DIR` and click "Create" - see the TULIPS-3D repo's own docs for the
addon side.

### 3a. Combining all `time_scale_type`s into one bundle (single star, or a binary with a point-mass companion)

This is the single-star equivalent of section 4a below - the same idea
(prep once per `time_scale_type`, then combine), just with `is_binary=False`
and a flat `{time_scale_type: d}` dict instead of a nested per-star one:

```python
import os
from DataPrepTulips3D.mesa_data_interp import convertMesaData
from DataPrepTulips3D.web_export import export_for_web_combined

MESA_LOGS = "/path/to/your/run/LOGS"
OUT_BASE = "/path/to/prepped_data"

variants = {}
for scale_type in ("log_to_end", "model_number", "linear"):
    out_dir = os.path.join(OUT_BASE, f"t1000_{scale_type}")
    os.makedirs(out_dir, exist_ok=True)
    d = convertMesaData(
        mesa_LOGS_directory=MESA_LOGS,
        t_resolution=1000,
        r_resolution=100,
        save_to_dir=out_dir,
        time_scale_type=scale_type,
    )
    variants[scale_type] = d

export_for_web_combined(variants, os.path.join(OUT_BASE, "MESA_data_dict.tulips3dweb"), is_binary=False)
```

See `testing/scripts/run_dataprep_single_11Msun_van_Eva.py` (in the
top-level `tulips3d` project) for this exact pattern used on a real run.

**A binary with a point-mass companion** (one real star plus a compact
companion MESA only tracks as a point mass - e.g. a run done with MESA's
`binary` module where one side has no real stellar structure, such as
`example_models_rob/binary`) is prepped exactly this way too: you only
have ONE real star's `LOGS`/history to feed in, so treat it as a single
star (`is_binary=False` here, and don't pass `is_binary=True`/`binary_nr`
to `convertMesaData` for it either - there's no second star's data to
prep). MESA's own `point_mass_index` history column (constant for the
whole run: 0 = no point mass, 1 or 2 = which star is the point mass) is
picked up automatically by `convertMesaData` with no extra argument
needed, and carried through into the combined bundle's manifest - the web
viewer reads it and still shows a Binary view, rendering the point-mass
companion as a plain grey sphere sized to its Schwarzschild radius
instead of a textured star.

## 4. Binary system (two stars)

A binary run needs to be prepped **once per star**, into **two separate
output directories** - the addon then loads both and combines them into
one visualization. Pass `is_binary=True` and `binary_nr=1`/`2` so the
output is correctly tagged for which star it is:

```python
import os
from DataPrepTulips3D.mesa_data_interp import convertMesaData

BASE = "/path/to/your/binary/run"       # contains LOGS1/ and LOGS2/
OUT_BASE = "/path/to/prepped_data"

for nr, logs, hist in [(1, "LOGS1", "history1.data"), (2, "LOGS2", "history2.data")]:
    out_dir = os.path.join(OUT_BASE, f"my_binary_star{nr}")
    os.makedirs(out_dir, exist_ok=True)
    d = convertMesaData(
        mesa_LOGS_directory=os.path.join(BASE, logs),
        t_resolution=200,
        r_resolution=100,
        save_to_dir=out_dir,
        filename_history=hist,
        time_scale_type="log_to_end",
        is_binary=True,
        binary_nr=nr,
    )
    print(f"Star {nr} done:", list(d["data_t"].keys()))
```

`filename_history` is only needed if your history file isn't literally
called `history.data` (the usual case for a binary run's two stars, which
MESA names `history1.data`/`history2.data`).

Roche lobe shapes, the Roche potential landscape, L1/L2/L3 points, and
the mass-transfer rate are computed automatically whenever the history
file actually contains both stars' masses, the orbital separation, and
`r1` (i.e. whenever it genuinely is a binary history file) - there's
nothing extra to enable. In the Blender addon, point "Star 1" at
`my_binary_star1` and "Star 2" at `my_binary_star2`, then use "Create
binary".

### 4a. Combining into one `.tulips3dweb` bundle (all time_scale_types, both stars)

For the web viewer specifically (not the Blender addon, which reads each
`save_to_dir` separately), the normal pattern is to run `convertMesaData`
once per `(time_scale_type, star)` combination - 3 time_scale_types x 2
stars = 6 calls - keeping each call's returned dict around, then make ONE
combined bundle out of all of them with `export_for_web_combined`. That
function's signature is:

```python
def export_for_web_combined(variants, out_path, is_binary=False):
```

- `variants`: a dict shaped `{time_scale_type: {1: d_star1, 2: d_star2}}`
  for a binary (or just `{time_scale_type: d}` for a single star) - NOT
  something it looks up on its own, you build this dict yourself out of
  whatever `convertMesaData` returned for each call.
- `out_path`: the full path (including filename) to write the combined
  `.tulips3dweb` file to, e.g.
  `os.path.join(OUT_BASE, "MESA_data_dict.tulips3dweb")`.
- `is_binary`: `True` for a binary (so it knows `variants[ts]` is a
  `{1: ..., 2: ...}` pair rather than a single dict).

Full worked example, all three `time_scale_type`s, both stars, one
combined bundle at the end:

```python
import os
from DataPrepTulips3D.mesa_data_interp import convertMesaData
from DataPrepTulips3D.web_export import export_for_web_combined

BASE = "/path/to/your/binary/run"       # contains LOGS1/ and LOGS2/
OUT_BASE = "/path/to/prepped_data"
T_RES = 1000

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

# variants is now {"log_to_end": {1: d, 2: d}, "linear": {1: d, 2: d}, "model_number": {1: d, 2: d}}
export_for_web_combined(variants, os.path.join(OUT_BASE, "MESA_data_dict.tulips3dweb"), is_binary=True)
```

Drop the resulting `<OUT_BASE>/MESA_data_dict.tulips3dweb` onto the
TULIPS-3D-WEB page - it gives the "Time Scale" dropdown (switching
between all three `time_scale_type`s) and both the Profile and Binary
views, all from that one file.

If you've already run `convertMesaData` in an earlier session and don't
have those `d` dicts in memory anymore (they were loaded from each
`save_to_dir`'s pickle, not recomputed), use `combine_from_prepped_dirs`
instead - same `is_binary`/`out_path` arguments, but takes directory
paths rather than the dicts themselves:

```python
from DataPrepTulips3D.web_export import combine_from_prepped_dirs

variant_dirs = {
    ts: {nr: os.path.join(OUT_BASE, f"t{T_RES}_{ts}", f"star{nr}") for nr in (1, 2)}
    for ts in ("log_to_end", "linear", "model_number")
}
combine_from_prepped_dirs(variant_dirs, os.path.join(OUT_BASE, "MESA_data_dict.tulips3dweb"), is_binary=True)
```

See `testing/scripts/run_dataprep_binary_8.4days_5Msun_3.125Msun_van_Eva.py`
(in the top-level `tulips3d` project) for this exact pattern used on a
real run.

## 5. Choosing `t_resolution` and `time_scale_type`

`t_resolution` trades off animation smoothness against processing time
and output size - data-prep re-reads MESA profile files per time step it
keeps, so cost scales roughly linearly with `t_resolution`. A few hundred
is a reasonable starting point; a full run's native resolution (every
row MESA saved, no resampling) can take many minutes and produce
gigabyte-sized output for a long run.

`time_scale_type` controls WHICH of the run's original time steps get
kept, not just how many:

- `"model_number"`: evenly spaced by MESA model number/row index. Simple,
  but if your run spends most of its models on a short, fast-evolving
  phase (common near a stellar-evolution end state), that phase will
  dominate the resampled output.
- `"linear"`: evenly spaced in real elapsed time (`star_age`). Tends to
  cluster samples toward whichever part of the run actually took the
  most real time (often early evolution).
- `"log_to_end"`: evenly spaced in `log10(final_age - age)` - biases
  samples toward the END of the run. This is the usual choice for
  visualizing a star's late-stage evolution (mass transfer, common
  envelope, a flash, etc.), since those short-but-dramatic phases would
  otherwise be represented by only a handful of frames under
  `"model_number"` or `"linear"`.

There's no wrong answer - try `"log_to_end"` first, and switch to
`"model_number"` or `"linear"` if a particular phase you care about isn't
represented well.

## 6. Other useful options

- `profiles`: by default, `["mass", "logT", "logRho", "he4", "en"]` gets
  loaded as radius-and-time-dependent profile data. Pass your own list
  of MESA profile-column names if you want different (or additional)
  quantities visualized.
- `r_grid_name` (default `"mass"`): which MESA profile column is used as
  the radial coordinate profiles get resampled against. Change this if
  your run's profile data is better indexed by a different column (e.g.
  `"radius"`).
- `n_theta_rochelobe`/`n_phi_rochelobe` (binary only, default 128/24) and
  `n_x_potential`/`n_y_potential` (default 64/64): mesh/grid resolution
  for the Roche lobe shape and the Roche potential landscape,
  respectively. Higher looks smoother in Blender but costs more to
  compute and store.

## 7. Next step

Once you have a prepped output directory (or two, for a binary), open
Blender with the TULIPS-3D addon installed, point its sidebar at the
directory/directories, and click "Create" (single star) or "Create
binary". See the TULIPS-3D repo for how to install and use the addon
itself.
