# Running DataPrepTulips3D on a MESA run

This tutorial walks through turning a finished MESA run into the
pickle + EXR-texture data that the TULIPS-3D Blender addon reads, and the
`.tulips3dweb` bundle the browser-based TULIPS-3D-WEB viewer reads - for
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

## 2. The one function you need: `prepare_web_bundle`

Everything goes through a single entry point:

```python
from DataPrepTulips3D.web_export import prepare_web_bundle

out_path = prepare_web_bundle(
    mesa_LOGS_directory="/path/to/your/run/LOGS",
    t_resolution=1000,
    r_resolution=100,
    save_to_dir="/path/to/where/you/want/the/output",
)
print("Combined bundle written to:", out_path)
```

This single call:

- Runs data-prep **for all three `time_scale_type`s** (`log_to_end`,
  `linear`, `model_number` - see section 5 for what these mean), not just
  one.
- Figures out on its own whether this is a single star or a binary, from
  the shape of `mesa_LOGS_directory` you pass in (see section 3/4 below) -
  and if it's a binary, **always preps both stars**, no separate calls
  needed.
- **Combines everything into one `.tulips3dweb` bundle** at the end
  (default name `MESA_data_dict_t<t_resolution>.tulips3dweb`, written
  directly into `save_to_dir`) - the single file you actually drop onto
  the TULIPS-3D-WEB page. Dropping it gives a "Time Scale" dropdown to
  switch between all three `time_scale_type`s, and, for a binary, both
  the Profile and Binary views - all from that one file, no separate
  per-variant/per-star upload needed.

In other words: **one call in, one ready-to-use `.tulips3dweb` file out.**
This is the recommended way to prep a run - read on for what it does
under the hood and when you might still want the lower-level pieces
directly.

### What it does under the hood

`prepare_web_bundle` is a convenience wrapper around two lower-level
functions you may still run into in older scripts or want for more
fine-grained control:

- **`convertMesaData`** (`DataPrepTulips3D.mesa_data_interp`) - the actual
  per-`(time_scale_type, star)` worker. It reads the history + profile
  data, computes all the derived quantities the addon (and the web
  viewer) visualize (Teff coloring, chemical composition, luminosity,
  core temperature/density, and - for a binary - Roche lobe shapes, the
  Roche potential landscape, mass-transfer rate, L1/L2/L3 points), and
  writes out, into its own `save_to_dir`:
  - `MESA_data_dict.pkl` - the actual data, pickled. This (plus the
    `textures/` folder below) is what the **Blender addon** reads - see
    section 7.
  - `textures/` - the same data, ALSO baked into `.exr` images (one per
    quantity, one pixel column per time step) - the form the Blender
    addon actually samples at render time.

  `prepare_web_bundle` calls this once per `time_scale_type` (and, for a
  binary, once per star per `time_scale_type`), writing each into its own
  `<save_to_dir>/t<t_resolution>_<time_scale_type>[/star<nr>]`
  subdirectory - see sections 3/4 for the exact layout.

- **`export_for_web_combined`** (`DataPrepTulips3D.web_export`) - takes
  all of those `convertMesaData` results and writes the one combined
  `.tulips3dweb` bundle. `prepare_web_bundle` calls this automatically
  once every `(time_scale_type, star)` combination is done.

Calling these two yourself directly is still fully supported (and
documented in sections 3a/4a below) for cases `prepare_web_bundle` can't
cover - e.g. you only want ONE `time_scale_type` prepped for the Blender
addon and don't care about the web bundle at all, or your two stars'
`LOGS` directories don't live under one shared parent the way
`prepare_web_bundle` expects.

**Caching**: just like `convertMesaData` itself, if a given
`<save_to_dir>/t<t_resolution>_<time_scale_type>[/star<nr>]/MESA_data_dict.pkl`
already exists, that particular `(time_scale_type, star)` combination is
NOT re-processed - it's just loaded from the existing pickle. If you want
to redo a run (e.g. with a different `t_resolution` or `r_resolution`),
delete the old `save_to_dir` first, or use a different `save_to_dir`.

## 3. Single star

```python
from DataPrepTulips3D.web_export import prepare_web_bundle

out_path = prepare_web_bundle(
    mesa_LOGS_directory="/path/to/your/run/LOGS",
    t_resolution=1000,
    r_resolution=100,
    save_to_dir="/path/to/prepped_data/my_star",
)
print("Combined bundle written to:", out_path)
```

A single plain `mesa_LOGS_directory` string (rather than a `{1: ..., 2:
...}` dict - see section 4) is what tells `prepare_web_bundle` this is a
single star. This writes:

```
my_star/
  t1000_log_to_end/MESA_data_dict.pkl, textures/
  t1000_linear/MESA_data_dict.pkl, textures/
  t1000_model_number/MESA_data_dict.pkl, textures/
  MESA_data_dict_t1000.tulips3dweb   <- drop this on TULIPS-3D-WEB
```

Drop `MESA_data_dict_t1000.tulips3dweb` onto the TULIPS-3D-WEB page. For
the **Blender addon** instead, point its "Star options" sidebar directory
field at one specific `time_scale_type` subdirectory (e.g.
`my_star/t1000_log_to_end`, see section 5 for which one to pick) and
click "Create" - see the TULIPS-3D repo's own docs for the addon side.

**A binary with a point-mass companion** (one real star plus a compact
companion MESA only tracks as a point mass - e.g. a run done with MESA's
`binary` module where one side has no real stellar structure, such as
`production/example_models_rob_binary`) is prepped exactly this way too:
you only have ONE real star's `LOGS`/history to feed in, so this is a
single-star call - there's no second star's data to prep, and no separate
option needed. You can pass that one `LOGS` directory as a plain string
just like any single star, or, if it feels more natural to reach for the
same `{1: ..., 2: ...}`-shaped call as a real two-star binary (section 4)
even though there's only one real directory, a single-key dict works too
(`{1: star1_LOGS_dir}`, or `{1: star1_LOGS_dir, 2: None}` to make the
missing second star explicit) - `prepare_web_bundle` treats it exactly
like passing that one path directly. Either way, MESA's own
`point_mass_index` history column (constant for the whole run: 0 = no
point mass, 1 or 2 = which star is the point mass) is picked up
automatically, and carried through into the combined bundle's manifest -
the web viewer reads it and still shows a Binary view, rendering the
point-mass companion as a plain grey sphere sized to its Schwarzschild
radius instead of a textured star.

### 3a. Doing this manually (advanced)

Everything above is exactly equivalent to running `convertMesaData` once
per `time_scale_type` yourself and combining the results with
`export_for_web_combined` - useful if you want to only prep ONE
`time_scale_type` (e.g. for the Blender addon alone, with no web bundle
at all), or need a directory layout `prepare_web_bundle` doesn't produce:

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

## 4. Binary system (two stars)

Pass a `{1: ..., 2: ...}` dict instead of a single path - that shape
alone is what tells `prepare_web_bundle` this is a binary, and it preps
**both stars, for all three `time_scale_type`s**, in one call:

```python
from DataPrepTulips3D.web_export import prepare_web_bundle

BASE = "/path/to/your/binary/run"       # contains LOGS1/ and LOGS2/

out_path = prepare_web_bundle(
    mesa_LOGS_directory={1: f"{BASE}/LOGS1", 2: f"{BASE}/LOGS2"},
    filename_history={1: "history1.data", 2: "history2.data"},
    t_resolution=1000,
    r_resolution=100,
    save_to_dir="/path/to/prepped_data/my_binary",
)
print("Combined bundle written to:", out_path)
```

`filename_history` (also a `{1: ..., 2: ...}` dict here) is only needed if
your history files aren't literally called `history.data` - the usual
case for a binary run's two stars, which MESA names
`history1.data`/`history2.data`.

This writes:

```
my_binary/
  t1000_log_to_end/star1/MESA_data_dict.pkl, textures/
  t1000_log_to_end/star2/MESA_data_dict.pkl, textures/
  t1000_linear/star1/..., t1000_linear/star2/...
  t1000_model_number/star1/..., t1000_model_number/star2/...
  MESA_data_dict_t1000.tulips3dweb   <- drop this on TULIPS-3D-WEB
```

Drop `MESA_data_dict_t1000.tulips3dweb` onto the TULIPS-3D-WEB page - it
gives the "Time Scale" dropdown (switching between all three
`time_scale_type`s) and both the Profile and Binary views, all from that
one file. For the **Blender addon** instead, point "Star 1" at one
`time_scale_type`'s `star1` subdirectory (e.g.
`my_binary/t1000_log_to_end/star1`) and "Star 2" at the matching `star2`
subdirectory, then use "Create binary".

Roche lobe shapes, the Roche potential landscape, L1/L2/L3 points, and
the mass-transfer rate are computed automatically whenever the history
file actually contains both stars' masses, the orbital separation, and
`r1` (i.e. whenever it genuinely is a binary history file, and the
"companion" isn't just a far-away non-interacting placeholder - see
`mesa_data_interp.py`'s own `MAX_NONINTERACTING_SEPARATION_TO_RADIUS_RATIO`
if you ever hit a false positive/negative here) - there's nothing extra
to enable.

The web viewer also draws three sidebar diagrams straight off this same
data, each appearing automatically whenever its underlying MESA history
columns are present (and hidden entirely otherwise, same graceful-
omission policy as Roche lobes etc.): an HR diagram (`log_L` vs
`logTeff`), a core-burning T-Rho diagram (`log_center_T`/`log_cntr_T` vs
`log_center_Rho`/`log_cntr_Rho`), and a mass-transfer-rate-vs-time diagram
(`log_abs_mdot`) - the last one, for a binary, also drives a particle
stream flowing from the donor through the L1 point onto the accretor in
the 3D Binary view itself, scaled by the same `log_abs_mdot`. None of
this needs any extra option - it's automatic whenever the relevant
history columns exist.

### 4a. Doing this manually (advanced)

Everything above is exactly equivalent to running `convertMesaData` once
per `(time_scale_type, star)` combination yourself - 3 `time_scale_type`s
x 2 stars = 6 calls - keeping each call's returned dict around, then
making ONE combined bundle out of all of them with
`export_for_web_combined`. That function's signature is:

```python
def export_for_web_combined(variants, out_path, is_binary=False):
```

- `variants`: a dict shaped `{time_scale_type: {1: d_star1, 2: d_star2}}`
  for a binary (or just `{time_scale_type: d}` for a single star) - NOT
  something it looks up on its own, you build this dict yourself out of
  whatever `convertMesaData` returned for each call.
- `out_path`: the full path (including filename) to write the combined
  `.tulips3dweb` file to.
- `is_binary`: `True` for a binary (so it knows `variants[ts]` is a
  `{1: ..., 2: ...}` pair rather than a single dict).

Full worked example, all three `time_scale_type`s, both stars, one
combined bundle at the end - this is exactly what `prepare_web_bundle`
does internally:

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

## 5. Choosing `t_resolution`, `r_resolution`, and understanding `time_scale_type`

`prepare_web_bundle` always preps all three `time_scale_type`s, so there's
nothing to *choose* there anymore - but it's still worth understanding
what they mean, both to pick a sensible `t_resolution`/`r_resolution` and
to know which one to point the Blender addon at (which, unlike the web
viewer, only ever looks at one `time_scale_type` at a time - see
sections 3/4).

`t_resolution` trades off animation smoothness against processing time
and output size - data-prep re-reads MESA profile files per time step it
keeps, so cost scales roughly linearly with `t_resolution` (and, via
`prepare_web_bundle`, this cost is paid three times over, once per
`time_scale_type`). A few hundred is a reasonable starting point; a full
run's native resolution (every row MESA saved, no resampling) can take
many minutes per `time_scale_type` and produce gigabyte-sized output for
a long run.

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

There's no wrong answer - the web viewer's "Time Scale" dropdown lets a
user switch freely since `prepare_web_bundle` already prepped all three;
for the Blender addon, where you have to pick just one directory,
`"log_to_end"` is the best default, switching to `"model_number"` or
`"linear"` if a particular phase you care about isn't represented well.

## 6. Other useful options

Every option below is a keyword argument to `prepare_web_bundle` (it
passes them straight through, identically, to every `convertMesaData`
call it makes) as well as to `convertMesaData` directly if you're using
it standalone (section 3a/4a):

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
- `extra_metadata` (binary only): an optional dict of fixed run-wide
  scalar constants to carry into the bundle's manifest - e.g.
  `{"mass_transfer_alpha": 0.1, "mass_transfer_beta": 0.4}` for a run
  with non-conservative mass transfer. These are `&binary_controls`
  inlist values MESA's history output doesn't carry on its own, so you
  supply them directly if you want them recorded.

`prepare_web_bundle`-specific options (not shared with `convertMesaData`):

- `time_scale_types` (default `("log_to_end", "linear", "model_number")`):
  override if you genuinely want fewer than all three prepped - e.g. just
  `("log_to_end",)` to save processing time while iterating.
- `out_filename` (default `"MESA_data_dict_t<t_resolution>.tulips3dweb"`):
  override the combined bundle's filename.
- `export_individual_web_bundles` (default `False`): `convertMesaData`
  can also write its own per-variant, single-`time_scale_type`
  `.tulips3dweb` bundle as a side effect - redundant once the one
  combined bundle exists, so it's skipped by default. Pass `True` if you
  specifically want those too (e.g. for standalone per-variant re-export).

## 7. Next step

Once you have a prepped output directory (from `prepare_web_bundle` or
the manual pattern in 3a/4a), there are two separate next steps depending
on which viewer you want to use:

- **TULIPS-3D-WEB** (browser, no Blender needed): drop the combined
  `<save_to_dir>/MESA_data_dict_t<t_resolution>.tulips3dweb` file onto the
  page.
- **Blender addon**: open Blender with the TULIPS-3D addon installed,
  point its sidebar at one specific `time_scale_type` subdirectory (and,
  for a binary, its matching `star1`/`star2` pair - see sections 3/4 for
  exactly which path), and click "Create" (single star) or "Create
  binary". See the TULIPS-3D repo for how to install and use the addon
  itself.
