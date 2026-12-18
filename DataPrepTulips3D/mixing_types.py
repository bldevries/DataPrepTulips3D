"""MESA's own integer-code numbering for the "mixing_type" profile/history
column CHANGED at release r15140 (both numbering schemes are still
defined side by side in MESA's own const/public/const_def.f90 - this is
not a guess, Ben pasted both tables directly from there). A run from
before r15140 and a run from r15140 onward can use the exact same integer
to mean two different physical processes (e.g. code 2 is
"softened convective mixing" pre-r15140, but "overshoot mixing"
post-r15140) - so which table applies has to be decided PER RUN, from
that run's own MESA version, not assumed globally.

This module is the single source of truth for both tables, used on both
sides of the pipeline:
  - mesa_data_interp.py's loadMesaData() calls table_for_version_number()
    once per run (from the version_number MESA itself stamps into
    history.data's header) and stores the result as
    result["mixing_type_table"]; web_export.py threads it straight into
    manifest["mixing_type_table"].
  - TULIPS-3D-WEB/tools/bake_color_luts.py imports MIXING_TYPES directly
    (not a hand-copied duplicate) to bake public/luts/mixing_palette.json,
    which colorLuts.js/profileColorLegend.js then pick a table out of at
    runtime using that same manifest key.
"""

# name -> MESA's own raw mixing_type integer code, one table per
# numbering era. Keys deliberately keep MESA's own plain two-word names
# (not this project's "_mixing"-suffixed convention) so this reads as a
# direct transcription of const_def.f90, not a derived/renamed copy.
MIXING_TYPES = {
    "pre_r15140": {
        "no mixing": 0,
        "convective mixing": 1,
        "softened convective mixing": 2,
        "overshoot mixing": 3,
        "semiconvective mixing": 4,
        "thermohaline mixing": 5,
        "rotation mixing": 6,
        "rayleigh taylor mixing": 7,
        "minimum mixing": 8,
        "anonymous mixing": 9,
    },
    "post_r15140": {
        "crystallized": -1,
        "no mixing": 0,
        "convective mixing": 1,
        "overshoot mixing": 2,
        "semiconvective mixing": 3,
        "thermohaline mixing": 4,
        "rotation mixing": 5,
        "rayleigh-taylor mixing": 6,
        "minimum mixing": 7,
        "anonymous mixing": 8,
        "leftover convective mixing": 9,
        "phase separation mixing": 10,
    },
}


def table_for_version_number(version_number):
    """Which of the two MIXING_TYPES tables applies, given a MESA run's
    own `version_number` header field as mesaPlot reads it (a numpy
    scalar - e.g. int64 10398 for MESA's old plain-integer release
    numbering, or a numpy str_/object "r24.08.1" for the newer
    "r"-prefixed tagging MESA adopted STARTING AT r15140 itself). Any
    "r"-tagged version is therefore always >= r15140 by construction; a
    bare integer is compared numerically against 15140."""
    v = version_number
    if hasattr(v, "item"):
        v = v.item()
    if isinstance(v, str):
        return "post_r15140"
    return "pre_r15140" if int(v) < 15140 else "post_r15140"
