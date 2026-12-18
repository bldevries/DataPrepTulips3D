"""End-to-end smoke tests for prepare_web_bundle() against real MESA runs -
unlike test_prepare_web_bundle.py (which mocks convertMesaData out entirely
to isolate prepare_web_bundle's own argument plumbing), these actually run
the full DataPrepTulips3D pipeline, at a tiny t_resolution/r_resolution for
speed, so a real bug in convertMesaData's own point-mass/Roche-lobe
detection (not just in prepare_web_bundle's call plumbing) would still be
caught here.

Needs the sibling MESA_data/ directory this project's repos normally live
next to (repos/DataPrepTulips3D/../../MESA_data) - skipped automatically if
that layout isn't present (e.g. a fresh clone of just this one repo), since
there's no bundled synthetic MESA run small enough to ship as test fixture
data.
"""
import os
import zipfile
import json

import pytest

from DataPrepTulips3D import web_export

MESA_DATA_PRODUCTION = (
    __import__("pathlib").Path(__file__).resolve().parents[3] / "MESA_data" / "production"
)

# A real MESA binary run where star 2 is a MESA point-mass companion (no
# LOGS2/history2.data at all - see web_export.prepare_web_bundle's own
# docstring) - the exact shape that broke when the multi-time-scale combine
# loop was added.
POINT_MASS_BINARY_LOGS = MESA_DATA_PRODUCTION / "example_models_rob_binary" / "binary" / "11" / "LOGS"

# A real two-star binary (both stars have their own LOGS + a non-default
# history filename) - exercises the genuine is_binary=True, both-stars,
# both-time-scales path.
REAL_BINARY_DIR = MESA_DATA_PRODUCTION / "binary_norot_15days_12Msun_10Msun"
REAL_BINARY_LOGS1 = REAL_BINARY_DIR / "LOGS1"
REAL_BINARY_LOGS2 = REAL_BINARY_DIR / "LOGS2"

requires_point_mass_data = pytest.mark.skipif(
    not POINT_MASS_BINARY_LOGS.is_dir(),
    reason=f"real MESA point-mass test data not found at {POINT_MASS_BINARY_LOGS}",
)
requires_real_binary_data = pytest.mark.skipif(
    not (REAL_BINARY_LOGS1.is_dir() and REAL_BINARY_LOGS2.is_dir()),
    reason=f"real MESA binary test data not found under {REAL_BINARY_DIR}",
)

# Deliberately tiny - these just need to exercise the real code path
# end-to-end, not produce a usable bundle; a bigger t_resolution mainly
# costs re-reading MESA profile files per extra frame for no test value.
T_RESOLUTION = 5
R_RESOLUTION = 8
TIME_SCALE_TYPES = ("linear", "model_number")  # 2, not all 3 - still genuinely multi-time-scale, just cheaper


def _read_manifest(bundle_path):
    with zipfile.ZipFile(bundle_path) as zf:
        return json.loads(zf.read("manifest.json"))


@requires_point_mass_data
@pytest.mark.parametrize("star_key", [1, 2])
def test_point_mass_binary_multi_timescale_end_to_end(tmp_path, star_key):
    """The real regression scenario: combine multiple time scales in one
    call for a point-mass binary, addressed via EITHER {1: logs} or
    {2: logs} (both are valid ways to describe "star `star_key` is the one
    real star") - both must collapse to a single-star bundle with the SAME
    point_mass_index, since that's read from the real star's own history
    data, not from which dict key happened to name it."""
    out_path = web_export.prepare_web_bundle(
        {star_key: str(POINT_MASS_BINARY_LOGS)},
        t_resolution=T_RESOLUTION, r_resolution=R_RESOLUTION,
        save_to_dir=str(tmp_path / f"out_key{star_key}"),
        time_scale_types=TIME_SCALE_TYPES,
    )
    assert os.path.isfile(out_path)
    manifest = _read_manifest(out_path)

    assert manifest["format_version"] == web_export.FORMAT_VERSION_COMBINED
    assert manifest["is_binary"] is False
    assert set(manifest["time_scale_types"]) == set(TIME_SCALE_TYPES)
    for ts in TIME_SCALE_TYPES:
        variant = manifest["variants"][ts]
        assert variant["point_mass_index"] == 2  # star 2 is the point mass, regardless of star_key above
        assert variant["t_resolution"] == T_RESOLUTION
        assert variant["has_rochelobe"], "a point-mass companion with real mass-transfer history should still get Roche lobe geometry"


@requires_real_binary_data
def test_real_two_star_binary_multi_timescale_end_to_end(tmp_path):
    """A genuine two-star binary, combining both time scales AND both
    stars into one bundle in a single prepare_web_bundle() call."""
    out_path = web_export.prepare_web_bundle(
        {1: str(REAL_BINARY_LOGS1), 2: str(REAL_BINARY_LOGS2)},
        t_resolution=T_RESOLUTION, r_resolution=R_RESOLUTION,
        save_to_dir=str(tmp_path / "out"),
        filename_history={1: "history1.data", 2: "history2.data"},
        time_scale_types=TIME_SCALE_TYPES,
    )
    assert os.path.isfile(out_path)
    manifest = _read_manifest(out_path)

    assert manifest["is_binary"] is True
    assert set(manifest["time_scale_types"]) == set(TIME_SCALE_TYPES)
    for ts in TIME_SCALE_TYPES:
        variant = manifest["variants"][ts]
        assert set(variant.keys()) == {"star1", "star2"}
        assert variant["star1"]["binary_nr"] == 1
        assert variant["star2"]["binary_nr"] == 2
        assert variant["star1"]["point_mass_index"] == 0
        assert variant["star2"]["point_mass_index"] == 0


@requires_real_binary_data
def test_mismatched_filename_history_type_raises_before_any_real_work(tmp_path):
    """Same boundary check as test_prepare_web_bundle.py's mocked version,
    re-confirmed against a real binary dict - must fail immediately, not
    after however many minutes convertMesaData would otherwise spend on
    star 1 before crashing on star 2's lookup."""
    with pytest.raises(AssertionError, match="filename_history"):
        web_export.prepare_web_bundle(
            {1: str(REAL_BINARY_LOGS1), 2: str(REAL_BINARY_LOGS2)},
            t_resolution=T_RESOLUTION, r_resolution=R_RESOLUTION,
            save_to_dir=str(tmp_path / "out"),
            filename_history="history1.data",  # should be a {1: ..., 2: ...} dict
            time_scale_types=TIME_SCALE_TYPES,
        )
