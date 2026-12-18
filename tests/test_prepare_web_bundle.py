"""Regression tests for web_export.prepare_web_bundle()'s own binary/
point-mass plumbing - the "run every time_scale_type, combine into one
bundle" convenience wrapper Ben asked for ("I want another function that
always runs all three time scale options and if it is a binary it always
does both stars... combines all these into a combined .tulips3dweb file").

The bug this file guards against: adding that combine-everything loop over
time_scale_types (and, for a binary, over both stars) made it easy to get
the per-call arguments wrong for exactly the point-mass-companion case
(a binary with only ONE real star's LOGS directory, e.g.
MESA_data/production/example_models_rob_binary - star 2 is an 8.8 Msun
point mass, no LOGS2 at all) - a single-key dict like {2: logs_dir} was
silently collapsing to the single-star path but still getting tagged
binary_nr=1 instead of 2, and a wrong (non-dict) filename_history for a
real two-star binary produced an opaque AttributeError deep inside the
nr-lookup instead of a clear error at the boundary. See
mesa_data_interp.py's own MAX_NONINTERACTING_SEPARATION_TO_RADIUS_RATIO
comment for the closely-related (but separate) "fake companion" bug that
was fixed in the same pass.

These tests mock out convertMesaData/export_for_web_combined entirely (no
real MESA data needed, runs in well under a second) so they isolate
exactly prepare_web_bundle's own argument-plumbing logic - the thing that
actually broke - from convertMesaData's own (much more expensive, already
covered by test_prepare_web_bundle_real_data.py) data-processing correctness.
"""
import pytest

from DataPrepTulips3D import web_export


@pytest.fixture
def fake_convert(monkeypatch):
    """Patches mesa_data_interp.convertMesaData (what prepare_web_bundle's
    own local `from .mesa_data_interp import convertMesaData` picks up at
    call time) with a recorder that returns a minimal-but-valid
    MESA_data_dict, and also patches export_for_web_combined to a no-op
    recorder so no actual bundle needs to be written to disk. Returns the
    list of convertMesaData call kwargs, in call order."""
    calls = []

    def _fake_convert_mesa_data(**kwargs):
        calls.append(kwargs)
        # Bare minimum a downstream export_for_web_combined/_collect_leaf
        # call would need - irrelevant here since export_for_web_combined
        # itself is also stubbed out below, but keeps this fixture honest
        # about what convertMesaData's real contract returns.
        return {"time_scale_type": kwargs.get("time_scale_type"), "binary_nr": kwargs.get("binary_nr")}

    monkeypatch.setattr("DataPrepTulips3D.mesa_data_interp.convertMesaData", _fake_convert_mesa_data)
    monkeypatch.setattr(web_export, "export_for_web_combined", lambda variants, out_path, is_binary=False: out_path)
    return calls


def test_single_star_plain_path(fake_convert, tmp_path):
    """A plain string mesa_LOGS_directory (the ordinary single-star case)
    must stay is_binary=False, binary_nr=1, for every default time scale."""
    web_export.prepare_web_bundle("some/logs", t_resolution=5, r_resolution=8, save_to_dir=str(tmp_path))

    assert len(fake_convert) == 3  # the 3 default time_scale_types
    for call in fake_convert:
        assert call["mesa_LOGS_directory"] == "some/logs"
        assert call["is_binary"] is False
        assert call["binary_nr"] == 1


def test_point_mass_dict_key_1_collapses_to_single_star(fake_convert, tmp_path):
    """{1: logs_dir} (point-mass companion, star 1 is the real star) must
    collapse to the single-star path - is_binary=False - while still
    tagging binary_nr=1, matching which key named the real star."""
    web_export.prepare_web_bundle({1: "star1/logs"}, t_resolution=5, r_resolution=8, save_to_dir=str(tmp_path))

    assert len(fake_convert) == 3
    for call in fake_convert:
        assert call["mesa_LOGS_directory"] == "star1/logs"
        assert call["is_binary"] is False
        assert call["binary_nr"] == 1


def test_point_mass_dict_key_2_collapses_with_correct_binary_nr(fake_convert, tmp_path):
    """{2: logs_dir} (point-mass companion, star 2 is the real star - e.g.
    the real MESA_data/production/example_models_rob_binary shape) must
    ALSO collapse to is_binary=False, but keep binary_nr=2 - this is the
    exact regression: before the fix, this silently got tagged binary_nr=1
    regardless of which key actually named the real star."""
    web_export.prepare_web_bundle({2: "star2/logs"}, t_resolution=5, r_resolution=8, save_to_dir=str(tmp_path))

    assert len(fake_convert) == 3
    for call in fake_convert:
        assert call["mesa_LOGS_directory"] == "star2/logs"
        assert call["is_binary"] is False
        assert call["binary_nr"] == 2  # NOT 1


def test_point_mass_dict_with_explicit_none_companion(fake_convert, tmp_path):
    """{1: logs_dir, 2: None} (companion explicitly spelled out as absent,
    not just omitted) must behave identically to the single-key {1: ...}
    case."""
    web_export.prepare_web_bundle({1: "star1/logs", 2: None}, t_resolution=5, r_resolution=8, save_to_dir=str(tmp_path))

    assert len(fake_convert) == 3
    for call in fake_convert:
        assert call["mesa_LOGS_directory"] == "star1/logs"
        assert call["is_binary"] is False
        assert call["binary_nr"] == 1


def test_point_mass_dict_collapses_matching_filename_history(fake_convert, tmp_path):
    """When a point-mass dict collapses to the single-star path, a dict
    filename_history must collapse down to that one star's own entry via
    .get(), not get passed through to convertMesaData as a whole dict."""
    web_export.prepare_web_bundle(
        {2: "star2/logs"}, t_resolution=5, r_resolution=8, save_to_dir=str(tmp_path),
        filename_history={2: "history2.data"},
    )

    assert len(fake_convert) == 3
    for call in fake_convert:
        assert call["filename_history"] == "history2.data"


def test_real_two_star_binary_runs_both_stars_per_time_scale(fake_convert, tmp_path):
    """A real two-star binary ({1: ..., 2: ...} with both present) must
    call convertMesaData for BOTH stars, for EVERY time_scale_type - the
    actual "combine everything" behavior this function exists for - with
    is_binary=True and each star's own binary_nr/filename_history kept
    straight."""
    web_export.prepare_web_bundle(
        {1: "star1/logs", 2: "star2/logs"}, t_resolution=5, r_resolution=8, save_to_dir=str(tmp_path),
        filename_history={1: "history1.data", 2: "history2.data"},
        time_scale_types=("linear", "model_number"),
    )

    assert len(fake_convert) == 4  # 2 time scales x 2 stars
    by_nr = {(c["binary_nr"], c["time_scale_type"]): c for c in fake_convert}
    assert set(by_nr) == {(1, "linear"), (2, "linear"), (1, "model_number"), (2, "model_number")}
    for (nr, _ts), call in by_nr.items():
        assert call["is_binary"] is True
        assert call["mesa_LOGS_directory"] == f"star{nr}/logs"
        assert call["filename_history"] == f"history{nr}.data"


def test_invalid_filename_history_type_raises_clear_error(fake_convert, tmp_path):
    """A plain string filename_history against a binary (dict-shaped)
    mesa_LOGS_directory used to raise an opaque AttributeError deep inside
    the per-star `.get(nr)` lookup - it must now fail fast, at the
    boundary, with a message that actually names the problem."""
    with pytest.raises(AssertionError, match="filename_history"):
        web_export.prepare_web_bundle(
            {1: "star1/logs", 2: "star2/logs"}, t_resolution=5, r_resolution=8, save_to_dir=str(tmp_path),
            filename_history="not_a_dict.data",
        )
    assert len(fake_convert) == 0  # must fail before ever calling convertMesaData


def test_binary_dict_with_no_real_star_raises(fake_convert, tmp_path):
    """{1: None, 2: None} - no real star's LOGS at all - must raise rather
    than silently doing nothing or crashing later with a confusing error."""
    with pytest.raises(AssertionError):
        web_export.prepare_web_bundle({1: None, 2: None}, t_resolution=5, r_resolution=8, save_to_dir=str(tmp_path))
    assert len(fake_convert) == 0


def test_binary_dict_with_bad_keys_raises(fake_convert, tmp_path):
    """A dict mesa_LOGS_directory with a key outside {1, 2} must raise
    rather than silently being treated as some other star number."""
    with pytest.raises(AssertionError):
        web_export.prepare_web_bundle({3: "logs"}, t_resolution=5, r_resolution=8, save_to_dir=str(tmp_path))
    assert len(fake_convert) == 0
