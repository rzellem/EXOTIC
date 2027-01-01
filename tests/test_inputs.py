import json
import requests
import pytest
import numpy as np
from astropy.io import fits

import exotic.inputs as inputs_module
from exotic.inputs import Inputs, camera, parse_aavso_prereduced_overrides
from exotic.utils import NEXTASTRO_ELEVATION_URL, OPEN_ELEVATION_TIMEOUT, OPEN_ELEVATION_URL


@pytest.mark.parametrize("prompted", [False, True])
def test_search_init_accepts_literal_ok_filename(tmp_path, monkeypatch, prompted):
    init_file = tmp_path / "ok"
    init_file.write_text(json.dumps({
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {"Planet Name": "HAT-P-32 b"},
    }))
    monkeypatch.chdir(tmp_path)
    answers = iter(["ok"] if prompted else [])
    monkeypatch.setattr(inputs_module, "user_input", lambda *args, **kwargs: next(answers))

    result, parameters = Inputs(init_opt="y").search_init(None if prompted else "ok", {})

    assert result.resolve() == init_file
    assert parameters["pName"] == "HAT-P-32 b"


@pytest.mark.parametrize("prompted", [False, True])
def test_prereduced_accepts_literal_ok_filename(tmp_path, monkeypatch, prompted):
    data_file = tmp_path / "ok"
    data_file.write_text("example light curve\n")
    monkeypatch.chdir(tmp_path)
    answers = iter(["ok"] if prompted else [])
    monkeypatch.setattr(inputs_module, "user_input", lambda *args, **kwargs: next(answers))

    result = inputs_module.prereduced_file(None if prompted else "ok")

    assert result.resolve() == data_file


def test_camera_accepts_cmos_as_ccd_without_prompt():
    assert camera("CMOS") == "CCD"


def test_camera_defaults_to_ccd_when_missing_or_unrecognized():
    assert camera(None) == "CCD"
    assert camera("") == "CCD"
    assert camera("mirrorless") == "CCD"


def test_camera_keeps_dslr_as_dslr():
    assert camera("DSLR") == "DSLR"
    assert camera("canon dslr") == "DSLR"


@pytest.mark.parametrize("non_interactive_run", [False, True])
@pytest.mark.parametrize("elev", ["275.5", 0, -25])
def test_elevation_uses_explicit_inits_value_without_header_or_online_lookup(monkeypatch, non_interactive_run, elev):
    def fail_online_lookup(*args, **kwargs):
        raise AssertionError("Open-Elevation must not be called for an explicit inits value")

    monkeypatch.setattr(inputs_module, "open_elevation", fail_online_lookup)

    assert inputs_module.elevation(
        elev, -33.8, 151.2, hdr={"HEIGHT": 999}, non_interactive_run=non_interactive_run,
    ) == pytest.approx(float(elev))


@pytest.mark.parametrize(
    "header_key",
    ("HEIGHT", "ELEVATION", "ELE", "EL", "OBSGEO-H", "ALT-OBS", "SITEELEV"),
)
@pytest.mark.parametrize("non_interactive_run", [False, True])
def test_elevation_uses_each_supported_fits_header_before_online_lookup(monkeypatch, header_key, non_interactive_run):
    def fail_online_lookup(*args, **kwargs):
        raise AssertionError("Open-Elevation must not be called when the FITS header has an elevation")

    monkeypatch.setattr(inputs_module, "open_elevation", fail_online_lookup)

    assert inputs_module.elevation(
        "", -33.8, 151.2, hdr={header_key: "432.1"}, non_interactive_run=non_interactive_run,
    ) == pytest.approx(432.1)


@pytest.mark.parametrize("non_interactive_run", [False, True])
@pytest.mark.parametrize("lookup_elevation", [81.0, 0.0, -25.0])
def test_elevation_calls_open_elevation_when_inits_and_fits_values_are_blank(
    monkeypatch, non_interactive_run, lookup_elevation,
):
    calls = []
    monkeypatch.setattr(inputs_module, "open_elevation", lambda lat, long: calls.append((lat, long)) or lookup_elevation)
    monkeypatch.setattr(inputs_module, "nextastro_elevation", lambda *args: pytest.fail("Unexpected fallback lookup"))
    monkeypatch.setattr(inputs_module, "animate_toggle", lambda *args: None)

    result = inputs_module.elevation(
        "", -33.8, 151.2, hdr={"HEIGHT": "", "SITEELEV": "N/A"}, non_interactive_run=non_interactive_run,
    )

    assert result == pytest.approx(lookup_elevation)
    assert calls == [(-33.8, 151.2)]


@pytest.mark.parametrize(("archive_height", "expected"), [(82.5, 82.5), (0.0, 0.0), (-25.0, -25.0), (None, 0.0)])
def test_elevation_uses_nextastro_after_open_elevation_retries(monkeypatch, archive_height, expected):
    calls = []

    def get(url, *, params, timeout):
        calls.append((url, params, timeout))
        if url == OPEN_ELEVATION_URL:
            raise requests.Timeout("Open-Elevation timed out")
        response = requests.Response()
        response.status_code = 200
        response._content = json.dumps({"elevation_m": archive_height}).encode()
        return response

    monkeypatch.setattr(requests, "get", get)
    monkeypatch.setattr(inputs_module, "open_elevation", inputs_module.open_elevation.retry_with(wait=lambda _: 0))
    monkeypatch.setattr(inputs_module, "animate_toggle", lambda *args: None)
    monkeypatch.setattr(inputs_module, "user_input", lambda *args, **kwargs: pytest.fail("Unexpected elevation prompt"))

    assert inputs_module.elevation("", -33.8, 151.2, non_interactive_run=True) == expected
    assert calls == [
        (OPEN_ELEVATION_URL, {"locations": "-33.8,151.2"}, OPEN_ELEVATION_TIMEOUT),
    ] * 3 + [
        (NEXTASTRO_ELEVATION_URL, {"lat": -33.8, "lon": 151.2}, OPEN_ELEVATION_TIMEOUT),
    ]


@pytest.mark.parametrize("invalid_inits_value", ("not-a-number", "nan", "inf"))
def test_elevation_treats_invalid_inits_value_as_missing(monkeypatch, invalid_inits_value):
    monkeypatch.setattr(inputs_module, "open_elevation", lambda lat, long: 81.0)
    monkeypatch.setattr(inputs_module, "animate_toggle", lambda *args: None)

    result = inputs_module.elevation(invalid_inits_value, -33.8, 151.2, hdr={})

    assert result == pytest.approx(81.0)


def test_elevation_prompts_when_both_providers_fail(monkeypatch):
    prompts = []
    monkeypatch.setattr(inputs_module, "open_elevation", lambda lat, long: None)
    monkeypatch.setattr(inputs_module, "nextastro_elevation", lambda lat, long: None)
    monkeypatch.setattr(inputs_module, "animate_toggle", lambda *args: None)
    monkeypatch.setattr(
        inputs_module,
        "user_input",
        lambda prompt, type_: prompts.append(prompt) or 123.0,
    )

    result = inputs_module.elevation("", -33.8, 151.2, hdr={})

    assert result == pytest.approx(123.0)
    assert prompts == ["Enter the elevation (in meters) of where you observed: "]


@pytest.mark.parametrize("lookup_elevation", [None, False, "N/A", float("nan"), float("inf")])
def test_elevation_defaults_to_zero_without_prompt_when_non_interactive_lookup_fails(monkeypatch, lookup_elevation):
    messages = []
    monkeypatch.setattr(inputs_module, "open_elevation", lambda lat, long: lookup_elevation)
    monkeypatch.setattr(inputs_module, "nextastro_elevation", lambda lat, long: None)
    monkeypatch.setattr(inputs_module, "animate_toggle", lambda *args: None)
    monkeypatch.setattr(inputs_module, "user_input", lambda *args, **kwargs: pytest.fail("Unexpected elevation prompt"))
    monkeypatch.setattr(inputs_module, "log_info", lambda message, **kwargs: messages.append((message, kwargs)))

    result = inputs_module.elevation("", -33.8, 151.2, hdr={}, non_interactive_run=True)

    assert result == 0.0
    assert any("Using 0 metres" in message and kwargs.get("warn") for message, kwargs in messages)


def test_elevation_skips_invalid_header_alias_and_uses_later_valid_alias(monkeypatch):
    def fail_online_lookup(*args, **kwargs):
        raise AssertionError("Open-Elevation must not be called when another FITS alias has an elevation")

    monkeypatch.setattr(inputs_module, "open_elevation", fail_online_lookup)

    result = inputs_module.elevation("", -33.8, 151.2, hdr={"HEIGHT": "unknown", "OBSGEO-H": 612})

    assert result == pytest.approx(612.0)


@pytest.mark.parametrize("suffix", (".fits", ".fits.fz"))
def test_imaging_directory_ignores_canonical_calibration_masters(tmp_path, suffix):
    science_file = tmp_path / "science_001.fits"
    fits.writeto(science_file, np.ones((2, 2)), overwrite=True)
    for filename in (f"masterbias{suffix}", f"masterdark{suffix}", f"masterflat{suffix}"):
        fits.writeto(tmp_path / filename, np.ones((2, 2)), overwrite=True)

    result = inputs_module.imaging_files(str(tmp_path))

    assert result == [str(science_file)]


def test_image_calibrations_prefers_masters_next_to_science_images(tmp_path):
    science_file = tmp_path / "science_001.fits"
    fits.writeto(science_file, np.ones((2, 2)), overwrite=True)
    for filename in ("MasterBias.fits", "MasterDark.fits", "MasterFlat.fits"):
        fits.writeto(tmp_path / filename, np.ones((2, 2)), overwrite=True)

    flats, darks, biases = inputs_module.image_calibrations(
        None,
        None,
        None,
        "y",
        science_images=[str(science_file)],
    )

    assert flats == [str(tmp_path / "MasterFlat.fits")]
    assert darks == [str(tmp_path / "MasterDark.fits")]
    assert biases == [str(tmp_path / "MasterBias.fits")]


@pytest.mark.parametrize("normal_also_present", (False, True))
def test_image_calibrations_discovers_compressed_masters(tmp_path, normal_also_present):
    science_file = tmp_path / "science_001.fits"
    fits.writeto(science_file, np.ones((2, 2)))
    for kind in ("bias", "dark", "flat"):
        fits.HDUList([
            fits.PrimaryHDU(), fits.CompImageHDU(data=np.ones((2, 2)))
        ]).writeto(tmp_path / f"master{kind}.fits.fz")
        if normal_also_present:
            fits.writeto(tmp_path / f"master{kind}.fits", np.ones((2, 2)))

    flats, darks, biases = inputs_module.image_calibrations(
        None, None, None, "y", science_images=[str(science_file)]
    )

    suffix = ".fits" if normal_also_present else ".fits.fz"
    assert flats == [str(tmp_path / f"masterflat{suffix}")]
    assert darks == [str(tmp_path / f"masterdark{suffix}")]
    assert biases == [str(tmp_path / f"masterbias{suffix}")]


def test_complete_co_located_masters_skip_interactive_calibration_prompt(tmp_path, monkeypatch):
    science_file = tmp_path / "science_001.fits"
    fits.writeto(science_file, np.ones((2, 2)), overwrite=True)
    for filename in ("MasterBias.fits", "MasterDark.fits", "MasterFlat.fits"):
        fits.writeto(tmp_path / filename, np.ones((2, 2)), overwrite=True)

    monkeypatch.setattr(
        inputs_module,
        "user_input",
        lambda *_args, **_kwargs: pytest.fail(
            "a complete set of co-located masters must not prompt"
        ),
    )

    flats, darks, biases = inputs_module.image_calibrations(
        None,
        None,
        None,
        "n",
        science_images=[str(science_file)],
    )

    assert flats == [str(tmp_path / "MasterFlat.fits")]
    assert darks == [str(tmp_path / "MasterDark.fits")]
    assert biases == [str(tmp_path / "MasterBias.fits")]


@pytest.mark.parametrize("parser", [inputs_module.plate_solution_opt, inputs_module.aavso_comp])
def test_user_info_boolean_options_accept_supported_forms_without_prompt(monkeypatch, parser):
    monkeypatch.setattr(
        inputs_module,
        "user_input",
        lambda *_args, **_kwargs: pytest.fail("valid boolean initialization value must not prompt"),
    )

    for value in (True, 1, "1", "y", "Y", "yes", "TRUE", "on"):
        assert parser(value) == "y"

    for value in (False, 0, "0", "n", "N", "no", "FALSE", "off"):
        assert parser(value) == "n"


def test_comparison_star_coords_accepts_more_than_ten_manual_comps():
    comp_stars = [[float(index), float(index + 1)] for index in range(12)]

    assert inputs_module.comparison_star_coords(comp_stars, rt_bool=False) == comp_stars


def test_comparison_star_radec_coords_accepts_decimal_and_sexagesimal_pairs():
    coords = inputs_module.comparison_star_radec_coords([
        [31.04125, 46.68972],
        ["02:04:09.90", "+46:41:23.0"],
        [],
    ])

    assert coords[0] == pytest.approx([31.04125, 46.68972])
    assert coords[1][0] == pytest.approx(31.04125)
    assert coords[1][1] == pytest.approx(46.6897222222)


def test_comp_params_accepts_comparison_radec_without_pixel_coordinates(tmp_path):
    init_data = {
        "user_info": {
            "Comparison Star(s) X & Y Pixel": [],
            "Comparison Star(s) RA & Dec": [[31.04125, 46.68972]],
        },
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data), encoding="utf-8")

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert np.allclose(inputs.info_dict["comp_stars_radec"], [[31.04125, 46.68972]])


def test_comp_params_accepts_sexagesimal_comparison_radec_in_exact_mode(tmp_path):
    init_data = {
        "user_info": {
            "Comparison Star(s) X & Y Pixel": [],
            "Comparison Star(s) RA & Dec": [["18:37:32.87", "+18:45:39.4"]],
        },
        "optional_info": {
            "use_exactly_the_comps_provided": True,
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data), encoding="utf-8")

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert np.allclose(
        inputs.info_dict["comp_stars_radec"],
        [[279.3869583333, 18.7609444444]],
    )
    assert inputs.info_dict["use_exactly_the_comps_provided"] is True


def test_comp_params_rejects_simultaneous_pixel_and_radec_comparisons(tmp_path):
    init_data = {
        "user_info": {
            "Comparison Star(s) X & Y Pixel": [[465, 183]],
            "Comparison Star(s) RA & Dec": [[31.04125, 46.68972]],
        },
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data), encoding="utf-8")

    with pytest.raises(ValueError, match="either .*X & Y Pixel.*or .*RA & Dec.*not both"):
        Inputs(init_opt="y").comp_params(init_file, {})


def test_comp_params_accepts_verbose_camera_key(tmp_path):
    init_data = {
        "user_info": {
            "Camera Type (e.g., CCD or DSLR; Note: if you are using a CMOS, please enter CCD here and then note your actual camera type in \"Observing Notes\")": "CCD"
        },
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["camera"] == "CCD"


def test_comp_params_defaults_require_comp_star_to_yes(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["require_comp_star"] == "y"


def test_comp_params_defaults_aavso_comp_to_no(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["aavso_comp"] == "n"


def test_comp_params_defaults_stellar_variability_only_to_false(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["stellar_variability_only"] is False


def test_comp_params_reads_stellar_variability_only_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {
            "stellar_variability_only": True,
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["stellar_variability_only"] is True


def test_comp_params_defaults_apparent_and_exact_comparison_options(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["require_apparent_magnitudes"] is True
    assert inputs.info_dict["use_exactly_the_comps_provided"] is False
    assert inputs.info_dict['allow_partial_comparison_ensemble'] is False


def test_comp_params_reads_apparent_and_exact_comparison_options(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {
            'allow_partial_comparison_ensemble': True,
            "require_apparent_magnitudes": False,
            "use_exactly_the_comps_provided": True,
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["require_apparent_magnitudes"] is False
    assert inputs.info_dict["use_exactly_the_comps_provided"] is True
    assert inputs.info_dict['allow_partial_comparison_ensemble'] is True


def test_comp_params_accepts_exact_comparison_option_beside_user_coordinates(tmp_path):
    init_data = {
        "user_info": {
            "Comparison Star(s) RA & Dec": [[279.3869583, 18.7609444]],
            "use_exactly_the_comps_provided": True,
        },
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data), encoding="utf-8")

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_exactly_the_comps_provided"] is True


def test_optional_info_exact_comparison_option_overrides_user_info_alias(tmp_path):
    init_data = {
        "user_info": {
            "Comparison Star(s) RA & Dec": [[279.3869583, 18.7609444]],
            "use_exactly_the_comps_provided": True,
        },
        "optional_info": {
            "use_exactly_the_comps_provided": False,
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data), encoding="utf-8")

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_exactly_the_comps_provided"] is False


def test_comp_params_defaults_stellar_variability_ensemble_to_true(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_ensemble_photometry_for_stellar_variability"] is True


def test_comp_params_reads_stellar_variability_ensemble_opt_out(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {
            "use_ensemble_photometry_for_stellar_variability": False,
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_ensemble_photometry_for_stellar_variability"] is False


def test_comp_params_defaults_independent_ensemble_comparison_limits_to_five(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["maximum_number_of_ensemble_comparisons_for_transit"] == 5
    assert (
        inputs.info_dict["maximum_number_of_ensemble_comparisons_for_stellar_variability"]
        == 5
    )


def test_comp_params_reads_different_transit_and_variability_ensemble_limits(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {
            "maximum_number_of_ensemble_comparisons_for_transit": 250,
            "maximum_number_of_ensemble_comparisons_for_stellar_variability": 125,
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["maximum_number_of_ensemble_comparisons_for_transit"] == 250
    assert (
        inputs.info_dict["maximum_number_of_ensemble_comparisons_for_stellar_variability"]
        == 125
    )


def test_comp_params_defaults_fortuitous_variable_photometry_to_true(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["photometer_fortuitous_variables"] is True


def test_comp_params_reads_fortuitous_variable_photometry_opt_out(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"photometer_fortuitous_variables": False},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["photometer_fortuitous_variables"] is False


def test_comp_params_defaults_fortuitous_variables_to_single_comparison(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_single_comparison_for_fortuitous_variables"] is True


def test_comp_params_reads_fortuitous_single_comparison_opt_out(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {
            "use_single_comparison_for_fortuitous_variables": False,
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_single_comparison_for_fortuitous_variables"] is False


def test_comp_params_defaults_nextastro_vsx_cache_first_to_false(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_nextastro_vsx_cache_first"] is False


def test_comp_params_reads_nextastro_vsx_cache_first_opt_in(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"use_nextastro_vsx_cache_first": True},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_nextastro_vsx_cache_first"] is True


def test_comp_params_defaults_overexposure_rejection_options(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["reject_overexposed_stars"] is True
    assert inputs.info_dict["saturation_value"] == pytest.approx(65535.0)
    assert inputs.info_dict["overexposure_threshold_fraction"] == pytest.approx(0.9)


def test_comp_params_reads_overexposure_rejection_options_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {
            "Reject Overexposed Stars? (y/n)": False,
            "Saturation Value": 42000,
            "Overexposure Threshold Fraction": 0.75,
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["reject_overexposed_stars"] is False
    assert inputs.info_dict["saturation_value"] == pytest.approx(42000.0)
    assert inputs.info_dict["overexposure_threshold_fraction"] == pytest.approx(0.75)


@pytest.mark.parametrize("non_interactive_run, configured_elevation", [(False, 1000), (True, 1000), (True, None)])
def test_complete_red_resolves_elevation_and_fits_binning(tmp_path, monkeypatch, non_interactive_run, configured_elevation):
    image_dir = tmp_path / "images"
    image_dir.mkdir()
    save_dir = tmp_path / "results"
    save_dir.mkdir()

    header = fits.Header()
    header["XBINNING"] = 2
    header["YBINNING"] = 3
    fits.PrimaryHDU(data=np.zeros((2, 2)), header=header).writeto(image_dir / "frame.fits")

    init_data = {
        "user_info": {
            "Directory with FITS files": str(image_dir),
            "Directory to Save Plots": str(save_dir),
            "AAVSO Observer Code (blank if none)": "",
            "Secondary Observer Codes (blank if none)": "",
            "Observation date": "2020-01-01",
            "Obs. Latitude": "+32.0",
            "Obs. Longitude": "-110.0",
            "Obs. Elevation (meters)": configured_elevation,
            "Camera Type (CCD or DSLR)": "CCD",
            "Observing Notes": "na",
            "Plate Solution? (y/n)": "n",
            "Add Comparison Stars from AAVSO? (y/n)": "n",
            "Target Star X & Y Pixel": [1, 1],
            "Comparison Star(s) X & Y Pixel": [[2, 2]],
        },
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    def fail_on_prompt(prompt, type_, values=None, max_tries=1000):
        raise AssertionError(f"Unexpected prompt: {prompt}")

    monkeypatch.setattr(inputs_module, "user_input", fail_on_prompt)
    monkeypatch.setattr(inputs_module, "open_elevation", lambda *args: False)
    monkeypatch.setattr(inputs_module, "nextastro_elevation", lambda *args: None)
    monkeypatch.setattr(inputs_module, "animate_toggle", lambda *args: None)

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})
    info_dict, _ = inputs.complete_red("HAT-P-32 b", non_interactive_run=non_interactive_run)

    assert info_dict["pixel_bin"] == "2x3"
    assert info_dict["elev"] == (0.0 if configured_elevation is None else configured_elevation)


def test_comp_params_defaults_ignore_header_wcs_to_no(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["ignore_header_wcs"] == "n"


def test_comp_params_defaults_allow_pixel_alignment_fallback_to_true(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["allow_pixel_alignment_fallback"] is True


def test_comp_params_defaults_prefer_pixel_values_over_wcs_for_target_to_no(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["prefer_pixel_values_over_wcs_for_target"] == "n"


def test_comp_params_defaults_bad_wcs_threshold_percent_to_three(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["bad_wcs_threshold_percent"] == 3.0


def test_comp_params_defaults_pointing_rejection_sigma_to_none(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["pointing_rejection_sigma"] is None


def test_comp_params_defaults_skip_low_comparison_coverage_rejection_to_no(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["skip_low_comparison_coverage_rejection"] == "n"


def test_comp_params_defaults_fit_lightcurve_to_every_comparison_candidate_to_no(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["fit_lightcurve_to_every_comparison_candidate"] == "n"


def test_comp_params_defaults_ultranest_live_points_to_200(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["ultranest_min_num_live_points"] == 200


def test_comp_params_defaults_rprs_search_bound_max_to_half(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["rprs_search_bound_max"] == 0.5


def test_comp_params_defaults_prior_centered_search_restrictions_to_on(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["restrict_rprs_range"] == "y"
    assert inputs.info_dict["restrict_rprs_range_percentage"] == 10.0
    assert inputs.info_dict["restrict_ars_range"] == "y"
    assert inputs.info_dict["restrict_ars_range_percentage"] == 10.0


def test_comp_params_defaults_sparse_posterior_live_point_retry_to_yes(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_sparse_posterior_live_point_retry"] == "y"
    assert inputs.info_dict["do_heavy_final_ultranest_fit"] is False


def test_comp_params_reads_heavy_final_ultranest_opt_in(tmp_path):
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps({
        "user_info": {}, "planetary_parameters": {},
        "optional_info": {"do_heavy_final_ultranest_fit": True},
    }))
    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})
    assert inputs.info_dict["do_heavy_final_ultranest_fit"] is True


def test_comp_params_defaults_exit_at_first_qc_pass_solution_to_yes(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["exit_at_first_qc_pass_solution"] == "y"


def test_comp_params_defaults_disable_vertical_flux_normalization_to_false(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["disable_vertical_flux_normalization"] is False


def test_comp_params_defaults_detect_bad_pixels_before_photometry_to_no(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["detect_bad_pixels_before_photometry"] == "n"


def test_comp_params_defaults_multiprocess_bad_pixel_precheck_to_no(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["multiprocess_bad_pixel_precheck"] == "n"


def test_comp_params_defaults_detrend_on_outoftransit_baseline_to_true(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["detrend_on_outoftransit_baseline"] is True


def test_comp_params_defaults_final_fit_baseline_duration_multiplier_to_one(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["final_fit_baseline_duration_multiplier"] == pytest.approx(1.0)


def test_comp_params_defaults_restrict_baseline_to_an_hour_to_true(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["restrict_baseline_to_an_hour"] is True


def test_comp_params_reads_restrict_baseline_to_an_hour_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"restrict_baseline_to_an_hour": False},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["restrict_baseline_to_an_hour"] is False


def test_comp_params_defaults_use_eebls_tmid_initializer_to_yes(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_eebls_to_initialize_tmid_and_bounds"] == "y"


def test_comp_params_defaults_use_impactparameter_fit_to_yes(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_impactparameter_rather_than_inclination_to_fit"] == "y"
    assert inputs.info_dict["force_fit_inclination"] is False


@pytest.mark.parametrize('value', [True, False, 'y', 'n'])
def test_comp_params_reads_force_fit_inclination(tmp_path, value):
    init_file = tmp_path / 'inits.json'
    init_file.write_text(json.dumps({
        'user_info': {}, 'optional_info': {'force_fit_inclination': value},
        'planetary_parameters': {},
    }))
    inputs = Inputs(init_opt='y')
    inputs.comp_params(init_file, {})
    assert inputs.info_dict['force_fit_inclination'] == value


def test_comp_params_defaults_use_psf_photometry_to_yes(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_psf_photometry"] == "y"


def test_comp_params_defaults_use_aperture_photometry_to_yes(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_aperture_photometry"] == "y"


def test_comp_params_defaults_fast_aperture_mask_to_false(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["fast_aperture_mask"] is False


def test_comp_params_defaults_use_adaptive_apertures_to_false(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_adaptive_apertures"] is False


def test_comp_params_defaults_aperture_corrections_and_full_image_fwhm_to_false(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_aperture_corrections_and_full_image_fwhm"] is False


def test_comp_params_reads_observatory_full_title_from_user_info(tmp_path):
    init_data = {
        "user_info": {"Observatory Full Title": "Whipple Observatory"},
        "optional_info": {},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["obs_name"] == "Whipple Observatory"


def test_comp_params_reads_require_comp_star_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"require_comp_star": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["require_comp_star"] == "n"


def test_comp_params_reads_ignore_header_wcs_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"Ignore WCS in Header and Do Manual Alignment? (y/n)": "y"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["ignore_header_wcs"] == "y"


def test_comp_params_reads_allow_pixel_alignment_fallback_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"allow_pixel_alignment_fallback": True},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["allow_pixel_alignment_fallback"] is True


def test_comp_params_reads_prefer_pixel_values_over_wcs_for_target_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"prefer_pixel_values_over_wcs_for_target": "y"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["prefer_pixel_values_over_wcs_for_target"] == "y"


def test_comp_params_reads_bad_wcs_threshold_percent_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"bad_wcs_threshold_percent": 5.5},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["bad_wcs_threshold_percent"] == 5.5


def test_comp_params_reads_pointing_rejection_sigma_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"pointing_rejection_sigma": 3.5},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["pointing_rejection_sigma"] == 3.5


def test_comp_params_reads_skip_low_comparison_coverage_rejection_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"skip_low_comparison_coverage_rejection": "y"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["skip_low_comparison_coverage_rejection"] == "y"


def test_comp_params_reads_fit_lightcurve_to_every_comparison_candidate_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"fit_lightcurve_to_every_comparison_candidate": "y"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["fit_lightcurve_to_every_comparison_candidate"] == "y"


def test_comp_params_reads_ultranest_live_points_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"minimum number of live points for ultranest": 275},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["ultranest_min_num_live_points"] == 275


@pytest.mark.parametrize('limit', [None, 'auto', 1, 50000, 300000])
def test_comp_params_reads_ultranest_call_budget(tmp_path, limit):
    init_file = tmp_path / 'inits.json'
    init_file.write_text(json.dumps({
        'user_info': {}, 'planetary_parameters': {},
        'optional_info': {'ultranest_max_ncalls': limit},
    }))
    inputs = Inputs(init_opt='y')
    inputs.comp_params(init_file, {})
    assert inputs.info_dict['ultranest_max_ncalls'] == limit


@pytest.mark.parametrize('settings', [
    {},
    {'ultranest_cpu_gate': False, 'ultranest_cpu_threshold': 80},
    {'ultranest_cpu_gate': True, 'ultranest_cpu_threshold': 50},
])
def test_comp_params_reads_cpu_gate_optional_info_without_overriding_environment(tmp_path, settings):
    init_file = tmp_path / 'inits.json'
    init_file.write_text(json.dumps({
        'user_info': {}, 'optional_info': settings, 'planetary_parameters': {},
    }))
    inputs = Inputs(init_opt='y')
    inputs.comp_params(init_file, {})
    assert inputs.info_dict['ultranest_cpu_gate'] == settings.get('ultranest_cpu_gate')
    assert inputs.info_dict['ultranest_cpu_threshold'] == settings.get('ultranest_cpu_threshold')


def test_comp_params_reads_lm_boundary_scout_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"Use LM Boundary Scout Before UltraNest? (y/n)": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_lm_boundary_scout_before_ultranest"] == "n"


def test_comp_params_reads_opt_in_quick_look_mode_and_defaults_off(tmp_path):
    enabled_file = tmp_path / "enabled.json"
    enabled_file.write_text(json.dumps({
        "user_info": {},
        "optional_info": {"quick_look_mode": True},
        "planetary_parameters": {},
    }))
    disabled_file = tmp_path / "disabled.json"
    disabled_file.write_text(json.dumps({
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {},
    }))

    enabled_inputs = Inputs(init_opt="y")
    enabled_inputs.comp_params(enabled_file, {})
    disabled_inputs = Inputs(init_opt="y")
    disabled_inputs.comp_params(disabled_file, {})

    assert enabled_inputs.info_dict["quick_look_mode"] is True
    assert disabled_inputs.info_dict["quick_look_mode"] is False


def test_comp_params_reads_rprs_search_bound_max_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"maximum Rp/Rs search bound": 0.35},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["rprs_search_bound_max"] == 0.35


def test_comp_params_reads_prior_centered_search_restrictions_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {
            "restrict_Rp/Rs_range": "n",
            "restrict_Rp/Rs_range_percentage": 15,
            "restrict_a/Rs_range": "y",
            "restrict_a/Rs_range_percentage": "12.5%",
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["restrict_rprs_range"] == "n"
    assert inputs.info_dict["restrict_rprs_range_percentage"] == 15
    assert inputs.info_dict["restrict_ars_range"] == "y"
    assert inputs.info_dict["restrict_ars_range_percentage"] == "12.5%"


def test_comp_params_reads_prior_rprs_fallback_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"Use Prior Rp/Rs When Posterior Pinned? (y/n)": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_prior_rprs_when_posterior_pinned"] == "n"


def test_comp_params_reads_fast_ultranest_before_final_run_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"run fast ultranest before final run": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["run_fast_ultranest_before_final_run"] == "n"


def test_comp_params_reads_sparse_posterior_live_point_retry_off_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"use_sparse_posterior_live_point_retry": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_sparse_posterior_live_point_retry"] == "n"


def test_comp_params_reads_exit_at_first_qc_pass_solution_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"exit at first QC PASS solution": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["exit_at_first_qc_pass_solution"] == "n"


def test_comp_params_reads_disable_vertical_flux_normalization_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"disable vertical flux normalization": True},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["disable_vertical_flux_normalization"] is True


def test_comp_params_reads_detect_bad_pixels_before_photometry_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"detect_bad_pixels_before_photometry": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["detect_bad_pixels_before_photometry"] == "n"


def test_comp_params_reads_multiprocess_bad_pixel_precheck_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"multiprocess_bad_pixel_precheck": "y"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["multiprocess_bad_pixel_precheck"] == "y"


def test_comp_params_reads_detrend_on_outoftransit_baseline_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"detrend_on_outoftransit_baseline": True},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["detrend_on_outoftransit_baseline"] is True


def test_comp_params_reads_detrend_on_outoftransit_baseline_false_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"detrend_on_outoftransit_baseline": False},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["detrend_on_outoftransit_baseline"] is False


def test_comp_params_reads_final_fit_baseline_duration_multiplier_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"final_fit_baseline_duration_multiplier": 1.75},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["final_fit_baseline_duration_multiplier"] == pytest.approx(1.75)


def test_comp_params_reads_use_eebls_tmid_initializer_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"Use EEBLS to Initialize Tmid and Bounds? (y/n)": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_eebls_to_initialize_tmid_and_bounds"] == "n"


def test_comp_params_reads_use_impactparameter_fit_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"use_impactparameter_rather_than_inclination_to_fit": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_impactparameter_rather_than_inclination_to_fit"] == "n"


def test_comp_params_reads_use_psf_photometry_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"use_psf_photometry": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_psf_photometry"] == "n"


def test_comp_params_reads_use_legacy_psf_flux_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"use_legacy_psf_flux": "y"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_legacy_psf_flux"] == "y"


def test_comp_params_reads_psf_seed_track_directory_from_optional_info(tmp_path):
    seed_dir = tmp_path / "old_run"
    init_data = {
        "user_info": {},
        "optional_info": {"psf_seed_track_directory": str(seed_dir)},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["psf_seed_track_directory"] == str(seed_dir)


def test_comp_params_reads_final_fit_phase_residual_clip_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"run_final_fit_phase_residual_clip": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["run_final_fit_phase_residual_clip"] == "n"


def test_comp_params_reads_use_aperture_photometry_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"use_aperture_photometry": "n"},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_aperture_photometry"] == "n"


def test_comp_params_reads_use_adaptive_apertures_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"use_adaptive_apertures": True},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_adaptive_apertures"] is True


def test_comp_params_reads_aperture_corrections_and_full_image_fwhm_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {"use_aperture_corrections_and_full_image_fwhm": True},
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["use_aperture_corrections_and_full_image_fwhm"] is True


def test_comp_params_reads_noise_budget_terms_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {
            "gain_electrons_per_adu": 1.7,
            "read_noise_electrons": 5.2,
            "dark_current_electrons_per_second_per_pixel": 0.03,
            "flat_field_fractional_error": 0.004,
            "telescope_aperture_m": 0.28,
            "scintillation_coefficient": 0.09,
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["gain_electrons_per_adu"] == pytest.approx(1.7)
    assert inputs.info_dict["read_noise_electrons"] == pytest.approx(5.2)
    assert inputs.info_dict["dark_current_electrons_per_second_per_pixel"] == pytest.approx(0.03)
    assert inputs.info_dict["flat_field_fractional_error"] == pytest.approx(0.004)
    assert inputs.info_dict["telescope_aperture_m"] == pytest.approx(0.28)
    assert inputs.info_dict["scintillation_coefficient"] == pytest.approx(0.09)


def test_comp_params_reads_colour_term_metadata_from_optional_info(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {
            "colour_term": -0.045,
            "colour_term_error": 0.004,
            "colour_term_index": "r-i",
            "colour_term_bv": -0.031,
            "colour_term_bv_error": 0.003,
            "colour_term_bprp": -0.028,
            "colour_term_bprp_error": 0.002,
            "colour_equation_filter": "rp",
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["colour_term"] == pytest.approx(-0.045)
    assert inputs.info_dict["colour_term_error"] == pytest.approx(0.004)
    assert inputs.info_dict["colour_term_index"] == "r-i"
    assert inputs.info_dict["colour_term_bv"] == pytest.approx(-0.031)
    assert inputs.info_dict["colour_term_bv_error"] == pytest.approx(0.003)
    assert inputs.info_dict["colour_term_bprp"] == pytest.approx(-0.028)
    assert inputs.info_dict["colour_term_bprp_error"] == pytest.approx(0.002)
    assert inputs.info_dict["colour_equation_filter"] == "rp"


class DummyResponse:
    def __init__(self, payload):
        self._payload = payload

    def raise_for_status(self):
        return None

    def json(self):
        return self._payload


def test_comp_params_fetches_missing_gaia_astrometry_from_nextastro(tmp_path, monkeypatch):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {
            "Target Star RA": "01:02:03",
            "Target Star Dec": "+04:05:06",
            "Star Distance (pc)": None,
            "Star Proper Motion RA (mas/yr)": "",
            "Star Proper Motion DEC (mas/yr)": "null",
        },
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    called = {}

    def fake_get(url, params, timeout):
        called["url"] = url
        called["params"] = params
        called["timeout"] = timeout
        return DummyResponse({
            "gaia": {
                "distance_pc": 200.0,
                "pmra_mas_per_year": 10.0,
                "pmdec_mas_per_year": -20.0,
            }
        })

    monkeypatch.setattr(inputs_module.requests, "get", fake_get)

    inputs = Inputs(init_opt="y")
    planet_dict = inputs.comp_params(init_file, {})

    assert called["url"] == "https://archive.nextastro.org/single_star_gaia_distpm"
    assert called["timeout"] == 30
    assert called["params"]["ra"] == pytest.approx(15.5125)
    assert called["params"]["dec"] == pytest.approx(4.085)
    assert planet_dict["dist"] == 200.0
    assert planet_dict["pm_ra"] == 10.0
    assert planet_dict["pm_dec"] == -20.0


def test_comp_params_only_backfills_missing_gaia_fields(tmp_path, monkeypatch):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {
            "Target Star RA": 123.4501,
            "Target Star Dec": -12.3402,
            "Star Distance (pc)": 111.0,
            "Star Proper Motion RA (mas/yr)": None,
            "Star Proper Motion DEC (mas/yr)": "",
        },
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    monkeypatch.setattr(
        inputs_module.requests,
        "get",
        lambda url, params, timeout: DummyResponse({
            "gaia": {
                "distance_pc": 222.0,
                "pmra_mas_per_year": 8.5,
                "pmdec_mas_per_year": -4.25,
            }
        }),
    )

    inputs = Inputs(init_opt="y")
    planet_dict = inputs.comp_params(init_file, {})

    assert planet_dict["dist"] == 111.0
    assert planet_dict["pm_ra"] == 8.5
    assert planet_dict["pm_dec"] == -4.25


def test_comp_params_continues_when_nextastro_gaia_lookup_fails(tmp_path, monkeypatch):
    init_data = {
        "user_info": {},
        "optional_info": {},
        "planetary_parameters": {
            "Target Star RA": 123.4501,
            "Target Star Dec": -12.3402,
            "Star Distance (pc)": None,
            "Star Proper Motion RA (mas/yr)": "",
            "Star Proper Motion DEC (mas/yr)": None,
        },
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    def raise_request_exception(*args, **kwargs):
        raise requests.exceptions.RequestException("service unavailable")

    monkeypatch.setattr(inputs_module.requests, "get", raise_request_exception)

    inputs = Inputs(init_opt="y")
    planet_dict = inputs.comp_params(init_file, {})

    assert planet_dict["dist"] is None
    assert planet_dict["pm_ra"] == ""
    assert planet_dict["pm_dec"] is None


def test_prereduced_mode_forces_aavso_comp_to_no(tmp_path):
    pre_reduced_file = tmp_path / "prereduced.txt"
    pre_reduced_file.write_text("time flux uncertainty\n")

    inputs = Inputs(init_opt="y")
    inputs.info_dict.update({
        "save": str(tmp_path),
        "aavso_num": "RTZ",
        "second_obs": "",
        "date": "2020-01-01",
        "lat": "+0.0",
        "long": "+0.0",
        "elev": 1.0,
        "camera": "CCD",
        "pixel_bin": "1x1",
        "notes": "na",
        "aavso_comp": "y",
        "prered_file": str(pre_reduced_file),
        "exposure": 60.0,
        "file_units": "flux",
        "file_time": "BJD_TDB",
        "phot_comp_star": {"ra": "", "dec": "", "x": "", "y": ""},
    })

    info_dict, _ = inputs.prereduced("HAT-P-32 b")

    assert info_dict["aavso_comp"] == "n"


@pytest.mark.parametrize("non_interactive_run", [False, True])
def test_prereduced_allows_blank_observatory_location_for_bjd_tdb(tmp_path, monkeypatch, non_interactive_run):
    pre_reduced_file = tmp_path / "prereduced.txt"
    pre_reduced_file.write_text("time flux uncertainty\n")

    inputs = Inputs(init_opt="y")
    inputs.info_dict.update({
        "save": str(tmp_path),
        "aavso_num": "RTZ",
        "second_obs": "",
        "date": "2020-01-01",
        "lat": "",
        "long": "",
        "elev": "",
        "camera": "CCD",
        "pixel_bin": "1x1",
        "notes": "na",
        "aavso_comp": "y",
        "prered_file": str(pre_reduced_file),
        "exposure": 60.0,
        "file_units": "flux",
        "file_time": "BJD_TDB",
        "phot_comp_star": None,
    })

    monkeypatch.setattr(inputs_module, "user_input", lambda *args, **kwargs: pytest.fail("Unexpected prompt"))

    info_dict, _ = inputs.prereduced("HAT-P-32 b", non_interactive_run=non_interactive_run)

    assert info_dict["lat"] is None
    assert info_dict["long"] is None
    assert info_dict["elev"] == (0.0 if non_interactive_run else None)


def test_comp_params_accepts_blank_if_none_phot_comp_star_key(tmp_path):
    init_data = {
        "user_info": {},
        "optional_info": {
            "Comparison Star used in Photometry (blank if none)": {
                "ra": "",
                "dec": "",
                "x": "493",
                "y": "202",
            }
        },
        "planetary_parameters": {},
    }
    init_file = tmp_path / "inits.json"
    init_file.write_text(json.dumps(init_data))

    inputs = Inputs(init_opt="y")
    inputs.comp_params(init_file, {})

    assert inputs.info_dict["phot_comp_star"] == {"ra": "", "dec": "", "x": "493", "y": "202"}


def test_prereduced_uses_aavso_comp_star_metadata_without_prompt(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#COMP_STAR-XC={\"ra\": null, \"dec\": null, \"x\": \"493\", \"y\": \"202\"}\n"
        "#DATE,DIFF,ERR,DETREND_1\n"
        "2461102.76092732,0.979108,0.0386426,1.3811172\n"
    )

    inputs = Inputs(init_opt="y")
    inputs.info_dict.update({
        "save": str(tmp_path),
        "aavso_num": "RTZ",
        "second_obs": "",
        "date": "2020-01-01",
        "lat": "+0.0",
        "long": "+0.0",
        "elev": 1.0,
        "camera": "CCD",
        "pixel_bin": "1x1",
        "notes": "na",
        "aavso_comp": "y",
        "prered_file": str(pre_reduced_file),
        "exposure": 60.0,
        "file_units": "flux",
        "file_time": "BJD_TDB",
        "phot_comp_star": None,
    })

    info_dict, _ = inputs.prereduced("HAT-P-32 b")

    assert info_dict["phot_comp_star"] == {"ra": "", "dec": "", "x": "493", "y": "202"}


def test_prereduced_uses_aavso_observatory_metadata_without_prompt(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#OBSLAT=+32.41638889\n"
        "#OBSLON=-110.73444444\n"
        "#OBSELEV=2616\n"
        "#DATE,DIFF,ERR,DETREND_1\n"
        "2461102.76092732,0.979108,0.0386426,1.3811172\n"
    )

    inputs = Inputs(init_opt="y")
    inputs.info_dict.update({
        "save": str(tmp_path),
        "aavso_num": "RTZ",
        "second_obs": "",
        "date": "2020-01-01",
        "lat": "",
        "long": "",
        "elev": "",
        "camera": "CCD",
        "pixel_bin": "1x1",
        "notes": "na",
        "aavso_comp": "y",
        "prered_file": str(pre_reduced_file),
        "exposure": 60.0,
        "file_units": "flux",
        "file_time": "BJD_TDB",
        "phot_comp_star": None,
    })

    info_dict, _ = inputs.prereduced("HAT-P-32 b")

    assert info_dict["lat"] == 32.41638889
    assert info_dict["long"] == -110.73444444
    assert info_dict["elev"] == 2616.0


def test_prereduced_uses_aavso_obsdate_metadata_without_prompt(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#OBSDATE=2026-03-08\n"
        "#DATE,DIFF,ERR,DETREND_1\n"
        "2461102.76092732,0.979108,0.0386426,1.3811172\n"
    )

    inputs = Inputs(init_opt="y")
    inputs.info_dict.update({
        "save": str(tmp_path),
        "aavso_num": "RTZ",
        "second_obs": "",
        "date": "",
        "lat": "+0.0",
        "long": "+0.0",
        "elev": 1.0,
        "camera": "CCD",
        "pixel_bin": "1x1",
        "notes": "na",
        "aavso_comp": "y",
        "prered_file": str(pre_reduced_file),
        "exposure": 60.0,
        "file_units": "flux",
        "file_time": "BJD_TDB",
        "phot_comp_star": None,
    })

    info_dict, _ = inputs.prereduced("HAT-P-32 b")

    assert info_dict["date"] == "2026-03-08"


def test_prereduced_uses_aavso_filter_and_observing_metadata_without_prompt(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#OBSCODE=\n"
        "#SECONDARY_OBSCODES=\n"
        "#OBSNAME=Backyard Dome\n"
        "#OBSDATE=20260303\n"
        "#OBSTYPE=CCD\n"
        "#BINNING=1x1\n"
        "#EXPOSURE_TIME=30.0\n"
        "#OBSLAT=35.554298\n"
        "#OBSLON=-105.870197\n"
        "#OBSELEV=2194.0\n"
        "#GAIADIST=512.4\n"
        "#GAIAPMRA=13.25\n"
        "#GAIAPMDEC=-7.5\n"
        "#NOTES=na\n"
        "#DATE_TYPE=BJD_TDB\n"
        "#MEASUREMENT_TYPE=Rnflux\n"
        "#EXOPLANET_NAME=TOI-1259 A b\n"
        "#FILTER=CBB\n"
        "#FILTER-XC={\"name\": \"CBB\", \"desc\": \"Astrodon ExoPlanet-BB\", \"fwhm\": [{\"value\": \"500.0\", \"units\": \"nm\"}, {\"value\": \"1000.0\", \"units\": \"nm\"}]}\n"
        "#DATE,DIFF,ERR,DETREND_1\n"
        "2461102.76092732,0.979108,0.0386426,1.3811172\n"
    )

    inputs = Inputs(init_opt="y")
    inputs.info_dict.update({
        "save": str(tmp_path),
        "aavso_num": None,
        "second_obs": None,
        "date": "",
        "lat": "",
        "long": "",
        "elev": "",
        "camera": None,
        "pixel_bin": None,
        "filter": None,
        "notes": None,
        "aavso_comp": "y",
        "prered_file": str(pre_reduced_file),
        "exposure": None,
        "file_units": None,
        "file_time": None,
        "phot_comp_star": None,
        "wl_min": None,
        "wl_max": None,
    })

    info_dict, planet = inputs.prereduced(None)

    assert planet == "TOI-1259 A b"
    assert info_dict["aavso_num"] == ""
    assert info_dict["second_obs"] == ""
    assert info_dict["obs_name"] == "Backyard Dome"
    assert info_dict["date"] == "2026-03-03"
    assert info_dict["lat"] == 35.554298
    assert info_dict["long"] == -105.870197
    assert info_dict["elev"] == 2194.0
    assert info_dict["camera"] == "CCD"
    assert info_dict["pixel_bin"] == "1x1"
    assert info_dict["notes"] == "na"
    assert info_dict["file_time"] == "BJD_TDB"
    assert info_dict["file_units"] == "flux"
    assert info_dict["exposure"] == 30.0
    assert info_dict["dist"] == "512.4"
    assert info_dict["pm_ra"] == "13.25"
    assert info_dict["pm_dec"] == "-7.5"
    assert info_dict["filter"] == "CBB"
    assert info_dict["wl_min"] == "500.0"
    assert info_dict["wl_max"] == "1000.0"


def test_parse_aavso_prereduced_overrides_uses_known_filter_lookup_when_filter_xc_missing(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#FILTER=CBB\n"
        "#DATE,DIFF,ERR\n"
        "2461102.76092732,0.979108,0.0386426\n"
    )

    overrides = parse_aavso_prereduced_overrides(pre_reduced_file)

    assert overrides["filter"] == "CBB"
    assert overrides["filter_desc"] == "CBB"
    assert overrides["wl_min"] == "500.0"
    assert overrides["wl_max"] == "1000.0"


def test_parse_aavso_prereduced_overrides_uses_astrodon_exo_alias_lookup(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#FILTER=Astrodon-Exo\n"
        "#DATE,DIFF,ERR\n"
        "2461102.76092732,0.979108,0.0386426\n"
    )

    overrides = parse_aavso_prereduced_overrides(pre_reduced_file)

    assert overrides["filter"] == "Astrodon-Exo"
    assert overrides["filter_desc"] == "CBB"
    assert overrides["wl_min"] == "500.0"
    assert overrides["wl_max"] == "1000.0"


def test_lookup_aavso_filter_metadata_uses_c_alias_for_cv_filter() -> None:
    filter_metadata = inputs_module.lookup_aavso_filter_metadata("C")

    assert filter_metadata["name"] == "CV"
    assert filter_metadata["desc"] == "CV"
    assert filter_metadata["fwhm"] == ("350.0", "1000.0")


def test_lookup_aavso_filter_metadata_interprets_cv_as_clearv() -> None:
    filter_metadata = inputs_module.lookup_aavso_filter_metadata("CV")

    assert filter_metadata["name"] == "CV"
    assert filter_metadata["desc"] == "CV"
    assert filter_metadata["fwhm"] == ("350.0", "1000.0")


def test_lookup_aavso_filter_metadata_uses_luminosity_aliases_for_clearv_filter() -> None:
    for alias in ("lum", "Lum", "Luminosity", "luminosity"):
        filter_metadata = inputs_module.lookup_aavso_filter_metadata(alias)

        assert filter_metadata["name"] == "CV"
        assert filter_metadata["desc"] == "CV"
        assert filter_metadata["fwhm"] == ("350.0", "1000.0")


def test_parse_aavso_prereduced_overrides_uses_osc_split_filter_alias_lookup(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#FILTER=G2\n"
        "#DATE,DIFF,ERR\n"
        "2461102.76092732,0.979108,0.0386426\n"
    )

    overrides = parse_aavso_prereduced_overrides(pre_reduced_file)

    assert overrides["filter"] == "G2"
    assert overrides["filter_desc"] == "Photographic G"
    assert overrides["wl_min"] == "502.8"
    assert overrides["wl_max"] == "586.8"


def test_parse_aavso_prereduced_overrides_uses_c_alias_for_cv_filter_lookup(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#FILTER=C\n"
        "#DATE,DIFF,ERR\n"
        "2461102.76092732,0.979108,0.0386426\n"
    )

    overrides = parse_aavso_prereduced_overrides(pre_reduced_file)

    assert overrides["filter"] == "C"
    assert overrides["filter_desc"] == "CV"
    assert overrides["wl_min"] == "350.0"
    assert overrides["wl_max"] == "1000.0"


def test_parse_aavso_prereduced_overrides_uses_luminosity_alias_for_clearv_lookup(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#FILTER=Luminosity\n"
        "#DATE,DIFF,ERR\n"
        "2461102.76092732,0.979108,0.0386426\n"
    )

    overrides = parse_aavso_prereduced_overrides(pre_reduced_file)

    assert overrides["filter"] == "Luminosity"
    assert overrides["filter_desc"] == "CV"
    assert overrides["wl_min"] == "350.0"
    assert overrides["wl_max"] == "1000.0"


def test_parse_aavso_prereduced_overrides_marks_airmass_as_already_corrected(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#DETREND_PARAMETERS=AIRMASS, AIRMASS CORRECTION FUNCTION\n"
        "#DATE,DIFF,ERR,DETREND_1,DETREND_2\n"
        "2461102.76092732,0.979108,0.0386426,1.3811172,0.998\n"
    )

    overrides = parse_aavso_prereduced_overrides(pre_reduced_file)

    assert overrides["airmass_already_corrected"] is True


def test_exotic_report_still_needs_the_airmass_fit(tmp_path):
    """EXOTIC's own DIFF column is the flux before the airmass correction."""
    pre_reduced_file = tmp_path / "AAVSO_Test-1b.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#SOFTWARE=EXOTIC v4.3.2\n"
        "#DETREND_PARAMETERS=AIRMASS, AIRMASS CORRECTION FUNCTION\n"
        "#DATE,DIFF,ERR,DETREND_1,DETREND_2\n"
        "2461102.76092732,0.979108,0.0386426,1.3811172,0.998\n"
    )

    assert parse_aavso_prereduced_overrides(pre_reduced_file)["airmass_already_corrected"] is False


def test_prereduced_prefers_aavso_obsdate_metadata_over_init_date(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#OBSDATE=2026-03-08\n"
        "#DATE,DIFF,ERR,DETREND_1\n"
        "2461102.76092732,0.979108,0.0386426,1.3811172\n"
    )

    inputs = Inputs(init_opt="y")
    inputs.info_dict.update({
        "save": str(tmp_path),
        "aavso_num": "RTZ",
        "second_obs": "",
        "date": "1999-01-01",
        "lat": "+0.0",
        "long": "+0.0",
        "elev": 1.0,
        "camera": "CCD",
        "pixel_bin": "1x1",
        "notes": "na",
        "aavso_comp": "y",
        "prered_file": str(pre_reduced_file),
        "exposure": 60.0,
        "file_units": "flux",
        "file_time": "BJD_TDB",
        "phot_comp_star": None,
    })

    info_dict, _ = inputs.prereduced("HAT-P-32 b")

    assert info_dict["date"] == "2026-03-08"


def test_prereduced_derives_obsdate_from_first_data_row_without_prompt(tmp_path):
    pre_reduced_file = tmp_path / "prereduced.txt"
    pre_reduced_file.write_text(
        "time,flux,uncertainty\n"
        "2458849.5,0.979108,0.0386426\n"
    )

    inputs = Inputs(init_opt="y")
    inputs.info_dict.update({
        "save": str(tmp_path),
        "aavso_num": "RTZ",
        "second_obs": "",
        "date": "",
        "lat": "+0.0",
        "long": "+0.0",
        "elev": 1.0,
        "camera": "CCD",
        "pixel_bin": "1x1",
        "notes": "na",
        "aavso_comp": "y",
        "prered_file": str(pre_reduced_file),
        "exposure": 60.0,
        "file_units": "flux",
        "file_time": "JD_UTC",
        "phot_comp_star": None,
    })

    info_dict, _ = inputs.prereduced("HAT-P-32 b")

    assert info_dict["date"] == "2020-01-01"


def test_prereduced_leaves_phot_comp_star_blank_when_missing_from_aavso_metadata(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#DATE,DIFF,ERR,DETREND_1\n"
        "2461102.76092732,0.979108,0.0386426,1.3811172\n"
    )

    inputs = Inputs(init_opt="y")
    inputs.info_dict.update({
        "save": str(tmp_path),
        "aavso_num": "RTZ",
        "second_obs": "",
        "date": "2020-01-01",
        "lat": "+0.0",
        "long": "+0.0",
        "elev": 1.0,
        "camera": "CCD",
        "pixel_bin": "1x1",
        "notes": "na",
        "aavso_comp": "y",
        "prered_file": str(pre_reduced_file),
        "exposure": 60.0,
        "file_units": "flux",
        "file_time": "BJD_TDB",
        "phot_comp_star": None,
    })

    info_dict, _ = inputs.prereduced("HAT-P-32 b")

    assert info_dict["phot_comp_star"] == {"ra": "", "dec": "", "x": "", "y": ""}


def test_prereduced_carries_aavso_airmass_corrected_flag(tmp_path):
    pre_reduced_file = tmp_path / "aavso_prereduced.txt"
    pre_reduced_file.write_text(
        "#TYPE=EXOPLANET\n"
        "#DETREND_PARAMETERS=AIRMASS, AIRMASS CORRECTION FUNCTION\n"
        "#DATE,DIFF,ERR,DETREND_1,DETREND_2\n"
        "2461102.76092732,0.979108,0.0386426,1.3811172,0.998\n"
    )

    inputs = Inputs(init_opt="y")
    inputs.info_dict.update({
        "save": str(tmp_path),
        "aavso_num": "RTZ",
        "second_obs": "",
        "date": "2020-01-01",
        "lat": "+0.0",
        "long": "+0.0",
        "elev": 1.0,
        "camera": "CCD",
        "pixel_bin": "1x1",
        "notes": "na",
        "aavso_comp": "y",
        "prered_file": str(pre_reduced_file),
        "exposure": 60.0,
        "file_units": "flux",
        "file_time": "BJD_TDB",
        "phot_comp_star": None,
    })

    info_dict, _ = inputs.prereduced("HAT-P-32 b")

    assert info_dict["airmass_already_corrected"] is True
