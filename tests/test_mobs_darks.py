"""MicroObservatory checkout darks can come from another telescope (#1368)."""

import numpy as np
import pytest
from astropy.io import fits

from exotic.inputs import Inputs


def frame(path, telescope, value=300, *, compressed=False):
    header = fits.Header({"EXPTIME": 60})
    if telescope is not None:
        header["TELESCOP"] = telescope
    data = np.full((8, 8), value, dtype=np.int16)
    if compressed:
        fits.HDUList([fits.PrimaryHDU(), fits.CompImageHDU(data=data, header=header)]).writeto(path)
    else:
        fits.writeto(path, data, header)
    return str(path)


def select(tmp_path, telescope="Cecilia", *, compressed=False):
    suffix = ".fits.fz" if compressed else ".fits.gz"
    light = frame(tmp_path / ("light" + suffix), telescope, compressed=compressed)
    options = Inputs(init_opt="y")
    options.params = {"images": lambda _: [light], "save": lambda _: str(tmp_path)}
    options.info_dict["darks"] = str(tmp_path / "darks")
    return options.complete_red("WASP-12 b")[0]


def test_mixed_checkout_filters_by_header_before_brightness(tmp_path, capsys):
    folder = tmp_path / "darks"
    folder.mkdir()
    # Deliberately misleading names. Both frames pass the median-brightness filter.
    frame(folder / "Dark-C.fits.gz", "Ben", 265)
    good = frame(folder / "Dark-B.fits.gz", " cEcIlIa ", 330)
    info = select(tmp_path)
    assert info["darks"] == [good]
    warning = capsys.readouterr().out.lower()
    assert "ben" in warning and "cecilia" in warning


def test_all_mismatched_continues_without_a_dark(tmp_path, capsys):
    folder = tmp_path / "darks"
    folder.mkdir()
    frame(folder / "one.fits", "Ben")
    frame(folder / "two.fits", "Ed")
    assert not select(tmp_path)["darks"]
    assert "without dark" in capsys.readouterr().out.lower()
    assert len(list(folder.iterdir())) == 2


def test_other_mobs_telescope_and_compressed_extension(tmp_path):
    folder = tmp_path / "darks"
    folder.mkdir()
    frame(folder / "one.fits.fz", "Cecilia", compressed=True)
    good = frame(folder / "two.fits.fz", "Donald", compressed=True)
    assert select(tmp_path, "Donald", compressed=True)["darks"] == [good]


@pytest.mark.parametrize("telescope", [None, "My Observatory"])
def test_unidentified_or_non_mobs_science_preserves_user_selection(tmp_path, telescope):
    folder = tmp_path / "darks"
    folder.mkdir()
    files = [frame(folder / "one.fits", "Another label"), frame(folder / "two.fits", None)]
    assert sorted(select(tmp_path, telescope)["darks"]) == sorted(files)


def test_unidentified_dark_cannot_contaminate_matched_mobs_data(tmp_path):
    folder = tmp_path / "darks"
    folder.mkdir()
    good = frame(folder / "one.fits", "Cecilia")
    frame(folder / "unknown.fits", None)
    assert select(tmp_path)["darks"] == [good]


def test_tile_compressed_light_and_dark_may_identify_telescope_in_primary(tmp_path):
    def compressed(path, telescope):
        primary = fits.PrimaryHDU(header=fits.Header({"TELESCOP": telescope}))
        image = fits.CompImageHDU(data=np.ones((4, 4)))
        fits.HDUList([primary, image]).writeto(path)
        return str(path)

    light = compressed(tmp_path / "light.fits.fz", "Cecilia")
    folder = tmp_path / "darks"
    folder.mkdir()
    good = compressed(folder / "one.fits.fz", "Cecilia")
    compressed(folder / "two.fits.fz", "Ed")
    options = Inputs(init_opt="y")
    options.params = {"images": lambda _: [light], "save": lambda _: str(tmp_path)}
    options.info_dict["darks"] = str(folder)
    assert options.complete_red("WASP-12 b")[0]["darks"] == [good]


@pytest.mark.parametrize("cached_scope", ["Ben", None])
def test_rejected_cached_master_falls_back_to_matching_raw_files(tmp_path, cached_scope, capsys):
    folder = tmp_path / "darks"
    folder.mkdir()
    frame(tmp_path / "MasterDark.fits", cached_scope)
    good = frame(folder / "correct.fits", "Cecilia")
    frame(folder / "wrong.fits", "Ed")
    info = select(tmp_path)
    assert info["darks"] == [good]
    assert info["bad_pixel_dark_source"] == [good]
    assert "without dark" not in capsys.readouterr().out.lower()


def test_rebuilt_master_retains_identity_and_mask_uses_only_matching_raw_frames(tmp_path):
    from exotic.exotic import process_dark_frames
    from exotic.api.bad_pixels import prepare_reference

    folder = tmp_path / "darks"
    folder.mkdir()
    good = frame(folder / "one.fits", "Cecilia", 330)
    frame(folder / "wrong.fits", "Ben", 265)
    process_dark_frames([good], science_dir=tmp_path)
    master = tmp_path / "MasterDark.fits"
    assert fits.getheader(master)["TELESCOP"] == "Cecilia"
    info = select(tmp_path)
    assert info["darks"] == [str(master)]
    assert info["bad_pixel_dark_source"] == [good]
    reference = prepare_reference(info, (8, 8), dark_files=info["darks"])
    assert reference["summary"]["dark_groups"][0]["frame_count"] == 1


def test_rejected_darks_do_not_build_a_detector_mask(tmp_path):
    from exotic.api.bad_pixels import prepare_reference

    folder = tmp_path / "darks"
    folder.mkdir()
    frame(folder / "wrong.fits", "Ed")
    info = select(tmp_path)
    info["detect_low_pixels_before_photometry"] = False
    assert prepare_reference(info, (8, 8), dark_files=info["darks"]) is None


def test_valid_cached_master_does_not_prompt_for_empty_raw_folder(tmp_path, monkeypatch):
    monkeypatch.setattr("exotic.inputs.user_input", lambda *a, **k: pytest.fail("unexpected prompt"))
    (tmp_path / "darks").mkdir()
    master = frame(tmp_path / "MasterDark.fits", "Cecilia")
    info = select(tmp_path)
    assert info["darks"] == [master]
    assert not info["bad_pixel_dark_source"]
