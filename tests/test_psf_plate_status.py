"""Tests for suspicious PSF warnings in PlateStatus."""

import csv
from exotic.plate_status import PlateStatus


def test_target_and_comparison_warnings():
    messages = []

    def logfunc(message, warn=False):
        messages.append(message)

    status = PlateStatus(logfunc)
    status.setCurrentFilename("image001.fits")

    status.unreliablePSFFitWarning(
        0, 150.3, 150.3, ["Sigma near lower bound"]
    )
    status.unreliablePSFFitWarning(
        1, 200.0, 200.0, ["Sigma near upper bound"]
    )

    record = status.statusByFilename["image001.fits"]

    assert record["unreliable_psf_target"] is True
    assert record["unreliable_psf_comp1"] is True
    warnings = [m for m in messages if "looks unreliable" in m]
    assert len(warnings) == 2
    assert "Target star" in warnings[0]
    assert "Comparison star #1" in warnings[1]


def test_psf_warning_is_not_duplicated():
    messages = []

    def logfunc(message, warn=False):
        messages.append(message)

    status = PlateStatus(logfunc)
    status.setCurrentFilename("image001.fits")

    for _ in range(2):
        status.unreliablePSFFitWarning(
            0, 150.3, 150.3, ["Sigma near lower bound"]
        )

    assert sum("looks unreliable" in m for m in messages) == 1


def test_psf_warnings_are_counted_across_frames():
    """One message per star, then a count; the CSV keeps the per-frame flags."""
    messages = []
    status = PlateStatus(lambda message, warn=False: messages.append(message))

    for frame in range(3):
        status.setCurrentFilename(f"image{frame:03d}.fits")
        status.unreliablePSFFitWarning(1, 200.0, 200.0, ["Sigma near upper bound"])
    status.logAggregatedWarningSummary()

    assert sum("looks unreliable" in m for m in messages) == 1
    assert messages[-1] == ">-- Comparison star #1: an unreliable PSF fit in 3 frame(s)."


def test_psf_warning_in_csv(tmp_path):
    status = PlateStatus(lambda message, warn=False: None)
    status.initializeFilenames(["image001.fits"])
    status.setCurrentFilename("image001.fits")

    status.unreliablePSFFitWarning(
        0, 150.3, 150.3, ["Sigma near lower bound"]
    )

    output = tmp_path / "plate_status.csv"
    status.writePlateStatus(str(output))

    with output.open(newline="") as file:
        header = file.readline().removeprefix("# ")
        reader = csv.DictReader(
            [header, *file.readlines()]
        )
        rows = list(reader)

    assert len(rows) == 1
    assert rows[0]["unreliable_psf_target"] == "True"
