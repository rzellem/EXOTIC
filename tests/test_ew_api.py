"""Regression tests for exotic/api/ew.py string representation.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import math
import sys
import unittest

from exotic.api import ew
from exotic.api.ew import ExoplanetWatchObservation


def _observation(parameters):
    return {
        "files": {"file_lc_png": "./a.png", "file_po_png": "./b.png",
                  "file_data_json": "./c.json"},
        "filter": "V",
        "obscode": "TEST",
        "identifier": "1",
        "secondary_obscodes": [],
        "errors": {"Tc": "0.001"},
        "parameters": parameters,
    }


class TestObservationRepr(unittest.TestCase):

    def test_str_and_repr_use_translated_tmid(self):
        obs = ExoplanetWatchObservation(
            "WASP-33 b", _observation({"Tc": "2460000.5", "Rp/R*": "0.11"}))
        self.assertIn("tmid", obs.parameters)
        self.assertNotIn("Tc", obs.parameters)
        self.assertEqual(str(obs), "WASP-33 b light curve @ 2460000.5000")
        self.assertEqual(repr(obs), "WASP-33 b light curve @ 2460000.5000")

    def test_missing_mid_transit_time_does_not_raise(self):
        obs = ExoplanetWatchObservation(
            "WASP-33 b", _observation({"Rp/R*": "0.11"}))
        self.assertTrue(math.isnan(obs._mid_transit_time()))
        self.assertEqual(str(obs), "WASP-33 b light curve @ nan")

    def test_parameters_are_preserved(self):
        obs = ExoplanetWatchObservation(
            "WASP-33 b", _observation({"Tc": "2460000.5", "Rp/R*": "0.11"}))
        self.assertEqual(obs.parameters["tmid"], 2460000.5)
        self.assertEqual(obs.parameters["rprs"], 0.11)
        self.assertEqual(obs.filter, "V")


if __name__ == "__main__":
    unittest.main()
