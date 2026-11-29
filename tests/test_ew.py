import io
import json
from unittest.mock import patch

import numpy as np

from exotic.api.ew import ExoplanetWatch


def test_load_target_and_download_photometry():
    base = 'https://epw.ipac.caltech.edu/results/'
    observation = {
        'identifier': '0008884', 'filter': {}, 'obscode': {'id': 'ETFA'},
        'secondary_obscodes': [], 'parameters': {'Tc': '2456822.878'}, 'errors': {},
        'files': {
            'file_data_json': './formats/tres-1_b/data_0008884_tres-1_b.json',
            'file_lc_png': './formats/tres-1_b/lc_0008884_tres-1_b.png',
            'file_po_png': './formats/tres-1_b/po_0008884_tres-1_b.png',
        },
    }
    target = {
        'name': 'TrES-1 b', 'host': 'TrES-1', 'identifier': 'tres-1_b',
        'priors': {}, 'timestamp': '', 'reduction_count': 1, 'observation_count': 1,
        'ephemeris': {'files': {'file_oc_png': './formats/tres-1_b/oc_tres-1_b.png'}},
        'observations': [observation],
    }
    rows = [
        ['BJD_TDB', 'RNFLUX', 'ERROR', 'AIRMASS', 'AIRMASS CORR'],
        ['2456822.801', '0.985', '0.016', '1.087', '0.999'],
        ['2456822.804', '0.979', '0.016', '1.080', '0.999'],
    ]
    resources = {
        base + 'datasets/exoplanet_watch_results.json': {'targets': [target]},
        base + 'datasets/tres-1_b/data_0008884_tres-1_b.json': rows,
    }

    def open_resource(url):
        return io.BytesIO(json.dumps(resources[url]).encode('utf-8'))

    with patch('exotic.api.ew.urlopen', side_effect=open_resource):
        catalog = ExoplanetWatch()
        assert catalog.target_list == ['TrES-1 b']
        assert catalog.alldata[0]['TrES-1 b']['identifier'] == 'tres-1_b'
        result = catalog.get('TrES-1 b')
        assert result.ephemeris['ephemeris_url'] == base + 'formats/tres-1_b/oc_tres-1_b.png'
        obs = result.observations[0]
        assert obs.lightcurve_url == base + 'formats/tres-1_b/lc_0008884_tres-1_b.png'
        assert obs.posterior_url == base + 'formats/tres-1_b/po_0008884_tres-1_b.png'
        np.testing.assert_array_equal(obs.get_data(), np.asarray(rows[1:], dtype=float).T)
