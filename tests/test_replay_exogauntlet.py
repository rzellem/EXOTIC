import json

import pytest

from exotic.exotic import gaussian_inclination_prior
from exotic.inputs import Inputs
from exotic.output_files import aavso_result_entry
from scripts.replay_exogauntlet import read_observation


@pytest.mark.parametrize('source', ['export', 'inits', 'legacy'])
def test_saved_inclination_errors_round_trip(tmp_path, source):
    planet = {
        'Planet Name': 'HAT-P-36 b',
        'Orbital Inclination (deg)': 87.13,
        'Orbital Inclination (deg) (-) Uncertainty': -0.13,
        'Orbital Inclination (deg) (+) Uncertainty': 0.004,
    }
    inits = tmp_path / 'inits.json'
    if source in ('export', 'inits'):
        inits.write_text(json.dumps({'user_info': {}, 'optional_info': {}, 'planetary_parameters': planet}),
                         encoding='utf-8')
        loaded = Inputs(init_opt='y').comp_params(inits, {})
        assert loaded['incUncNeg'] == -0.13
        assert loaded['incUncPos'] == 0.004
    if source == 'export':
        entry = aavso_result_entry(loaded['inc'], loaded['incUnc'], units='degrees',
                                   uncertainty_lower=loaded['incUncNeg'], uncertainty_upper=loaded['incUncPos'])
        inits.unlink()
    else:
        entry = {'value': '87.13', 'uncertainty': '0.004'}

    export = tmp_path / 'AAVSO_HAT-P-36b_2026-03-03.txt'
    export.write_text(
        '#EXOPLANET_NAME=HAT-P-36 b\n#DATE_TYPE=BJD_TDB\n#DELIM=,\n'
        '#PRIORS=Period=1.327,a/R*=4.95,Rp/R*=0.125,inc=87.13+/-0.004,ecc=0,u0=0.2,u1=0.2,u2=0.1,u3=0\n'
        f'#PRIORS-XC={json.dumps({"inc": entry})}\n'
        '#RESULTS=Tc=2461103.0\n2461102.99,1.0,0.001,1.1\n2461103.01,0.99,0.001,1.2\n',
        encoding='utf-8',
    )
    observation = read_observation(tmp_path, export)
    prior = gaussian_inclination_prior(observation.planet)
    if source == 'legacy':
        assert prior == {'mean': 87.13, 'sigma': 0.004}
    else:
        assert prior == {'mean': 87.13, 'sigma_lower': 0.13, 'sigma_upper': 0.004}
        assert observation.inclination_source == ('EXOTIC inits' if source == 'inits' else 'AAVSO PRIORS')
