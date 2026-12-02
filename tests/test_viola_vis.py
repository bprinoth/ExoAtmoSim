import numpy as np
from exoatmosim.config import Config
from exoatmosim.instruments import load_instrument_orders, instrument_wavelength_bounds_um
from exoatmosim.observing.viola_native import electron_budget, viola_detector_defaults, THROUGHPUT
from exoatmosim.nasa import parameters_from_row


def test_vis_grid():
    wave, = load_instrument_orders('VIOLA_VIS')
    assert wave[0] == 650.
    assert wave[-1] == 780.
    assert np.all(np.diff(wave) > 0)
    np.testing.assert_allclose(np.diff(np.log(wave)), 1/300000, rtol=2e-5)
    cfg = Config.from_mapping({'instrument': 'VIOLA_VIS'})
    np.testing.assert_allclose(instrument_wavelength_bounds_um(cfg, 'config'), (0.645, 0.785))


def test_vis_detector_defaults():
    assert viola_detector_defaults('VIOLA_VIS') == (0.4, 3., False)
    for band in ('J', 'H', 'K'):
        assert viola_detector_defaults('VIOLA_'+band) == (float(np.prod(THROUGHPUT)), 20., True)
    cfg = Config.from_mapping({'instrument': 'VIOLA_VIS'})
    signal, variance, terms = electron_budget(np.array([760.]), np.array([1e-12]),
                                              np.zeros(1), cfg, exposure_s=100.)
    assert terms['tau_optics'] == 0.4
    np.testing.assert_allclose(variance-signal-terms['thermal_e']-terms['dark_e'], 36.)


def test_archive_i_magnitude():
    assert parameters_from_row({'sy_imag': 10.2})['Imag'] == 10.2
