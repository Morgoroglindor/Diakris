"""Shared test set-up: the project folder on sys.path, Qt without a screen, and a throw-away APPDATA so the tests never
read or write the real saved style / log of the user."""
import os
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
os.environ['APPDATA'] = tempfile.mkdtemp(prefix='lcv_test_appdata_')
os.environ['LCV_SETTINGS_FILE'] = os.path.join(os.environ['APPDATA'], 'settings.ini')   # not the registry

import numpy as np
import pytest


def gauss(t, rt, sigma, h):
    return h * np.exp(-0.5 * ((t - rt) / sigma) ** 2)


@pytest.fixture(scope='session')
def qapp():
    from PyQt6 import QtWidgets
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def write_matrix_csv(path, t, wl, A):
    """time x wavelength matrix as the ASCII reader expects it: header row = 'time', wavelengths."""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write('time,' + ','.join(f'{w:g}' for w in wl) + '\n')
        for ti, row in zip(t, A):
            fh.write(f'{ti:.5f},' + ','.join(f'{v:.5f}' for v in row) + '\n')
    return path


@pytest.fixture
def pda_csv(tmp_path):
    """A synthetic PDA run: two peaks (3.0 and 6.0 min) with different UV spectra, plus a little noise."""
    rng = np.random.default_rng(0)
    t = np.linspace(0, 10, 1201)
    wl = np.arange(200.0, 402.0, 2.0)
    s1 = gauss(wl, 254, 30, 1.0) + 0.2                      # spectrum of compound 1
    s2 = gauss(wl, 320, 25, 1.0) + 0.2
    A = (np.outer(gauss(t, 3.0, 0.05, 100), s1) + np.outer(gauss(t, 6.0, 0.06, 60), s2)
         + rng.normal(0, 0.05, (len(t), len(wl))))
    return write_matrix_csv(str(tmp_path / 'run1.csv'), t, wl, A)
