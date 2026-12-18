import csv
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np

SCRIPT = Path(__file__).resolve().parents[1] / 'simple_fixed_period_jitter.py'
spec = importlib.util.spec_from_file_location('fixed_jitter', SCRIPT)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


class FixedPeriodTests(unittest.TestCase):
    def test_initialization_and_grid(self):
        t = np.arange(0, .2, .0001)
        x = 1 - np.cos(2*np.pi*t/.01)
        period, _, _ = mod.estimate_initial_period(t, x, .001, .19, 60, 400)
        valleys, _ = mod.find_initial_valleys(t, x, .001, period)
        self.assertEqual(len(valleys), 3)
        self.assertAlmostEqual(period, .01, delta=.0002)
        anchor = t[valleys[0]]
        grid = mod.make_fixed_bins(.001, .19, anchor, .01)
        self.assertAlmostEqual(grid[0][1], .001)
        self.assertAlmostEqual(grid[-1][2], .19)
        self.assertTrue(all(abs((b[3]-anchor)/.01 - round((b[3]-anchor)/.01)) < 1e-10 for b in grid))

    def test_missing_valleys(self):
        t = np.arange(0, .04, .0001)
        valleys, _ = mod.find_initial_valleys(t, np.ones(len(t)), 0, .01)
        self.assertEqual(valleys, [])

    def test_half_period_requires_acf_and_consistent_valleys(self):
        t = np.arange(0, .1, .001)
        x = np.zeros_like(t)
        with patch.object(mod, 'find_initial_valleys', return_value=([1, 9, 17], [])):
            period, value, reason = mod.select_half_period(t, x, 0, .016, [(.008, .6), (.016, .8)])
            self.assertEqual((period, value, reason), (.008, .6, 'HALF_ACF_AND_VALLEYS'))
            period, value, reason = mod.select_half_period(t, x, 0, .016, [(.016, .8)])
            self.assertEqual((period, value, reason), (.016, None, 'NO_HALF_ACF_PEAK_VALLEYS_CONSISTENT'))
        with patch.object(mod, 'find_initial_valleys', return_value=([1, 6, 17], [])):
            period, value, reason = mod.select_half_period(t, x, 0, .016, [(.008, .6), (.016, .8)])
            self.assertEqual((period, value, reason), (.016, None, 'HALF_VALLEYS_NOT_CONSISTENT'))

    def test_alternating_pulses_choose_observed_short_period(self):
        t = np.arange(0, .3, .0001)
        x = (1 - np.cos(2*np.pi*t/.008)) * (1 + .8*np.cos(np.pi*t/.008))
        long_period, candidates, _ = mod.estimate_initial_period(t, x, .001, .25, 60, 400)
        selected, _, reason = mod.select_half_period(t, x, .001, long_period, candidates)
        valleys, _ = mod.find_initial_valleys(t, x, .001, selected)
        self.assertAlmostEqual(long_period, .016)
        self.assertAlmostEqual(selected, .008)
        self.assertEqual(reason, 'HALF_ACF_AND_VALLEYS')
        np.testing.assert_allclose(t[valleys], [.008, .016, .024])

    def test_candidates_and_boundaries(self):
        t = np.arange(0, .05, .0001)
        x = 1 + np.cos(2*np.pi*(t-.0098)/.01) + .3*np.cos(4*np.pi*(t-.0098)/.01)
        peaks = mod.peak_candidates(t, x, .01)
        self.assertTrue(any(abs(t[peaks]-.0098) < .0002))
        bins = mod.make_fixed_bins(.005, .035, .01, .01)
        counts = [sum((t[peaks] >= b[1]) & (t[peaks] < b[2])) for b in bins]
        self.assertEqual(sum(counts), sum((t[peaks] >= .005) & (t[peaks] < .035)))
        t2 = np.arange(11, dtype=float)
        peaks2 = mod.peak_candidates(t2, np.array([0, 2, 0, 1, 0, 0, 0, 2, 0, 0, 0], dtype=float), 10)
        self.assertEqual([sum((peaks2 >= a) & (peaks2 < b)) for a,b in [(0,5),(5,6),(6,10)]], [2,0,1])

    def test_crossings_and_missing(self):
        t = np.arange(6, dtype=float)
        x = np.array([10, 2, .2, 1, .1, 0])
        value, count = mod.find_downcross(t, x, 0, 6, .03)
        self.assertEqual(count, 2)
        self.assertTrue(3 < value < 4)
        value, count = mod.find_downcross(t, np.array([10, 5, 2, 3, 4, 5]), 0, 6, .05)
        self.assertIsNone(value); self.assertEqual(count, 0)

    def test_crossing_after_boundary_and_empty_bin(self):
        # Main peaks at 0.9 and 3.1; no Main in either intervening bin.
        t = np.arange(0, 4.1, .1)
        x = np.interp(t, [0, .9, 1.0, 2.0, 2.5, 2.6, 3.1, 4.0],
                      [0, 10, 9, 6, 1, 0, 10, 5])
        options = SimpleNamespace(dt=.1, start=0, end=4, fmin=60, fmax=400)
        with tempfile.TemporaryDirectory() as tmp, \
             patch.object(mod, 'read_samples', return_value=(t, x, 1)), \
             patch.object(mod, 'estimate_initial_period', return_value=(1, [], 1)), \
             patch.object(mod, 'find_initial_valleys', return_value=([0, 10, 20], [])), \
             patch.object(mod, 'peak_candidates', return_value=np.array([9, 31])):
            result = mod.analyze_case({'case_id': 'test', 'flow_path': 'unused'}, options, Path(tmp))
        first, final = result['events']
        self.assertEqual(first['branch_end_s'], t[31])
        self.assertGreater(first['event_3pct_s'], 2)
        self.assertGreater(first['event_5pct_s'], 2)
        self.assertEqual(first['branch_end_reason'], 'next_main')
        self.assertEqual(final['branch_end_reason'], 'window_end')
        self.assertEqual(final['branch_end_s'], 4)
        self.assertIsNone(final['event_3pct_s'])

    def test_first_zero_and_no_zero_branch_minimum(self):
        t = np.arange(7, dtype=float)
        # Later crossings after zero must not be considered.
        value, count = mod.find_downcross(t, np.array([10, 1, 0, 1, .1, 1, 2]), 0, 7, .05)
        self.assertEqual(count, 1)
        self.assertAlmostEqual(value, 1.5)
        # Without zero, use the last descent before the observed minimum.
        value, count = mod.find_downcross(t, np.array([10, .4, 1, .2, 1, 2, 3]), 0, 7, .05)
        self.assertEqual(count, 2)
        self.assertAlmostEqual(value, 2.625)

    def test_metrics_include_missing_event_gap(self):
        times = [0, 1, 2, 4, 5, 6, 7]
        m, periods = mod.period_metrics(times)
        np.testing.assert_array_equal(periods, [1, 1, 2, 1, 1, 1])
        self.assertEqual((m['intervals'], m['jitter_terms'], m['rap_terms'], m['ppq5_terms']), (6, 5, 4, 2))
        self.assertAlmostEqual(m['jitter_pct'], 100*.4/(7/6))
        self.assertIsNone(mod.period_metrics([0, 1])[0]['jitter_pct'])

    def test_batch_failure_isolated(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp); t = np.arange(2001)*.0001
            np.savetxt(d/'flow.dat', np.c_[np.arange(len(t)), 1-np.cos(2*np.pi*t/.01)], header='step airflow[m^3/s]')
            manifest = d/'cases.csv'
            manifest.write_text(f'case_id,flow_path\ngood,{d}/flow.dat\nbad,{d}/missing.dat\n')
            proc = subprocess.run([sys.executable, str(SCRIPT), '--manifest', str(manifest), '--out-dir', str(d/'out'), '--start', '.01', '--end', '.19', '--dt', '.0001'], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with (d/'out'/'summary.csv').open() as f: rows = list(csv.DictReader(f))
            self.assertEqual([r['status'] for r in rows], ['OK', 'OK', 'FAILED', 'FAILED'])
            self.assertTrue((d/'out'/'figures'/'good.png').is_file())

    def test_configurable_thresholds_and_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp); t = np.arange(2001)*.0001
            flow = d/'flow.dat'
            np.savetxt(flow, np.c_[np.arange(len(t)), 1-np.cos(2*np.pi*t/.01)], header='step airflow[m^3/s]')
            args = [sys.executable, str(SCRIPT), '--case', f'good:{flow}', '--out-dir', str(d/'out'),
                    '--start', '.01', '--end', '.19', '--dt', '.0001']
            proc = subprocess.run(args + ['--thresholds', '3', '5', '10', '2.5'], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with (d/'out'/'summary.csv').open() as f: rows = list(csv.DictReader(f))
            self.assertEqual([float(r['threshold_pct']) for r in rows], [3, 5, 10, 2.5])
            with (d/'out'/'events.csv').open() as f: events = list(csv.DictReader(f))
            e = next(row for row in events if row['event_10pct_s'] and row['event_5pct_s'])
            self.assertLess(float(e['event_10pct_s']), float(e['event_5pct_s']))
            self.assertIn('event_2p5pct_s', e)
            self.assertEqual(sum(bool(row['event_10pct_s']) for row in events), int(rows[2]['events']))
            for invalid in (['0'], ['100'], ['nan'], ['3', '3']):
                bad = subprocess.run(args + ['--thresholds'] + invalid, capture_output=True, text=True)
                self.assertNotEqual(bad.returncode, 0)


if __name__ == '__main__':
    unittest.main()
