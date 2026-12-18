import csv
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import warnings
from types import SimpleNamespace

import numpy as np

SCRIPT = Path(__file__).resolve().parents[1] / 'analyze_direct_valley_jitter.py'
spec = importlib.util.spec_from_file_location('direct_valley', SCRIPT)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


class DirectValleyTests(unittest.TestCase):
    def test_explicit_50_percent_threshold_and_scale_invariance(self):
        values = np.array([10, 0, 10, 7, 10], dtype=float)
        time = np.arange(len(values)) * .001
        rows, _ = mod.detect_valleys(time, values, 0, .005, 30, thresholds=(50,))
        scaled, _ = mod.detect_valleys(time, values * 1e-6, 0, .005, 30, thresholds=(50,))
        self.assertEqual([v['time_s'] for v in rows if v['pass_50']], [.001])
        self.assertEqual([v['pass_50'] for v in rows], [v['pass_50'] for v in scaled])
        for v in rows:
            self.assertEqual(v['pass_50'], v['prominence'] >= .5 * v['local_amplitude'])

    def detect(self, values, start=0, end=1):
        flow = np.asarray(values, dtype=float)
        return mod.detect_valleys(np.arange(len(flow))*.001, flow, start, end, 30)[0]

    def test_deep_and_shallow_valleys(self):
        valleys = self.detect([10, 6, 0, 6, 10, 9, 8, 9, 10])
        self.assertEqual([v['time_s'] for v in valleys if v['pass_10']], [.002, .006])
        self.assertEqual([v['valley_flow'] for v in valleys], [0, 8])

    def test_bottom_ripples_are_not_multiple_events(self):
        valleys = self.detect([10, 8, 6, 4, 2, .1, .2, 0, .15, .1, 2, 4, 6, 8, 10])
        self.assertEqual(len(valleys), 3)
        self.assertEqual([v['time_s'] for v in valleys if v['pass_10']], [.007])

    def test_two_valleys_have_no_spacing_constraint(self):
        valleys = self.detect([10, 0, 10, -2, 10])
        self.assertEqual([v['time_s'] for v in valleys if v['pass_10']], [.001, .003])
        self.assertEqual(valleys[1]['valley_flow'], -2)

    def test_even_and_odd_plateaus(self):
        valleys = self.detect([10, 0, 0, 0, 0, 10, 8, 2, 2, 2, 8, 10])
        self.assertEqual([v['plateau_samples'] for v in valleys], [4, 3])
        self.assertAlmostEqual(valleys[0]['time_s'], .0025)
        self.assertAlmostEqual(valleys[1]['time_s'], .008)
        np.testing.assert_allclose([v['plateau_duration_ms'] for v in valleys], [3, 2])

    def test_changing_intervals_do_not_lose_valleys(self):
        positions = [10, 20, 31, 43, 56, 70, 85]
        knots, values = [0], [10]
        for i, point in enumerate(positions):
            knots.append(point); values.append(0)
            if i+1 < len(positions):
                knots.append((point+positions[i+1])/2); values.append(10)
        knots.append(100); values.append(10)
        flow = np.interp(np.arange(101), knots, values)
        valleys = self.detect(flow)
        np.testing.assert_allclose([v['time_s'] for v in valleys if v['pass_10']], np.array(positions)*.001)

    def test_empty_constant_and_one_event(self):
        for values in ([1]*20, list(range(20))):
            self.assertEqual(self.detect(values), [])
        for events in ([], [.001]):
            metrics, periods = mod.period_metrics(events)
            self.assertEqual(len(periods), 0)
            self.assertIsNone(metrics['jitter_pct'])
            self.assertIsNone(metrics['rap_pct'])
            self.assertIsNone(metrics['ppq5_pct'])
        for invalid in ([.001, .001], [.002, .001], [float('nan')]):
            with self.assertRaises(ValueError):
                mod.period_metrics(invalid)

    def test_sensitivity_sets_are_nested(self):
        valleys = self.detect([10, 0, 0, 0, 10, 9.4, 10, 8.8, 10, 8.2, 10])
        sets = [{v['candidate_id'] for v in valleys if v[f'pass_{pct}']} for pct in (5,10,15)]
        self.assertTrue(sets[2] < sets[1] < sets[0])
        self.assertEqual([len(s) for s in sets], [4, 3, 2])

    def test_metrics_all_intervals_independently(self):
        events = [0, 1, 2, 4, 5, 6, 7]
        metrics, periods = mod.period_metrics(events)
        np.testing.assert_array_equal(periods, [1, 1, 2, 1, 1, 1])
        mean = sum(periods)/len(periods)
        jitter = sum(abs(periods[i+1]-periods[i]) for i in range(5))/5/mean*100
        rap = sum(abs(periods[i]-sum(periods[i-1:i+2])/3) for i in range(1,5))/4/mean*100
        ppq = sum(abs(periods[i]-sum(periods[i-2:i+3])/5) for i in range(2,4))/2/mean*100
        for key, expected in [('jitter_pct',jitter), ('rap_pct',rap), ('ppq5_pct',ppq)]:
            self.assertAlmostEqual(metrics[key], expected)
        self.assertEqual([metrics[k] for k in ('intervals','jitter_terms','rap_terms','ppq5_terms')], [6,5,4,2])

    def test_half_open_window_uses_external_recovery(self):
        values = [10, 0, 10, 0, 10]
        full = self.detect(values)
        cropped = self.detect(values, .001, .003)
        self.assertEqual(len(cropped), 1)
        self.assertEqual(cropped[0]['prominence'], full[0]['prominence'])
        self.assertTrue(cropped[0]['pass_10'])
        self.assertIn('LOCAL_WINDOW_TRUNCATED', cropped[0]['flags'])

    def test_wide_plateau_is_diagnosed(self):
        t = np.arange(101)*.001
        flow = np.r_[np.full(20,10), np.zeros(61), np.full(20,10)]
        with warnings.catch_warnings(record=True):
            valleys, _ = mod.detect_valleys(t, flow, 0, .101, 30)
        self.assertEqual(len(valleys), 1)
        self.assertIn('PLATEAU_WIDER_THAN_WINDOW', valleys[0]['flags'])
        self.assertFalse(valleys[0]['pass_10'])

    def test_cli_manifest_failure_isolation_and_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            t = np.arange(2001)*.0001
            np.savetxt(d/'flow.dat', np.c_[np.arange(len(t))*5, 1-np.cos(2*np.pi*t/.01)], header='step airflow[m^3/s]')
            np.savetxt(d/'bad_stride.dat', [[0,0],[5,1],[11,0]], header='step airflow[m^3/s]')
            np.savetxt(d/'constant.dat', np.c_[np.arange(len(t))*5, np.ones(len(t))], header='step airflow[m^3/s]')
            manifest = d/'cases.csv'
            manifest.write_text('case_id,flow_path,dt_s,start_s,end_s,area_path\n'
                                f'good,{d}/flow.dat,.00002,.01,.19,missing-area-is-ignored\n'
                                f'bad,{d}/bad_stride.dat,.00002,.01,.19,\n'
                                f'constant,{d}/constant.dat,.00002,.01,.19,\n')
            args = [sys.executable, str(SCRIPT), '--manifest', str(manifest), '--out-dir', str(d/'out')]
            proc = subprocess.run(args, cwd='/tmp', capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with (d/'out'/'summary.csv').open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual([r['status'] for r in rows], ['OK']*3+['FAILED']*3+['INSUFFICIENT_EVENTS']*3)
            self.assertEqual(float(rows[0]['sampling_interval_us']), 100)
            self.assertTrue((d/'out'/'figures'/'good.png').is_file())
            original = (d/'out'/'summary.csv').read_bytes()
            again = subprocess.run(args, capture_output=True, text=True)
            self.assertNotEqual(again.returncode, 0)
            self.assertEqual(original, (d/'out'/'summary.csv').read_bytes())
            with (d/'out'/'valleys.csv').open() as f:
                candidates = list(csv.DictReader(f))
            self.assertTrue(all(float(v['time_s']) < .19 for v in candidates))
            self.assertTrue(all(v['pass_10'] == 'True' for v in candidates))
            hysteresis_args = args[:-1] + [str(d/'hysteresis'), '--method', 'hysteresis']
            proc = subprocess.run(hysteresis_args, capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with (d/'hysteresis'/'summary.csv').open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual([r['status'] for r in rows], ['OK']*2+['FAILED']*2+['INSUFFICIENT_EVENTS']*2)
            self.assertTrue((d/'hysteresis'/'episodes.csv').is_file())
            bad = subprocess.run(hysteresis_args + ['--low-ratio', '.3', '--high-ratio', '.2'], capture_output=True, text=True)
            self.assertNotEqual(bad.returncode, 0)

    def test_hysteresis_four_required_waveforms(self):
        # Explicit U_ref=100, low=5, high=20; no percentile inference in this test.
        for values, minima in [([100,2,90], [1]), ([100,25,90], []),
                               ([100,2,4,1,90], [3]), ([100,2,35,1,90], [1,3])]:
            with self.subTest(values=values):
                episodes = mod.detect_hysteresis_episodes(np.arange(len(values)), np.array(values), 5, 20)
                self.assertEqual([e['valley_time_s'] for e in episodes], minima)
                self.assertTrue(all(e['status'] == 'COMPLETE' for e in episodes))
                for e in episodes:
                    i = e['entry_sample_index']
                    expected = i-1 + (5-values[i-1])/(values[i]-values[i-1])
                    self.assertAlmostEqual(e['entry_time_s'], expected)
                    self.assertLessEqual(e['entry_time_s'], e['valley_time_s'])
                    self.assertGreater(e['exit_time_s'], e['valley_time_s'])

    def test_hysteresis_exact_plateau_and_separate_equal_minima(self):
        for values, expected, flag in [([100,2,1,1,90], 2.5, ''),
                                        ([100,1,1,4,1,90], 1, 'MULTIPLE_EQUAL_MINIMA')]:
            e = mod.detect_hysteresis_episodes(np.arange(len(values)), np.array(values), 5, 20)[0]
            self.assertEqual(e['valley_time_s'], expected)
            self.assertEqual(e['flags'], flag)
            self.assertEqual(e['plateau_samples'], 2)

    def test_hysteresis_incomplete_edges_and_exact_thresholds(self):
        values = [2,1,100,2,1,100,2,1]
        episodes = mod.detect_hysteresis_episodes(np.arange(len(values)), np.array(values), 5, 20)
        self.assertEqual([e['status'] for e in episodes], ['INCOMPLETE_START','COMPLETE','INCOMPLETE_END'])
        self.assertIsNone(episodes[0]['entry_time_s'])
        self.assertIsNone(episodes[-1]['exit_time_s'])
        incomplete = mod.detect_hysteresis_episodes(np.arange(3), np.array([2,1,2]), 5, 20)[0]
        self.assertEqual(incomplete['status'], 'INCOMPLETE_START;INCOMPLETE_END')
        e = mod.detect_hysteresis_episodes(np.arange(3), np.array([20,5,20]), 5, 20)[0]
        self.assertEqual((e['entry_time_s'], e['exit_time_s']), (1,2))
        for values in ([100,100,100], [10,10,10]):
            self.assertEqual(mod.detect_hysteresis_episodes(np.arange(3), np.array(values), 5, 20), [])

    def test_hysteresis_window_membership_and_external_recovery(self):
        opt = SimpleNamespace(low_ratio=.05, high_ratio=.20)
        with tempfile.TemporaryDirectory() as tmp:
            case = dict(case_id='window')
            # Entry before start; valley inside; use full-file state at start.
            t = np.arange(5, dtype=float); flow = np.array([100,2,1,100,100])
            result, episodes, _ = mod.analyze_hysteresis(case, opt, Path(tmp), t, flow, 1, 1, 1.5, 4)
            self.assertEqual([r['events'] for r in result], [1,0])
            self.assertEqual(episodes[0]['status'], 'COMPLETE')
            # Entry bracket's right sample is at end; its interpolated time is inside.
            t = np.arange(8, dtype=float); flow = np.array([100,100,100,100,100,2,0,100])
            result, episodes, _ = mod.analyze_hysteresis(case, opt, Path(tmp), t, flow, 1, 1, 1.5, 5)
            self.assertEqual([r['events'] for r in result], [0,1])
            self.assertLess(episodes[0]['entry_time_s'], 5)
            # No observed recovery means neither event definition is counted.
            result, episodes, _ = mod.analyze_hysteresis(case, opt, Path(tmp), t[:7], flow[:7], 1, 1, 1.5, 6.5)
            self.assertEqual([r['events'] for r in result], [0,0])
            self.assertEqual(episodes[0]['status'], 'INCOMPLETE_END')

    def test_hysteresis_unusable_reference_and_parameter_validation(self):
        opt = SimpleNamespace(low_ratio=.05, high_ratio=.20)
        with tempfile.TemporaryDirectory() as tmp:
            for value in (0,-1):
                result, episodes, _ = mod.analyze_hysteresis(dict(case_id='badref'), opt, Path(tmp), np.arange(5), np.full(5,value), 1, 1, 0, 5)
                self.assertEqual([r['status'] for r in result], ['REF_UNUSABLE']*2)
                self.assertEqual(episodes, [])
        for low,high in [(5,5),(20,5),(float('nan'),20)]:
            with self.assertRaises(ValueError):
                mod.detect_hysteresis_episodes(np.arange(3), np.array([100,0,100]), low, high)


if __name__ == '__main__':
    unittest.main()
