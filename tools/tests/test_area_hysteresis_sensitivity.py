import importlib.util
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import analyze_area_hysteresis_sensitivity as mod


class MaskTests(unittest.TestCase):
    def test_explicit_low_ratio_preserves_default(self):
        time=np.arange(5)*.001
        area=np.array([10,2,10,0,10.])
        default,_,_,_=mod.area_events(time,area,0,.005)
        changed,ref,low,high=mod.area_events(time,area,0,.005,low_ratio=.3,high_ratio=.5)
        self.assertEqual(sum(e['use_entry'] for e in default),1)
        self.assertEqual(sum(e['use_entry'] for e in changed),2)
        self.assertEqual((ref,low,high),(10,3,5))

    def test_no_bridging_user_example(self):
        stats, valid, terms = mod.masked_metrics(np.array([7.5,.5,7.,7.6])/1000,1.)
        self.assertEqual(valid.tolist(),[True,False,True,True])
        self.assertEqual(stats['jitter_terms'],1)
        self.assertEqual(stats['rap_terms'],0)
        self.assertTrue(np.isnan(stats['rap_pct']))
        self.assertTrue(np.isnan(stats['ppq5_pct']))
        self.assertAlmostEqual(stats['mean_period_ms'],(7.5+7+7.6)/3)
        self.assertAlmostEqual(stats['jitter_pct'],100*.6/((7.5+7+7.6)/3))
        self.assertEqual([(t['first_period_id'],t['last_period_id']) for t in terms if t['accepted']],[(3,4)])

    def test_equal_cutoff_retained_and_empty(self):
        row, valid, _ = mod.masked_metrics([.0005,.001,.0015],.5)
        self.assertTrue(valid.all())
        row, valid, _ = mod.masked_metrics([.0005,.001,.0015],2)
        self.assertFalse(valid.any())
        self.assertEqual(row['jitter_status'],'NO_VALID_PERIODS')
        self.assertTrue(np.isnan(row['mean_period_ms']))
        row,_,_=mod.masked_metrics([],0)
        self.assertTrue(np.isnan(row['rap_pct']))

    def test_zero_matches_shared_metrics(self):
        periods=np.array([.0075,.001,.007,.0076,.006,.0071,.0005,.007])
        expected,_=mod.direct.period_metrics(np.r_[0,np.cumsum(periods)])
        actual, valid, _=mod.masked_metrics(periods,0)
        self.assertTrue(valid.all())
        for name,_ in mod.METRICS:
            self.assertAlmostEqual(actual[name+'_pct'],expected[name+'_pct'])

    def test_windows_and_denominator_independent_count(self):
        periods=np.array([.007,.0075,.008,.0005,.006,.007,.008,.009,.007,.0007,.008])
        previous=-1
        for cutoff in mod.CUTS_MS:
            r,mask,terms=mod.masked_metrics(periods,cutoff)
            self.assertGreaterEqual(r['rejected_periods'],previous)
            previous=r['rejected_periods']
            for name,width in mod.METRICS:
                expected=sum(all(periods[k]>=cutoff/1000 for k in range(j,j+width)) for j in range(len(periods)-width+1))
                self.assertEqual(r[name+'_terms'],expected)
                for t in terms:
                    if t['metric']==name and t['accepted']:
                        self.assertTrue(mask[t['first_period_id']-1:t['last_period_id']].all())
            if np.isfinite(r['rap_pct']):
                self.assertAlmostEqual(r['rap_pct']-r['rap_baseline_pct'],r['rap_window_selection_delta_pp']+r['rap_denominator_delta_pp'])

    def test_episode_kernel_and_entry_interpolation(self):
        time=np.arange(13)*.001
        area=np.array([10,10,0,0,10,10,0,0,10,10,0,0,10],dtype=float)
        with patch.object(mod.direct,'detect_valleys',side_effect=AssertionError('prominence forbidden')):
            events,ref,low,high=mod.area_events(time,area,0,.013)
        expected=mod.direct.detect_hysteresis_episodes(time,area,low,high)
        self.assertEqual(len(events),3)
        for event,old in zip(events,expected):
            self.assertEqual(event['entry_time_s'],old['entry_time_s'])
            self.assertEqual(event['valley_time_s'],old['valley_time_s'])
            self.assertTrue(event['use_entry'])
        self.assertAlmostEqual(events[0]['entry_time_s'],.00195)
        self.assertAlmostEqual(events[0]['valley_time_s'],.0025)
        self.assertEqual(high,5)

    def test_incomplete_events_not_selected(self):
        time=np.arange(6)*.001
        events,_,_,_=mod.area_events(time,np.array([0,0,10,0,0,0.]),0,.006)
        self.assertTrue(events)
        self.assertFalse(any(e['use_entry'] for e in events))


if __name__=='__main__':
    unittest.main()
