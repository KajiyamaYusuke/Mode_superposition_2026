from pathlib import Path
import math
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import analyze_patient_amplitude as mod


class PatientAmplitudeTests(unittest.TestCase):
    def load(self,body,start=250):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'patient.csv'
            path.write_text('frame,left_ux,right_ux\n'+body)
            return mod.load_patient(path,start)

    def test_population_std_and_offset_invariance(self):
        m=mod.amplitude_metrics([1,2,3],[4,6,8])
        self.assertAlmostEqual(m['rms_left'],math.sqrt(2/3))
        self.assertAlmostEqual(m['rms_right'],2*math.sqrt(2/3))
        self.assertAlmostEqual(m['rms_ratio_right_left'],2)
        self.assertAlmostEqual(m['rms_ratio_left_right'],.5)
        self.assertAlmostEqual(m['p95_p5_ratio_right_left'],2)
        shifted=mod.amplitude_metrics(np.array([1,2,3])+1000,-np.array([4,6,8])-2000)
        for key in ('rms_left','rms_right','rms_ratio_right_left','p95_p5_ratio_right_left'):
            self.assertAlmostEqual(m[key],shifted[key])

    def test_start_frame_is_inclusive_not_row_number(self):
        frames,left,right,selected,missing,info=self.load('249,100,1\n250,1,2\n251,3,6\n')
        self.assertEqual(frames[selected].tolist(),[250,251])
        self.assertEqual(info['used_frames'],2)
        self.assertEqual(info['end_frame'],251)
        self.assertEqual(mod.amplitude_metrics(left[selected],right[selected])['rms_ratio_right_left'],2)

    def test_missing_displacement_is_reported_not_filled(self):
        frames,left,right,selected,missing,info=self.load('250,1,2\n251,,6\n')
        self.assertEqual(info['analysis_missing_displacement_values'],1)
        self.assertEqual(missing[0]['column'],'left_ux')
        self.assertTrue(np.isnan(left[-1]))
        with self.assertRaises(ValueError):
            mod.amplitude_metrics(left[selected],right[selected])

    def test_missing_before_analysis_is_separately_reported(self):
        _,left,right,selected,missing,info=self.load('249,nan,1\n250,1,2\n251,3,6\n')
        self.assertEqual(info['missing_displacement_values'],1)
        self.assertEqual(info['analysis_missing_displacement_values'],0)
        self.assertEqual(mod.amplitude_metrics(left[selected],right[selected])['rms_ratio_right_left'],2)

    def test_missing_frames_are_recorded(self):
        *_,info=self.load('250,1,2\n252,3,6\n')
        self.assertEqual(info['missing_frame_ids'],[251])

    def test_zero_denominator_is_nan(self):
        m=mod.amplitude_metrics([1,1,1],[1,2,3])
        self.assertTrue(np.isnan(m['rms_ratio_right_left']))
        self.assertTrue(np.isnan(m['p95_p5_ratio_right_left']))
        self.assertEqual(m['status'],'ZERO_DENOMINATOR')

    def test_duplicate_frame_rejected(self):
        with self.assertRaisesRegex(ValueError,'unique'):
            self.load('250,1,2\n250,3,6\n')


if __name__=='__main__':
    unittest.main()
