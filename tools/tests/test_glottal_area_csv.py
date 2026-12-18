from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analyze_glottal_area_csv import read_csv


class CsvInputTests(unittest.TestCase):
    def read(self,body):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'area.csv'
            path.write_text('frame,time_s,area_pixels\n'+body)
            return read_csv(path)

    def test_native_timestamps_and_units_preserved(self):
        frames,time,area,spacing=self.read('0,0,68\n1,.00025,1023\n2,.0005,141\n')
        self.assertEqual(area.tolist(),[68,1023,141])
        self.assertEqual(time.tolist(),[0,.00025,.0005])
        self.assertEqual(spacing,.00025)

    def test_missing_frames_not_concatenated(self):
        with self.assertRaisesRegex(ValueError,'missing frames'):
            self.read('0,0,68\n2,.0005,1023\n3,.00075,141\n')

    def test_invalid_samples_not_filled(self):
        for value in ('nan','-1',''):
            with self.assertRaises(ValueError):
                self.read(f'0,0,68\n1,.00025,{value}\n2,.0005,141\n')


if __name__=='__main__':
    unittest.main()
