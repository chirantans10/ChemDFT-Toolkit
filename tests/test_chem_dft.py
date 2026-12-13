import tempfile
import unittest
from pathlib import Path
from chem_dft import parse, composite, relative_energies

ROOT = Path(__file__).resolve().parents[1]

class TestChemDFT(unittest.TestCase):
    def test_demo(self):
        f = parse(ROOT/'examples/demo_freq.txt')
        sp = parse(ROOT/'examples/demo_sp.txt')
        self.assertEqual(f['imaginary_count'], 1)
        self.assertAlmostEqual(composite(f, sp, 1), -100.02)
        with self.assertRaises(ValueError):
            composite(f, sp, 0)
    def test_relative(self):
        a,b = relative_energies(-100, -99.98, -100.03)
        self.assertAlmostEqual(a,12.55018948)
        self.assertAlmostEqual(b,-18.82528422)
    def test_incomplete_and_multijob(self):
        original = (ROOT/'examples/demo_freq.txt').read_text()
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/'test.log'
            p.write_text(original.split('Normal termination')[0])
            self.assertFalse(parse(p)['normal_termination'])
            p.write_text(original+original)
            with self.assertRaises(ValueError): parse(p)
    def test_missing_values(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'blank.log'; p.write_text('test')
            self.assertIsNone(parse(p)['imaginary_count'])
            self.assertIsNone(parse(p)['scf_hartree'])
    def test_trailing_content(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'test.log'
            p.write_text((ROOT/'examples/demo_freq.txt').read_text()+'Unfinished next job\n')
            self.assertFalse(parse(p)['normal_termination'])

if __name__ == '__main__': unittest.main()
