"""Synthetic file controls only; never accepted as native timing evidence."""
import json
from pathlib import Path
import tempfile
import unittest
from audit_correlation_receipt import audit, CASES

class ReceiptAuditTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.target = Path(self.temp.name)
        self.paths = []
        for index, case in enumerate(sorted(CASES)):
            p = self.target.joinpath('criterion','correlation_report',*case,'report-isolated')
            p.mkdir(parents=True)
            self.paths.append(p)
            self.write(p, 'estimates', {'median': self.est(10+index,9+index,12+index),
                                         'slope': self.est(11+index,9+index,12+index)})
            self.write(p, 'sample', {'times':[1000+index+j for j in range(100)],'iters':list(range(1,101))})

    @staticmethod
    def est(point, low, high):
        return {'point_estimate':point,'confidence_interval':{'lower_bound':low,'upper_bound':high}}

    @staticmethod
    def write(path, name, value):
        (path/f'{name}.json').write_text(json.dumps(value),encoding='utf-8')

    def test_all_eight(self):
        r = audit(self.target)
        self.assertEqual((r['found_cells'],r['reciprocal_agreement_cells'],r['errors']), (8,8,[]))

    def test_missing(self):
        (self.paths[0]/'estimates.json').unlink()
        self.assertTrue(audit(self.target)['errors'])

    def test_nonreciprocal(self):
        self.write(self.paths[0], 'estimates', {'median':self.est(10,9,12),'slope':self.est(13,9,15)})
        self.assertEqual(audit(self.target)['reciprocal_agreement_cells'],7)

    def test_clone(self):
        (self.paths[1]/'sample.json').write_bytes((self.paths[0]/'sample.json').read_bytes())
        r=audit(self.target)
        self.assertEqual(r['reciprocal_agreement_cells'],8)
        self.assertTrue(any('duplicate samples' in x for x in r['errors']))

    def test_short(self):
        self.write(self.paths[0], 'sample', {'times':[1]*99,'iters':[1]*99})
        self.assertTrue(audit(self.target)['errors'])

    def test_nonfinite(self):
        self.write(self.paths[0], 'sample', {'times':[float('nan')]*100,'iters':[1]*100})
        self.assertTrue(audit(self.target)['errors'])

    def test_wrong_baseline(self):
        with self.assertRaises(ValueError):
            audit(self.target,'report-0007')

    def test_invalid_interval(self):
        self.write(self.paths[0], 'estimates', {'median':self.est(10,11,12),'slope':self.est(11,9,12)})
        self.assertTrue(audit(self.target)['errors'])

if __name__ == '__main__':
    unittest.main()
