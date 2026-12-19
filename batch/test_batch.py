"""Small in-memory checks for disjoint rate pooling and grid coverage."""

import io
import unittest
from pathlib import Path
from unittest.mock import patch

from grid import expected_members, submission_command, validate_file_report
from merge_rates import merge_csv, merge_reports


def report(path, count, weight):
    return {
        'input': path, 'samples': [{'input': path, 'entries': count, 'tree_entries': count}],
        'entries': count, 'tree_entries': count, 'normalization_entries': count,
        'selected_sum_cv_weight': weight, 'selected_by_channel': {'true_ccqe': count},
        'in_range': {'q0qeemusumtp': count}, 'in_range_sum_cv_weight': {'q0qeemusumtp': weight},
        'truth_sample': 'numu-ch', 'normalization': 'none', 'complete_sample': True,
        'tune_version': '4.4.1', 'grid_run_id': 'synthetic',
        'spline_reference': {'energy_bin_width_GeV': .1, 'excluded_interaction_types': [8],
                             'targets': {'carbon12': {'4': [count, weight]}, 'hydrogen1': {}}},
    }


class PoolingTest(unittest.TestCase):
    def test_merge_reports(self):
        a, b = report('a', 5, 4.), report('b', 10, 8.)
        result = merge_reports([a, b], Path('config'), Path('release'), ['a', 'b'])
        self.assertEqual(result['entries'], 15)
        self.assertEqual(result['selected_by_channel']['true_ccqe'], 15)
        self.assertEqual(result['selected_sum_cv_weight'], 12.)
        self.assertEqual(result['spline_reference']['targets']['carbon12']['4'], [15, 12.])
        with self.assertRaises(ValueError):
            merge_reports([a, a], Path('config'), Path('release'))
        with self.assertRaises(ValueError):
            merge_reports([a], Path('config'), Path('release'), ['a', 'b'])
        with self.assertRaises(ValueError):
            merge_reports([a, dict(b, tune_version='4.4.2')], Path('config'), Path('release'))

    def test_merge_csv(self):
        header = 'a_low,a_high,b_low,b_high,c_low,c_high,raw_count,sum_cv_weight,carbon12__raw_count,carbon12__sum_cv_weight\n'
        files = {'a/q0qeemusumtp.csv': header+'0,1,0,1,0,1,5,4.0,5,4.0\n',
                 'b/q0qeemusumtp.csv': header+'0,1,0,1,0,1,10,8.0,10,8.0\n'}
        with patch.object(Path, 'open', lambda path, **kw: io.StringIO(files[str(path)])):
            _, rows = merge_csv('q0qeemusumtp', [Path('a'), Path('b')], [report('a', 5, 4.), report('b', 10, 8.)])
        self.assertEqual(rows[0][6:], (15, 12., 15, 12.))
        files['b/q0qeemusumtp.csv'] = files['b/q0qeemusumtp.csv'].replace('0,1,0,1,0,1', '0,2,0,1,0,1')
        with patch.object(Path, 'open', lambda path, **kw: io.StringIO(files[str(path)])):
            with self.assertRaises(ValueError):
                merge_csv('q0qeemusumtp', [Path('a'), Path('b')], [report('a', 5, 4.), report('b', 10, 8.)])

    def test_submission_and_worker_report(self):
        manifest = {'run_id': 'synthetic', 'jobs': [[0], [1]], 'remote_run': '/pnfs/test',
                    'inputs': [{'path': 'a', 'size_bytes': 5, 'mtime_ns': 6}],
                    'max_entries': None, 'tune': '4.4.1', 'playlist': 'minervame1A',
                    'signal_definition': 'dan-either-muon',
                    'grid': {'group': 'minerva', 'role': 'Analysis', 'memory': '8GB', 'disk': '60GB',
                             'lifetime': '4h', 'image': 'image'}}
        command = submission_command(Path('/local/run'), manifest)
        self.assertEqual(command[command.index('-N')+1], '2')
        self.assertEqual(len(expected_members([0, 1])), 6)
        result = report('a', 5, 4.)
        result.update(playlist='minervame1A', signal_definition='dan-either-muon')
        result['samples'][0].update(size_bytes=5, mtime_ns=6)
        with patch('grid.read_json', return_value=result):
            validate_file_report(Path('report.json'), manifest, 0)
            result['samples'][0]['size_bytes'] = 7
            with self.assertRaises(ValueError):
                validate_file_report(Path('report.json'), manifest, 0)


if __name__ == '__main__':
    unittest.main()
