"""Pool disjoint MAD rate exports before any cross-section normalization."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from math import fsum, isclose, isfinite
from pathlib import Path


OBSERVABLES = ('q0qeemusumtp', 'ptpzsumtp')
SUM_FIELDS = ('entries', 'tree_entries', 'normalization_entries', 'selected_sum_cv_weight')
MAP_FIELDS = ('selected_by_channel', 'selected_by_2p2h_subchannel', 'cutflow_first_failure',
              'in_range', 'in_range_sum_cv_weight', 'selected_by_relaxed_muon_charge')
VARIABLE_FIELDS = {*SUM_FIELDS, *MAP_FIELDS, 'input', 'samples', 'config', 'prl_errata_release',
                   'complete_sample', 'spline_reference'}


def reference_metadata(report):
    reference = report['spline_reference']
    return {key: value for key, value in reference.items() if key != 'targets'}


def merge_reports(reports, config, release, expected_inputs=None):
    if not reports:
        raise ValueError('No rate reports to merge')
    first = reports[0]
    fixed = {k: v for k, v in first.items() if k not in VARIABLE_FIELDS}
    reference = reference_metadata(first)
    samples = []
    seen = set()
    reference_counts = defaultdict(lambda: defaultdict(lambda: [0, 0.0]))
    for report in reports:
        if report['normalization'] != 'none' or report['truth_sample'] != 'numu-ch':
            raise ValueError('Expected unnormalized CH Truth rates')
        if ({k: v for k, v in report.items() if k not in VARIABLE_FIELDS} != fixed
                or reference_metadata(report) != reference):
            raise ValueError('Incompatible rate settings or reference definitions')
        if {k for k in MAP_FIELDS if k in report} != {k for k in MAP_FIELDS if k in first}:
            raise ValueError('Incompatible report counters')
        if (sum(s['entries'] for s in report['samples']) != report['entries']
                or sum(s['tree_entries'] for s in report['samples']) != report['tree_entries']):
            raise ValueError('Inconsistent sample entry counts')
        if report['complete_sample'] != (report['entries'] == report['tree_entries']):
            raise ValueError('Inconsistent scan coverage')
        for sample in report['samples']:
            if sample['input'] in seen or not 0 < sample['entries'] <= sample['tree_entries']:
                raise ValueError(f'Duplicate or invalid input: {sample["input"]}')
            seen.add(sample['input'])
            samples.append(sample)
        targets = report['spline_reference']['targets']
        if set(targets) != {'carbon12', 'hydrogen1'}:
            raise ValueError('Missing isotope reference spectra')
        for target, bins in targets.items():
            for index, (count, weighted) in bins.items():
                if count <= 0 or not isfinite(weighted) or weighted < 0:
                    raise ValueError(f'Invalid reference histogram for {target}/{index}')
                total = reference_counts[target][index]
                total[0] += count
                total[1] += weighted
            reference_counts[target]  # retain empty spectra for individual shards
    if expected_inputs is not None and seen != set(expected_inputs):
        raise ValueError(f'Input coverage mismatch: missing {set(expected_inputs)-seen}, extra {seen-set(expected_inputs)}')
    merged = dict(first)
    for key in SUM_FIELDS:
        merged[key] = fsum(r[key] for r in reports) if key == 'selected_sum_cv_weight' else sum(r[key] for r in reports)
    for key in MAP_FIELDS:
        if key in first:
            counts = Counter()
            for r in reports:
                counts.update(r[key])
            merged[key] = dict(counts)
    merged.update(input=f'Pooled {len(samples)} master tuples', samples=samples,
                  config=str(config.resolve()), prl_errata_release=str(release.resolve()),
                  complete_sample=merged['entries'] == merged['tree_entries'],
                  spline_reference={**reference, 'targets': {k: dict(v) for k, v in reference_counts.items()}})
    return merged


def merge_csv(name, directories, reports):
    header, boundaries, totals = None, None, None
    for directory, report in zip(directories, reports):
        with (directory / f'{name}.csv').open(newline='') as stream:
            reader = csv.reader(stream)
            fields = next(reader)
            if header is None:
                header = fields
                integer = [field.split('__')[-1].startswith('raw_') for field in fields[6:]]
                boundaries, totals = [], []
            elif fields != header:
                raise ValueError(f'Different columns in {directory}/{name}.csv')
            raw_index = fields.index('raw_count') - 6
            weight_index = fields.index('sum_cv_weight') - 6
            raw, weighted = 0, []
            count_rows = 0
            for i, row in enumerate(reader):
                if len(row) != len(header):
                    raise ValueError(f'Invalid row in {directory}/{name}.csv')
                values = [int(v) if whole else float(v) for v, whole in zip(row[6:], integer)]
                if not all(isfinite(v) for v in values) or any(v < 0 for v, whole in zip(values, integer) if whole):
                    raise ValueError(f'Invalid rate in {directory}/{name}.csv')
                if directory == directories[0]:
                    boundaries.append(row[:6])
                    totals.append(values)
                else:
                    if i >= len(boundaries) or tuple(map(float, row[:6])) != tuple(map(float, boundaries[i])):
                        raise ValueError(f'Different bin grid in {directory}/{name}.csv')
                    totals[i] = [a+b for a, b in zip(totals[i], values)]
                raw += values[raw_index]
                weighted.append(values[weight_index])
                count_rows += 1
            if count_rows != len(boundaries) or raw != report['in_range'][name] or not isclose(
                    fsum(weighted), report['in_range_sum_cv_weight'][name], rel_tol=1e-12, abs_tol=1e-10):
                raise ValueError(f'Rate totals disagree with report in {directory}/{name}.csv')
    return header, [(*b, *v) for b, v in zip(boundaries, totals)]


def merge(directories, output, config, release, expected_inputs=None):
    directories = [Path(d).resolve() for d in directories]
    if len(set(directories)) != len(directories):
        raise ValueError('Duplicate rate directory')
    reports = [json.loads((directory / 'run_report.json').read_text()) for directory in directories]
    report = merge_reports(reports, config, release, expected_inputs)
    tables = {name: merge_csv(name, directories, reports) for name in OBSERVABLES}
    output.mkdir()
    for name, (header, rows) in tables.items():
        with (output / f'{name}.csv').open('x', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(header)
            writer.writerows(rows)
    with (output / 'run_report.json').open('x') as stream:
        json.dump(report, stream, indent=2)
        stream.write('\n')
    print(f'Pooled {len(report["samples"])} input files, {report["entries"]:,} Truth entries into {output}')
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('rates', nargs='+', type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--config', required=True, type=Path)
    parser.add_argument('--release-dir', required=True, type=Path)
    args = parser.parse_args()
    merge(args.rates, args.output, args.config, args.release_dir)
