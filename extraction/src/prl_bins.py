"""Read the measured PRL Errata bins and their published boundaries."""
import csv
from itertools import product

OBSERVABLES = {'q0qe': 'q0qeemusumtp', 'ptpz': 'ptpzsumtp'}
REVERSE_AXES = {'q0qe': ('sumtp', 'q0qe', 'emu'), 'ptpz': ('sumtp', 'pt', 'pz')}
DEFAULT_RELEASE = (
    '/exp/minerva/app/users/zihaolin/REWEIGHTworkdir/Valencia/'
    'PRL_PRD_data_release_Ziggy/PRL_Errata_release'
)


def release_bins(directory, key):
    path = directory / f'MINERvA_PRL_Errata_TripleDiffQELike_{OBSERVABLES[key]}_data_cross_section.csv'
    with path.open(newline='') as handle:
        reader = csv.DictReader(handle)
        boundaries = reader.fieldnames[2:8]
        rows = {tuple(float(row[col]) for col in boundaries): row for row in reader}
    edges = {}
    for index, axis in enumerate(REVERSE_AXES[key]):
        intervals = sorted({row[2*index:2*index+2] for row in rows})
        if any(lo >= hi for lo, hi in intervals) or any(
            left[1] != right[0] for left, right in zip(intervals, intervals[1:])
        ):
            raise ValueError(f'Noncontiguous {axis} intervals in {path}')
        edges[axis] = [intervals[0][0], *(hi for _, hi in intervals)]
    pairs = [list(zip(edges[a], edges[a][1:])) for a in REVERSE_AXES[key]]
    expected = {s + m + p for s, m, p in product(*pairs)}
    if rows.keys() != expected:
        raise ValueError(f'Incomplete bin grid in {path}')
    return boundaries, rows, edges
