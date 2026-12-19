"""Run the frozen MAD extractor for one grid shard using worker-local staging."""

import json
import subprocess
import sys
import tarfile
from pathlib import Path


RESULT_FILES = ('q0qeemusumtp.csv', 'ptpzsumtp.csv', 'run_report.json')


def run(project, shard, scratch, remote_output):
    manifest = json.loads((project / 'manifest.json').read_text())
    indices = manifest['jobs'][shard]
    rates = project / 'results'
    rates.mkdir()
    input_path = scratch / 'sample.root'
    for index in indices:
        sample = manifest['inputs'][index]
        output = rates / f'{index:05d}'
        print(f'Processing file {index}: {sample["path"]}', flush=True)
        subprocess.run(['ifdh', 'cp', sample['path'], str(input_path)], check=True)
        if input_path.stat().st_size != sample['size_bytes']:
            raise ValueError(f'Staged file size mismatch for {sample["path"]}')
        command = [sys.executable, '-B', '-u', str(project / 'extraction/src/extract_event_rates.py'),
                   '--input', str(input_path), '--config', str(project / 'extraction/config.json'),
                   '--release-dir', str(project / 'release'), '--playlist', manifest['playlist'],
                   '--tune', manifest['tune'], '--truth-sample', 'numu-ch',
                   '--signal-definition', manifest['signal_definition'], '--spline-reference',
                   '--mec-weight-components', '--output', str(output)]
        if manifest['max_entries'] is not None:
            command.extend(['--max-entries', str(manifest['max_entries'])])
        subprocess.run(command, check=True)
        report_path = output / 'run_report.json'
        report = json.loads(report_path.read_text())
        expected_entries = report['tree_entries'] if manifest['max_entries'] is None else min(
            report['tree_entries'], manifest['max_entries'])
        if len(report['samples']) != 1 or report['entries'] != expected_entries:
            raise ValueError(f'Incomplete or unexpected scan for {sample["path"]}')
        report['input'] = sample['path']
        report['samples'][0].update(input=sample['path'], size_bytes=sample['size_bytes'],
                                    mtime_ns=sample['mtime_ns'])
        report['grid_run_id'] = manifest['run_id']
        report_path.write_text(json.dumps(report, indent=2) + '\n')
        input_path.unlink()  # worker-local copy; original PNFS data is read-only
    archive = scratch / f'job_{shard:05d}.tar.gz'
    with tarfile.open(archive, 'w:gz') as tar:
        for index in indices:
            for name in RESULT_FILES:
                relative = f'{index:05d}/{name}'
                tar.add(rates / relative, arcname=relative, recursive=False)
    subprocess.run(['ifdh', 'cp', str(archive), f'{remote_output}/{archive.name}'], check=True)
    print(f'Published {archive.name} with {len(indices)} complete file exports', flush=True)


if __name__ == '__main__':
    run(Path(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3]), sys.argv[4])
