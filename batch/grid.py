#!/usr/bin/env python3
"""Prepare, submit, fetch, and finalize disjoint MAD grid jobs."""

import argparse
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tarfile
import uuid
from datetime import datetime, timezone
from pathlib import Path

from worker import RESULT_FILES

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
WORKDIR = REPO / 'workdir'
DEFAULT_MAT = Path('/exp/minerva/app/users/zihaolin/MINERvA101_2026')
DEFAULT_RELEASE = Path('/exp/minerva/app/users/zihaolin/REWEIGHTworkdir/Valencia/PRL_PRD_data_release_Ziggy/PRL_Errata_release')
DEFAULT_STAGE = Path('/pnfs/minerva/scratch/users/zihaolin/minerva_tune_grid')
DEFAULT_ENV = Path('/pnfs/minerva/scratch/users/zihaolin/conda_packed_envs/GENIEstudy.tar.gz')
DEFAULT_IMAGE = '/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-wn-el9:latest'


def write_json(path, data):
    with path.open('x') as stream:
        json.dump(data, stream, indent=2)
        stream.write('\n')


def read_json(path):
    return json.loads(path.read_text())


def identity(path):
    stat = path.stat()
    return {'path': str(path), 'size_bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns}


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def playlist_paths(playlist):
    inputs = []
    for line in playlist.read_text().splitlines():
        name = line.partition('#')[0].strip()
        if name:
            path = (playlist.parent / name).resolve(strict=True)
            if not str(path).startswith('/pnfs/minerva/') or path.suffix != '.root' or not path.is_file():
                raise ValueError(f'Grid MAD inputs must be existing MINERvA PNFS ROOT files: {path}')
            inputs.append(path)
    if not inputs or len(inputs) != len(set(inputs)):
        raise ValueError('The playlist must contain unique, nonempty ROOT input paths')
    return inputs


def snapshot_mat(source, dest):
    """Package the exact installed MAT headers, dictionaries and shared libraries."""
    install = source / 'opt'
    tutorial = source / 'MINERvA-101-Cross-Section'
    shutil.copytree(install / 'include', dest / 'opt/include')
    lib = dest / 'opt/lib'
    lib.mkdir()
    for name in ('libMAT.so', 'libMAT-MINERvA.so',
                 'MATDict.rootmap', 'MAT-MINERvADict.rootmap', 'MAT_rdict.pcm', 'MAT-MINERvA_rdict.pcm'):
        shutil.copyfile(install / 'lib' / name, lib / name)
    (lib / 'libMATDict.so').symlink_to('libMAT.so')
    (lib / 'libMAT-MINERvADict.so').symlink_to('libMAT-MINERvA.so')
    for dirname in ('event', 'cuts'):
        shutil.copytree(tutorial / dirname, dest / 'MINERvA-101-Cross-Section' / dirname)


def prepare(args):
    if args.files_per_job <= 0 or (args.max_entries is not None and args.max_entries <= 0):
        raise ValueError('File group size and optional entry limit must be positive')
    inputs = playlist_paths(args.playlist_file.resolve())
    env = args.environment_tar.resolve(strict=True)
    stage = args.stage_root.resolve()
    if not env.is_file() or not str(env).startswith('/pnfs/minerva/'):
        raise ValueError('The packed ROOT-compatible GENIEstudy environment must be on MINERvA PNFS')
    if not str(stage).startswith('/pnfs/minerva/scratch/'):
        raise ValueError('The stage root must be under MINERvA PNFS scratch')
    run_id = datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S') + '_' + uuid.uuid4().hex[:8]
    run = WORKDIR / 'batch_runs' / run_id
    manifest = {
        'run_id': run_id, 'inputs': [identity(p) for p in inputs], 'environment': identity(env),
        'jobs': [list(range(i, min(i+args.files_per_job, len(inputs))))
                 for i in range(0, len(inputs), args.files_per_job)],
        'playlist': args.playlist, 'tune': args.tune, 'signal_definition': args.signal_definition,
        'max_entries': args.max_entries, 'remote_run': str(stage / run_id),
        'mat_source': str(args.mat_source.resolve()), 'release_source': str(args.release_dir.resolve()),
        'grid': {'group': 'minerva', 'role': 'Analysis', 'memory': args.memory, 'disk': args.disk,
                 'lifetime': args.lifetime, 'image': args.image},
    }
    run.mkdir(parents=True)
    shutil.copytree(REPO / 'extraction', run / 'extraction', ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
    release = run / 'release'
    release.mkdir()
    for observable in ('q0qeemusumtp', 'ptpzsumtp'):
        name = f'MINERvA_PRL_Errata_TripleDiffQELike_{observable}_data_cross_section.csv'
        shutil.copyfile(args.release_dir / name, release / name)
    batch = run / 'batch'
    batch.mkdir()
    for name in ('worker.py', 'merge_rates.py'):
        shutil.copyfile(HERE / name, batch / name)
    shutil.copyfile(HERE / 'worker.sh', run / 'worker.sh')
    (run / 'worker.sh').chmod(0o755)
    snapshot_mat(args.mat_source, run / 'mat')
    write_json(run / 'manifest.json', manifest)
    archive = run / 'payload.tar.gz'
    with tarfile.open(archive, 'w:gz') as tar:
        for name in ('extraction', 'release', 'batch', 'mat', 'manifest.json'):
            tar.add(run / name, arcname=name)
    write_json(run / 'prepared.json', {'payload_sha256': sha256(archive), 'payload_size_bytes': archive.stat().st_size})
    print(f'Prepared {len(inputs)} files in {len(manifest["jobs"])} jobs at {run}')
    print(f'Inspect: python -B batch/grid.py submit {shlex.quote(str(run))} --dry-run')


def submission_command(run, manifest):
    remote = Path(manifest['remote_run'])
    grid = manifest['grid']
    return ['jobsub_submit', '-G', grid['group'], '--role='+grid['role'], '-N', str(len(manifest['jobs'])),
            '--auth-methods=token', '--cpu=1', '--memory='+grid['memory'], '--disk='+grid['disk'],
            '--expected-lifetime='+grid['lifetime'], '--singularity-image='+grid['image'],
            '--append_condor_requirements=(TARGET.HAS_SINGULARITY=?=true)',
            '--tar_file_name=dropbox://'+str(remote / 'payload.tar.gz'),
            'file://'+str(run / 'worker.sh'), str(remote / 'output')]


def submit(args):
    run = args.run.resolve()
    manifest = read_json(run / 'manifest.json')
    command = submission_command(run, manifest)
    print(shlex.join(command), flush=True)
    if args.dry_run:
        return
    if (run / 'submission.log').exists():
        raise FileExistsError('Submission already attempted; inspect submission.log before preparing another run')
    prepared = read_json(run / 'prepared.json')
    archive = run / 'payload.tar.gz'
    if sha256(archive) != prepared['payload_sha256']:
        raise ValueError('Prepared payload changed')
    for item in [*manifest['inputs'], manifest['environment']]:
        if identity(Path(item['path'])) != item:
            raise ValueError(f'Input or environment changed: {item["path"]}')
    remote = Path(manifest['remote_run'])
    remote.mkdir(parents=True, exist_ok=True)
    (remote / 'output').mkdir(exist_ok=True)
    staged = remote / 'payload.tar.gz'
    if staged.exists():
        if sha256(staged) != prepared['payload_sha256']:
            raise ValueError('Conflicting staged payload')
    else:
        subprocess.run(['ifdh', 'cp', str(archive), str(staged)], check=True)
        if sha256(staged) != prepared['payload_sha256']:
            raise ValueError('Staged payload is incomplete or different')
    with (run / 'submission.log').open('x') as log:
        log.write(shlex.join(command)+'\n')
        log.flush()
        env = dict(os.environ)
        env.pop('GZIP', None)
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=env)
    print((run / 'submission.log').read_text())
    result.check_returncode()


def expected_members(indices):
    return {f'{i:05d}/{name}' for i in indices for name in RESULT_FILES}


def validate_file_report(path, manifest, index):
    report = read_json(path)
    item = manifest['inputs'][index]
    if len(report['samples']) != 1:
        raise ValueError(f'Unexpected sample count in {path}')
    sample = report['samples'][0]
    expected_entries = sample['tree_entries'] if manifest['max_entries'] is None else min(
        sample['tree_entries'], manifest['max_entries'])
    if (report.get('grid_run_id') != manifest['run_id'] or sample['input'] != item['path']
            or sample['size_bytes'] != item['size_bytes'] or sample['mtime_ns'] != item['mtime_ns']
            or sample['entries'] != expected_entries or report['entries'] != expected_entries
            or report['tune_version'] != manifest['tune'] or report['playlist'] != manifest['playlist']
            or report['signal_definition'] != manifest['signal_definition'] or report['normalization'] != 'none'):
        raise ValueError(f'Stale, incomplete or inconsistent worker result: {path}')


def extract_archive(archive, destination, manifest, indices):
    with tarfile.open(archive, 'r:gz') as tar:
        members = tar.getmembers()
        names = expected_members(indices)
        if {m.name for m in members} != names or len(members) != len(names) or not all(m.isfile() for m in members):
            raise ValueError(f'Unexpected archive contents: {archive}')
        # Unpack into a new directory, validate, then publish the shard as a unit.
        temporary = destination.with_name(destination.name + '.partial_' + uuid.uuid4().hex[:8])
        temporary.mkdir()
        for member in members:
            path = temporary / member.name
            path.parent.mkdir(exist_ok=True)
            with tar.extractfile(member) as source, path.open('xb') as stream:
                shutil.copyfileobj(source, stream)
        for index in indices:
            validate_file_report(temporary / f'{index:05d}/run_report.json', manifest, index)
        temporary.rename(destination)


def fetch(args):
    run = args.run.resolve()
    manifest = read_json(run / 'manifest.json')
    remote = Path(manifest['remote_run']) / 'output'
    results = run / 'results'
    results.mkdir(exist_ok=True)
    missing = []
    for shard, indices in enumerate(manifest['jobs']):
        stem = f'job_{shard:05d}'
        destination = results / stem
        if destination.is_dir():
            for index in indices:
                validate_file_report(destination / f'{index:05d}/run_report.json', manifest, index)
            continue
        source = remote / f'{stem}.tar.gz'
        if not source.is_file():
            missing.append(shard)
            continue
        archive = results / f'{stem}.tar.gz'
        if not archive.exists():
            temporary = results / (archive.name + '.partial_' + uuid.uuid4().hex[:8])
            subprocess.run(['ifdh', 'cp', str(source), str(temporary)], check=True)
            extract_archive(temporary, destination, manifest, indices)
            temporary.rename(archive)
        else:
            extract_archive(archive, destination, manifest, indices)
        print(f'Fetched shard {shard}')
    if missing:
        raise RuntimeError(f'Waiting for {len(missing)} shards: {missing}. Rerun fetch when they finish.')
    print(f'All {len(manifest["jobs"])} shards fetched to {results}')


def finalize(args):
    run = args.run.resolve()
    manifest = read_json(run / 'manifest.json')
    directories = []
    expected = [item['path'] for item in manifest['inputs']]
    for shard, indices in enumerate(manifest['jobs']):
        for index in indices:
            directory = run / 'results' / f'job_{shard:05d}' / f'{index:05d}'
            validate_file_report(directory / 'run_report.json', manifest, index)
            directories.append(directory)
    rates = run / 'rates'
    if not rates.exists():
        subprocess.run([sys.executable, '-B', str(run / 'batch/merge_rates.py'),
                        *(str(directory) for directory in directories), '--output', str(rates),
                        '--config', str(run / 'extraction/config.json'), '--release-dir', str(run / 'release')],
                       check=True)
    else:
        report = read_json(rates / 'run_report.json')
        if report.get('grid_run_id') != manifest['run_id'] or {s['input'] for s in report['samples']} != set(expected):
            raise ValueError('Existing merged rates do not match the manifest')
    xsec = run / 'xsec'
    src = run / 'extraction/src'
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MPLCONFIGDIR=str(run / '.matplotlib_prl'), XDG_CACHE_HOME=str(run / '.matplotlib_prl'))
    if not xsec.exists():
        subprocess.run([sys.executable, '-B', str(src / 'extract_prl_cross_sections.py'), '--rates-dir', str(rates),
                        '--normalization', 'genie-spline', '--output', str(xsec)], env=env, check=True)
    else:
        report = read_json(xsec / 'run_report.json')
        if report.get('grid_run_id') != manifest['run_id'] or not isinstance(report['normalization'], dict):
            raise ValueError('Existing cross sections do not match the manifest')
    plots = [('plot_mad_tune_comparison.py', '--tuned-dir', 'comparison.pdf'),
             ('plot_mec_weight_comparison.py', '--xsec-dir', 'mec_weights.pdf')]
    for script, option, name in plots:
        output = run / name
        if not output.exists():
            subprocess.run([sys.executable, '-B', str(src / script), option, str(xsec), '--output', str(output)],
                           env=env, check=True)
        elif output.stat().st_size == 0:
            raise ValueError(f'Empty existing plot: {output}')
    print(f'Finalized merged rates and cross sections in {run}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('prepare', help='Create a local frozen run and payload; no grid operations')
    p.add_argument('--playlist-file', type=Path, default=WORKDIR / 'longMC.txt')
    p.add_argument('--environment-tar', type=Path, default=DEFAULT_ENV)
    p.add_argument('--stage-root', type=Path, default=DEFAULT_STAGE)
    p.add_argument('--mat-source', type=Path, default=DEFAULT_MAT)
    p.add_argument('--release-dir', type=Path, default=DEFAULT_RELEASE)
    p.add_argument('--playlist', default='minervame1A')
    p.add_argument('--tune', choices=('4.4.1', '4.4.2'), default='4.4.1')
    p.add_argument('--signal-definition', choices=('dan', 'dan-either-muon', 'final-state'), default='dan-either-muon')
    p.add_argument('--files-per-job', type=int, default=5)
    p.add_argument('--max-entries', type=int, help='Optional diagnostic limit per file')
    p.add_argument('--memory', default='8GB')
    p.add_argument('--disk', default='60GB')
    p.add_argument('--lifetime', default='4h')
    p.add_argument('--image', default=DEFAULT_IMAGE)
    p.set_defaults(fn=prepare)
    p = sub.add_parser('submit', help='Stage the payload and submit one job per shard')
    p.add_argument('run', type=Path)
    p.add_argument('--dry-run', action='store_true')
    p.set_defaults(fn=submit)
    p = sub.add_parser('fetch', help='Retrieve complete worker results; may be rerun')
    p.add_argument('run', type=Path)
    p.set_defaults(fn=fetch)
    p = sub.add_parser('finalize', help='Merge fetched rates, normalize once, and plot')
    p.add_argument('run', type=Path)
    p.set_defaults(fn=finalize)
    args = parser.parse_args()
    args.fn(args)


if __name__ == '__main__':
    main()
