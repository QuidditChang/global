"""Prepare a verified PICES restart, in a new run or the original directory.

The LSF supplies the source directory explicitly. The newest collectively
complete checkpoint is selected, or --step selects one without falling back.
Hard links on the same filesystem preserve inputs if the old dated tree expires.
The solver still verifies payload/state hashes and every physics field on MPI.
"""
import argparse
import configparser
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil

SOURCES = {'43d530bde585b49e3dec2ab22cdb2d62e89f9af1',
           '6a8401420be67b7f280b885e185bd049e711c4c7'}
SUFFIXES = ('', '.pices.json', '.pices.manifest', '.pices.state')


def config(path):
    c = configparser.ConfigParser(interpolation=None)
    with Path(path).open() as f:
        c.read_file(f)
    return c


def checkpoint_set(source, step, ranks, expected_schema=5):
    files, hashes, manifests, commits, times = [], [], [], set(), set()
    for rank in range(ranks):
        prefix = source / 'DATA' / str(rank) / ('global.chkpt.%d.%d' % (rank, step))
        group = [Path(str(prefix) + suffix) for suffix in SUFFIXES]
        if any(not p.is_file() or p.stat().st_size == 0 for p in group):
            raise ValueError('Incomplete checkpoint step=%d rank=%d' % (step, rank))
        raw = group[1].read_bytes()
        meta = json.loads(raw)
        expected_identity = dict(magic='CITCOMS_EBA_PICES', schema=expected_schema,
                                 rank=rank, step=step, mpi_size=ranks, phase='accepted')
        mismatch = {key: dict(expected=value, actual=meta.get(key))
                    for key, value in expected_identity.items() if meta.get(key) != value}
        if mismatch:
            raise ValueError('Invalid checkpoint identity: %s: %s' % (group[1], mismatch))
        commits.add(meta['solver_commit'])
        times.add((meta['time'], meta['dt'], meta['total_timesteps']))
        hashes.append(hashlib.sha256(raw).hexdigest().encode() + b'\0')
        manifests.append(json.loads(group[2].read_text()))
        files.extend(group)
    if len(commits) != 1 or not commits <= SOURCES or len(times) != 1:
        raise ValueError('Unaudited solver commit or inconsistent checkpoint clocks')
    digest = hashlib.sha256(b''.join(hashes)).hexdigest()
    expected = dict(magic='CITCOMS_EBA_PICES_COMPLETE', schema=1,
                    mpi_size=ranks, metadata_set_sha256=digest)
    if any(m != expected for m in manifests):
        raise ValueError('Collective checkpoint manifest mismatch at step %d' % step)
    return files, commits.pop()


def select(source, ranks, step=None, expected_schema=5):
    if step is not None:
        if step <= 0:
            raise ValueError('Restart step must be positive')
        files, commit = checkpoint_set(source, step, ranks, expected_schema=expected_schema)
        return step, files, commit
    steps = sorted((int(p.name.split('.')[-3]) for p in
                    (source / 'DATA/0').glob('global.chkpt.0.*.pices.manifest')
                    if re.fullmatch(r'global\.chkpt\.0\.[1-9][0-9]*\.pices\.manifest', p.name)), reverse=True)
    if not steps:
        raise ValueError('No positive completed checkpoint under ' + str(source))
    for candidate in steps:
        # Only an incomplete publication may fall back to an earlier set.
        try:
            files, commit = checkpoint_set(source, candidate, ranks, expected_schema=expected_schema)
            return candidate, files, commit
        except ValueError as e:
            if not str(e).startswith('Incomplete checkpoint'):
                raise
            print('SKIP ' + str(e), flush=True)
    raise ValueError('No collectively complete checkpoint')


def rewrite(text, overrides):
    section, seen, output = '', set(), []
    for line in text.splitlines():
        match = re.match(r'\s*\[([^]]+)\]', line)
        if match:
            section = match.group(1)
        match = re.match(r'\s*([^#;\s][^=]*?)\s*=', line)
        key = (section, match.group(1).strip().lower()) if match else None
        if key in overrides:
            if key in seen:
                raise ValueError('Duplicate config key: ' + repr(key))
            line = key[1] + ' = ' + str(overrides[key])
            seen.add(key)
        output.append(line)
    if seen != set(overrides):
        raise ValueError('Missing config keys: ' + repr(set(overrides) - seen))
    return '\n'.join(output) + '\n'


def resume_online(root, step, text):
    """Keep completed history; replay post-checkpoint outputs on fresh notices."""
    control = root / 'PostProc/Online'
    control.mkdir(parents=True, exist_ok=True)
    state_path = control / 'state.json'
    state = json.loads(state_path.read_text()) if state_path.exists() else {}
    def retained(key):
        return int(key.split(':', 1)[0]) <= step
    state.update(version=1, config_sha256=hashlib.sha256(text.encode()).hexdigest(),
                 done=[k for k in state.get('done', []) if retained(k)],
                 failed={k: v for k, v in state.get('failed', {}).items() if retained(k)},
                 resume_from_step=step)
    state.pop('gifs', None)
    state_path.write_text(json.dumps(state, indent=2) + '\n')
    for name in ('launch.json', 'solver.finished.json', 'result.json'):
        path = control / name
        if path.exists():
            path.unlink()
    for path in (control / 'ready').glob('*.json'):
        if int(path.stem) > step:
            path.unlink()


def prepare(source, root, template, ranks=384, step=None, in_place=False, expected_schema=5):
    source, root = Path(source).resolve(strict=True), Path(os.path.abspath(str(root)))
    template = Path(template)
    if in_place and root.resolve() != source:
        raise ValueError('--in-place requires the original run directory')
    if not in_place and (root / 'input.cfg').exists():
        raise ValueError('Refusing initialized destination: ' + str(root))
    old, wanted = config(source / 'input.cfg'), config(template)
    if old.get('CitcomS.solver.tsolver', 'pices_projection') != 'lumped':
        raise ValueError('This transition only supports the production lumped projection')
    cfl = wanted.getfloat('CitcomS.solver.tsolver', 'pices_cfl', fallback=None)
    if cfl is not None and (not math.isfinite(cfl) or not 0 < cfl <= 0.5):
        raise ValueError('pices_cfl must be finite and in (0, 0.5]')
    step, checkpoints, commit = select(source, ranks, step, expected_schema=expected_schema)
    if step >= wanted.getint('CitcomS', 'steps'):
        raise ValueError('Checkpoint already reached configured step limit')
    # Validate checkpoint and inputs before writing the restart configuration.
    links = [(p, root / 'Restart' / p.parent.name / p.name) for p in checkpoints]
    for rank in range(ranks):
        coord = source / 'DATA' / str(rank) / ('global.coord.%d' % rank)
        if not coord.is_file():
            prior = old.get('CitcomS.solver', 'datadir_old').replace('%RANK', str(rank))
            prior = Path(prior)
            if not prior.is_absolute():
                prior = source / prior
            if '%RANK' not in old.get('CitcomS.solver', 'datadir_old'):
                prior = prior / str(rank)
            coord = prior / ('global.coord.%d' % rank)
        if not coord.is_file() or not coord.stat().st_size:
            raise ValueError('Missing restart coordinate: ' + str(coord))
        links.append((coord, root / 'Restart' / str(rank) / coord.name))
    small = []
    for section, key, name in [('CitcomS.solver.param', 'refstate_file', 'refstate_EBA.txt'),
                               ('CitcomS.solver.mesher', 'coor_file', 'GLB.coor.global.dat')]:
        # Locate exact sections below; source templates have varied placement.
        matches = [(sec, old.get(sec, key)) for sec in old.sections() if old.has_option(sec, key)]
        if len(matches) != 1:
            raise ValueError('Ambiguous/missing input ' + key)
        section, value = matches[0]
        path = Path(value)
        if not path.is_absolute():
            path = source / path
        small.append((path, root / name, section, key))
    for name in ['Inca_plateau_15Ma_v5.xy', 'Nazca_ridge_15Ma_v2.xy', 'Juan_Fernandez_Ridge_15Ma_v2.xy']:
        small.append((source / name, root / name, None, None))
    if in_place:
        links = []  # Read the verified checkpoints directly from DATA.
    root.mkdir(parents=True, exist_ok=True)
    for src, dst in links:
        if src.stat().st_dev != root.stat().st_dev:
            raise ValueError('Checkpoint hard links require the same filesystem: ' + str(src))
        if dst.exists():
            raise ValueError('Destination already exists: ' + str(dst))
    for src, _, _, _ in small:
        if not src.is_file() or not src.stat().st_size:
            raise ValueError('Missing source input: ' + str(src))
    for src, dst in links:
        dst.parent.mkdir(parents=True, exist_ok=True)
        os.link(str(src), str(dst))
    for src, dst, _, _ in small:
        if src.resolve() != dst.resolve():
            shutil.copyfile(str(src), str(dst))
    (root / 'DATA').mkdir(exist_ok=True)
    overrides = {
        ('CitcomS', 'steps'): wanted.get('CitcomS', 'steps'),
        ('CitcomS.job', 'name'): root.name,
        ('CitcomS.job', 'walltime'): wanted.get('CitcomS.job', 'walltime'),
        ('CitcomS.solver', 'datadir'): str(root / 'DATA/%RANK'),
        ('CitcomS.solver', 'datadir_old'): str(root / ('DATA/%RANK' if in_place else 'Restart/%RANK')),
        ('CitcomS.solver.ic', 'restart'): 'on',
        ('CitcomS.solver.ic', 'solution_cycles_init'): str(step),
        ('CitcomS.solver.ic', 'zero_elapsed_time'): 'off',
    }
    for _, dst, section, key in small:
        if section:
            overrides[section, key] = dst.name
    original = (source / 'input.cfg').read_text()
    if cfl is not None:
        section = 'CitcomS.solver.tsolver'
        if not old.has_option(section, 'pices_cfl'):
            original = re.sub(r'(?m)^(\s*\[CitcomS\.solver\.tsolver\]\s*)$',
                              r'\1\npices_cfl = 0.24', original, count=1)
        overrides[section, 'pices_cfl'] = str(cfl)
    text = rewrite(original, overrides)
    record = dict(source=str(source), step=step, solver_commit=commit,
                  ranks=ranks, operator_transition='retain_grid_zero_increment_v1',
                  checkpoint_and_coordinate_storage=('original_DATA' if in_place else 'same_filesystem_hardlinks'),
                  physics_configuration='copied_from_source_input_cfg',
                  checkpoint_hash_verification='solver_MPI_preflight')
    if cfl is not None:
        record['pices_cfl'] = cfl
        record['timestep_transition'] = 'element_local_cfl_v1'
    (root / 'restart_manifest.json').write_text(json.dumps(record, indent=2) + '\n')
    (root / 'restart_source_commit.txt').write_text(commit + '\n')
    (root / 'input.cfg').write_text(text)
    if in_place:
        resume_online(root, step, text)
    print(json.dumps(record, indent=2), flush=True)
    return record


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', required=True, type=Path)
    p.add_argument('--run-root', required=True, type=Path)
    p.add_argument('--template', required=True, type=Path)
    p.add_argument('--step', type=int)
    p.add_argument('--in-place', action='store_true')
    args = p.parse_args()
    prepare(args.source, args.run_root, args.template, step=args.step, in_place=args.in_place)
