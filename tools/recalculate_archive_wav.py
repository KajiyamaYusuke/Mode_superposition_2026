"""Sequential 1.5-second WAV regeneration; --execute starts the simulations."""
import argparse
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import wave

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / 'analysis_runs/manual_run_archive'
INPUT_KEYS = {'leftfrequencyfile': 'left_frequency', 'rightfrequencyfile': 'right_frequency',
              'leftmodefile': 'left_mode_vtu', 'rightmodefile': 'right_mode_vtu',
              'leftsurfacenasfile': 'left_surface_nas', 'rightsurfacenasfile': 'right_surface_nas'}


def wav_check(path, steps, dt):
    with wave.open(str(path), 'rb') as wav:
        assert wav.getnchannels() == 1 and wav.getsampwidth() == 2, f'Unexpected PCM format: {path}'
        assert wav.getframerate() == round(1 / dt), f'Wrong sample rate: {path}'
        assert wav.getnframes() == steps, f'Wrong sample count: {path}'
        assert math.isclose(steps / wav.getframerate(), 1.5, abs_tol=1e-10), f'Wrong duration: {path}'
        data = wav.readframes(steps)
        assert len(data) == steps * 2 and any(data), f'Empty/zero/truncated WAV: {path}'


def prepare():
    binary = ROOT / 'build/simulation'
    assert binary.is_file() and os.access(binary, os.X_OK), 'Missing executable'
    threads = int(subprocess.check_output(['nproc'], text=True).strip())
    cases = []
    for hundredths in range(10, 101, 5):
        short = f'r{hundredths // 100}p{hundredths % 100:02d}_P900'
        candidates = list(ARCHIVE.glob(short + '_*')) + ([ARCHIVE / short] if (ARCHIVE / short).exists() else [])
        if hundredths == 100:
            candidates += list(ARCHIVE.glob('r1_P900_*'))
        candidates = [p for p in candidates if p.is_dir()]
        assert len(candidates) == 1, f'Ambiguous/missing case: {short}: {candidates}'
        run = candidates[0]
        assert run.name == short or not (ARCHIVE / short).exists(), f'Rename collision: {short}'
        params = run / 'snapshot/txt/params_used.txt'
        manifest = dict(line.split(' = ', 1) for line in (run / 'snapshot/txt/manifest.txt').read_text().splitlines() if ' = ' in line)
        lines = params.read_text().splitlines(keepends=True)
        active = [i for i, line in enumerate(lines) if line.strip() and not line.lstrip().startswith('#')]
        dt = float(lines[active[4]])
        steps = round(1.5 / dt)
        assert dt > 0 and math.isclose(steps * dt, 1.5, abs_tol=1e-12)
        assert float(lines[active[15]]) == 900, f'Pressure mismatch: {run}'
        assert float(manifest['dt_s']) == dt
        original_parent = Path(manifest['parameter_file'].strip('"')).parent
        resolved = set()
        for i in active[23:]:
            if '=' not in lines[i]:
                continue
            key, value = lines[i].strip().split('=', 1)
            key = re.sub('[_-]', '', key.strip().lower())
            if key in INPUT_KEYS:
                assert key not in resolved, f'Duplicate input: {key}'
                source = (original_parent / value.strip()).resolve()
                recorded = Path(manifest[INPUT_KEYS[key]]).resolve()
                assert source == recorded and source.is_file(), f'Input mismatch/missing: {source}'
                lines[i] = lines[i].split('=', 1)[0] + '= ' + str(source) + '\n'
                resolved.add(key)
        assert resolved == set(INPUT_KEYS), f'Incomplete model inputs: {run}'
        # Confirm the body-ratio mapping from the archived model filenames.
        right = Path(manifest['right_frequency']).stem
        expected = 'b' + format(12 * hundredths / 100, 'g').replace('.', 'p') + 'c3'
        assert right == expected or (hundredths == 100 and manifest['right_frequency'] == manifest['left_frequency']), f'Body ratio mismatch: {run}: {right} != {expected}'
        lines[active[2]] = str(steps) + '\n'
        lines = [line for line in lines if not (line.strip() and not line.lstrip().startswith('#') and '=' in line and re.sub('[_-]', '', line.split('=', 1)[0].strip().lower()) == 'writedeformationvtu')]
        text = ''.join(lines).rstrip() + '\nwriteDeformationVtu = 0\n'
        dest = run / 'snapshot/wav/test_sound_1p5s.wav'
        if dest.exists():
            wav_check(dest, steps, dt)
        print(f'{hundredths/100:.2f}: {run.name} -> {short}; dt={dt:g}, nstep={steps}', flush=True)
        cases.append((run, short, text, steps, dt, dest))
    print(f'Preflight OK: {len(cases)} cases, {threads} OpenMP threads, VTU disabled.', flush=True)
    return binary, threads, cases


def execute(binary, threads, cases):
    for index, (run, short, text, steps, dt, dest) in enumerate(cases, 1):
        if dest.exists():
            print(f'[{index}/19] verified existing WAV: {short}', flush=True)
            continue
        work = Path(tempfile.mkdtemp(prefix=f'wav_1p5s_{short}_', dir='/tmp'))
        param = work / 'params.txt'
        param.write_text(text)
        out = work / 'output'
        env = dict(os.environ, OMP_NUM_THREADS=str(threads), SIMULATION_RUN_DIR=str(out))
        print(f'[{index}/19] running {short}; temporary files: {work}', flush=True)
        with (work / 'simulation.log').open('w') as log:
            result = subprocess.run([str(binary), str(param)], cwd=ROOT / 'build', env=env, stdout=log, stderr=subprocess.STDOUT)
        assert result.returncode == 0, f'{short}: solver exit {result.returncode}; see {work}/simulation.log'
        assert 'write_deformation_vtu = 0' in (out / 'txt/manifest.txt').read_text(), f'VTU setting not honored: {work}'
        assert not list(out.rglob('*.vtu')), f'Unexpected VTU output: {work}'
        source = out / 'wav/test_sound.wav'
        wav_check(source, steps, dt)
        dest.parent.mkdir(exist_ok=True)
        with source.open('rb') as src, dest.open('xb') as dst:
            shutil.copyfileobj(src, dst)
        wav_check(dest, steps, dt)
        assert source.read_bytes() == dest.read_bytes(), f'Copy mismatch: {dest}'
        shutil.rmtree(work)
        print(f'[{index}/19] saved {short}: 1.5 s, {round(1/dt)} Hz, {steps} samples', flush=True)
    # Validate the entire batch before any directory is renamed.
    for run, short, text, steps, dt, dest in cases:
        wav_check(dest, steps, dt)
        assert run.name == short or not (ARCHIVE / short).exists()
    replacements = {run.name: short for run, short, *_ in cases if run.name != short}
    # Current analysis inputs, usage examples, and archive index contain paths.
    # Archived snapshot contents and historical analysis results are preserved.
    edits = {}
    paths = [ARCHIVE / 'summary.csv']
    for folder in ('configs', 'tools', 'docs', 'tests'):
        paths.extend(p for p in (ROOT / folder).rglob('*') if p.is_file() and p.suffix in {'.py', '.md', '.csv', '.example', '.json'})
    for path in paths:
        original = path.read_bytes()
        changed = original
        for old, new in replacements.items():
            changed = changed.replace(old.encode(), new.encode())
        if changed != original:
            assert os.access(path, os.W_OK), f'Reference not writable: {path}'
            edits[path] = changed
    for run, short, *_ in cases:
        if run.name != short:
            run.rename(ARCHIVE / short)
    for path, changed in edits.items():
        path.write_bytes(changed)
    for old, new in replacements.items():
        row = ARCHIVE / new / 'summary_row.csv'
        if row.is_file():
            row.write_bytes(row.read_bytes().replace(old.encode(), new.encode()))
    for run, short, text, steps, dt, dest in cases:
        wav_check(ARCHIVE / short / 'snapshot/wav/test_sound_1p5s.wav', steps, dt)
    print(f'COMPLETE: 19 WAVs verified; 19 directories simplified; {len(edits)} path-reference files updated.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args()
    try:
        prepared = prepare()
        if args.execute:
            execute(*prepared)
    except Exception as exc:
        raise SystemExit(f'STOPPED: {exc}')
