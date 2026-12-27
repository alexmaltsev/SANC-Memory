"""Run the simulations and generate Figures 7–13, Tables 1–3 and Movies S1–S2."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys
from datetime import datetime

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / 'simulations'
EXT = Path('common_pool_extension')
MODELS = {'minimal': 'Four-component', 'minus3': 'Without three currents', 'full': 'Full model'}


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t' if path.suffix == '.tsv' else ','))


def write(path, header, data):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t' if path.suffix == '.tsv' else ',')
        writer.writerow(header)
        writer.writerows(data)


def inputs(saved):
    """The full run needs code, model inputs and the Table 1 comparison values."""
    for entry in (SOURCE / 'SHA256SUMS.txt').read_text().splitlines():
        digest, name = entry.split('  ', 1)
        p = Path(name)
        if not saved and not (p.suffix in {'.cmd', '.py', '.cpp', '.cu', '.h', '.cellml'}
                              or name in {'reference/example.json', 'Table_1.csv'}):
            continue
        yield p, digest


def prepare(work, saved):
    # A new directory prevents previous simulations from being reused.
    work.mkdir(parents=True, exist_ok=False)
    for p, _ in inputs(saved):
        (work / p).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(SOURCE / p, work / p)
    for folder in ['results', 'checks', 'paired_exchange', EXT / 'results']:
        (work / folder).mkdir(exist_ok=True)


def table1(work, out):
    # The verification script prints one column of recomputed counts per model.
    counts = sp.check_output([sys.executable, '-B', 'verify_table1.py'], cwd=work, text=True)
    columns = [json.loads(line.split(' ', 1)[1]) for line in counts.splitlines()]
    with (work / 'Table_1.csv').open(encoding='utf-8-sig') as f:
        header, *labels = csv.reader(f)
    write(out / 'Table_1.csv', header, zip([r[0] for r in labels], *columns, strict=True))


def table2(work, out):
    tests = work / EXT / 'results'
    trials = rows(tests / 'three_hz.csv')
    two = []
    for code, name in MODELS.items():
        for bias in (['0', '5', '10'] if code == 'full' else ['0']):
            group = [r for r in trials if r['arch'] == code and r['bias'] == bias]
            dormant = [r for r in group if r['dormant'] == '1']
            memory = [r for r in dormant if int(r['post']) >= 2 and int(r['evoked']) > 0]
            two.append([name, 'Reduced gCaL' if bias == '0' else bias + ' pA',
                        len(group), len(dormant), sum(r['every'] == '1' for r in dormant),
                        len(memory), sum(int(r['reset_nsr']) >= 2 for r in memory),
                        sum(int(r['off_post']) >= 2 for r in memory)])
    write(out / 'Table_2.csv', ['Model', 'Intervention', 'Tested', 'Dormant', 'One AP per cycle',
          'Memory', 'After network SR reset', 'Uptake blocked'], two)


def table3(work, out):
    pairs = rows(work / 'paired_exchange/paired_counts.tsv')
    three = []
    for code, name in MODELS.items():
        group = [r for r in pairs if r['model'] == code]
        three.append([name, len(group), *[sum(int(r[k]) >= 2 for r in group)
                      for k in ('network_reset_APs', 'combined_reset_APs', 'transfer_APs')],
                      sum(int(r['transfer_APs']) > int(r['post_APs']) for r in group)])
    write(out / 'Table_3.csv', ['Model', 'Memory', 'Network SR reset', 'Both compartments reset',
          'Transfer', 'More APs after transfer'], three)


def check(saved):
    import numpy, scipy, matplotlib, PIL, skia
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        raise SystemExit('Enable Python assertions for the numerical checks.')
    if os.name != 'nt':
        raise SystemExit('Use Windows with Arial and Arial Bold installed.')
    for font in ('arial.ttf', 'arialbd.ttf'):
        if not (Path('C:/Windows/Fonts') / font).exists():
            raise SystemExit('Missing font ' + font)
    if not shutil.which('ffmpeg') or 'libx264 ' not in sp.check_output(
            ['ffmpeg', '-hide_banner', '-encoders'], text=True):
        raise SystemExit('Install FFmpeg with libx264 and add it to PATH.')
    if not saved:
        vc = os.environ.get('SANC_VCVARS', r'C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat')
        if not Path(vc).is_file():
            raise SystemExit('Set SANC_VCVARS to the path of vcvars64.bat.')
        for cmd in (['nvcc', '--version'], ['nvidia-smi', '-L']):
            sp.run(cmd, check=True)
    for path, expected in inputs(saved):
        with (SOURCE / path).open('rb') as f:
            if hashlib.file_digest(f, 'sha256').hexdigest() != expected:
                raise SystemExit(f'Input differs from the published file: {path}')
    print('Verified input files.', flush=True)


def runner(work, out):
    env = dict(os.environ, SANC_FIGURE_DIR=str(out), PYTHONUTF8='1', PYTHONUNBUFFERED='1')
    env['PATH'] = str(Path(sys.executable).parent) + os.pathsep + env['PATH']

    def run(folder, commands):
        for line in commands.splitlines():
            parts = line.split()
            if not parts:
                continue
            cmd = (['cmd.exe', '/d', '/c', 'call'] if parts[0].endswith('.cmd')
                   else [sys.executable, '-B']) + parts
            print(datetime.now().strftime('%H:%M:%S'), folder, line.strip(), flush=True)
            with (out / 'run.log').open('ab') as log:
                log.write(('\n' + line + '\n').encode())
                log.flush()
                result = sp.run(cmd, cwd=work / folder, env=env, stdout=log, stderr=sp.STDOUT)
            if result.returncode:
                raise RuntimeError(f'{line.strip()} failed. See {out / "run.log"}')

    return run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--saved', action='store_true', help='use published recordings instead of running simulations')
    parser.add_argument('--check', action='store_true', help='check software and input files, then stop')
    parser.add_argument('--output', type=Path, help='new output directory')
    args = parser.parse_args()
    check(args.saved)
    if args.check:
        return
    out = (args.output or ROOT / 'reproductions' / datetime.now().strftime('%Y%m%d-%H%M%S')).resolve()
    out.mkdir(parents=True, exist_ok=False)
    print('Output directory', out, flush=True)
    work = out / 'simulations'
    prepare(work, args.saved)
    run = runner(work, out)
    if not args.saved:
        simulate(work, run)
    run('.', 'verify_exchange.py')
    run('controls', 'summary.py')
    run(EXT, 'verify_recordings.py')
    for export in (table1, table2, table3):
        export(work, out)
    run('.', 'redraw.py')
    run(EXT, 'newfigs.py\nlocal_ach.py\ns1.py render\ns2.py render')
    for n in (1, 2):
        name = f'Movie_S{n}.mp4'
        shutil.move(work / EXT / 'Movies' / name, out / name)
    for pattern, numbers, formats in [
            ('Figure_{}', range(7, 14), ['png', 'tif', 'svg']),
            ('Table_{}', range(1, 4), ['csv']),
            ('Movie_S{}', (1, 2), ['mp4'])]:
        for n in numbers:
            for suffix in formats:
                if not (out / (pattern.format(n) + '.' + suffix)).stat().st_size:
                    raise RuntimeError('Empty output ' + pattern.format(n))
    print('Completed', out, flush=True)


def grid_exports(work, runs):
    """Extract the four recordings directly from the 1-ms CUDA output."""
    import numpy as np
    paired = work / 'paired_exchange'
    def trace(name, offset, intervention=None):
        folder = runs / name
        cases = rows(folder / 'cases.csv')
        i, = [j for j, r in enumerate(cases) if r['key'] == '2667'
              and r.get('intervention') == intervention]
        parts = [np.memmap(folder / f'vm{sec}.bin', '<f4', 'r',
                           shape=(1000, len(cases)))[:, i].copy()
                 for sec in range(offset, offset + 10)]
        end = np.fromfile(folder / 'end.bin', '<f8')[i]
        return np.concatenate([*parts, [end]])
    data = np.column_stack([np.arange(10001), trace('sine_full', 10),
                            trace('change_full', 0, 'reset_SR'), trace('grid_full', 25),
                            trace('change_full', 0, 'transfer_SR')])
    np.savetxt(paired / 'voltage_key2667.tsv', data, delimiter='\t',
               fmt=['%d'] + ['%.8f'] * 4, comments='',
               header='time_ms\tA_stimulated_mV\tB_reset_mV\tC_control_mV\tD_transfer_mV')

    folder = runs / 'matched_ref'
    cases = rows(folder / 'cases.csv')
    idx = [i for arm in ('reference', 'gCaL1.2') for i, r in enumerate(cases) if r['arm'] == arm]
    assert len(idx) == 438
    x = np.fromfile(folder / 'input.bin', '<f8').reshape(33, -1).T[idx]
    p = np.fromfile(folder / 'stim.bin', '<f8').reshape(-1, 12)[idx]
    np.savez_compressed(work / 'controls/sr_check/starting.npz', x=x, p=p,
                        key=[int(cases[i]['key']) for i in idx])


def exchange(work):
    results = work / 'results'
    def index(name):
        return {(r['arch'], r['key']): r for r in rows(results / name)}
    endpoints = index('endpoint_checks.csv')
    adaptive = index('adaptive_controls.csv')
    data = []
    for model in MODELS:
        suffix = '' if model == 'minimal' else '_' + model
        for r in rows(results / f'single_controls{suffix}.csv'):
            key = model, r['key']
            ep, ad = endpoints[key], adaptive[key]
            peak = ep['control_peak_mV']
            data.append([*key, peak, int(float(peak) < -20), r['during'], ep['one_AP_each_cycle'],
                         r['post'], r['network_reset'], r['reset'], r['transfer'], r['delayed'],
                         r['delayed_transfer'], ad['fine_post'], ad['fine_transfer'], ad['post'], ad['transfer']])
    write(work / 'paired_exchange/paired_counts.tsv',
          'model key max_unstimulated_mV control_below_minus20mV drive_APs one_per_cycle post_APs '
          'network_reset_APs combined_reset_APs transfer_APs post_after_250ms transfer_after_250ms '
          'fine_post fine_transfer LSODA_post LSODA_transfer'.split(), data)


def currents(folder):
    selected = {r['key']: r['post'] for r in rows(folder / 'three_hz.csv')
                if r['arch'] == 'full' and r['bias'] == '10' and r['dormant'] == '1'}
    lookup = {(r['key'], r['during'], r['after']): r for r in rows(folder / 'at_offset.csv')
              if float(r['dt']) == .01}
    data = []
    for k in sorted(selected, key=int):
        if (k, '5', '5') in lookup:
            a, b = lookup[k, '5', '10'], lookup[k, '10', '5']
            assert selected[k] == lookup[k, '10', '10']['post']
            data.append([k, 'Both currents', lookup[k, '5', '5']['post'], selected[k],
                         a['post'], b['post'], a['control_APs'], b['control_APs']])
        else:
            data.append([k, '10 pA only', '', selected[k], '', '', '', ''])
    write(folder / 'paired_currents.csv',
          'key dormant_at AP_5_5 AP_10_10 AP_5_10 AP_10_5 control_5_10 control_10_5'.split(), data)



def stages(work, run):
    def copy(*files):
        for name in files:
            shutil.copyfile(work / 'results' / name, work / EXT / name)

    def reference():
        run('.', 'build_reference.cmd\nverify_cell.py\nduration.py\nvolume_example.py adaptive\nvolume_followup.py')
        copy('volume_example_extended.csv')

    def matched():
        run('.', 'matched.py\nmatched_check.py')
        copy('matched_summary.csv')

    def withdrawal():
        run('.', 'withdrawal.py')
        copy('switch_protocol.csv', 'switch_summary.json')

    def holding():
        run(EXT, 'trial.py\nfine_hold.py\nextended.py\nat_offset.py')
        currents(work / EXT / 'results')

    def controls():
        run('controls', 'compile.cmd')
        run('controls/sr_check', 'compile.cmd\nintact.py 100\nrun.py 100\nfine.py 200\nsingle.py 200')

    # The insertion order is the command-line run order.
    return {
        'grid': ([], lambda: run('.', 'run_grid.cmd')),
        'fine': (['grid'], lambda: run('.', 'fine.py minimal')),
        'fine_grid': (['fine'], lambda: run('.', 'fine_grid.py')),
        'fine_controls': (['fine'], lambda: run('.', 'fine_controls.py')),
        'modifiers': (['grid'], lambda: run('.', 'modifiers.py\nmodifier_analysis.py')),
        'matched': (['grid'], matched),
        'volume_grid': (['fine_grid'], lambda: run('.', 'volume_grid.py')),
        'volume_traces': (['matched'], lambda: run('.', 'volume_example.py extract')),
        'reference': (['volume_traces'], reference),
        'generic': ([], lambda: run('.', 'build_generic.cmd')),
        'independent': (['generic', 'grid'], lambda: run('.', 'independent.py')),
        'withdrawal': (['generic', 'grid'], withdrawal),
        'adaptive': (['generic', 'fine_controls'], lambda: run('.', 'boundary_checks.py\nadaptive_controls.py 5')),
        'traces': (['matched'], lambda: grid_exports(work, work / 'runs')),
        'exchange': (['adaptive'], lambda: exchange(work)),
        'solver': ([], lambda: run(EXT, 'compile.cmd')),
        'holding': (['solver', 'withdrawal'], holding),
        'volume': (['solver'], lambda: run(EXT, 'volume3.py')),
        'channels': (['solver', 'withdrawal'], lambda: run(EXT, 'build_iso.py\niso.cmd\niso_scan.py\niso_fine.py')),
        'ach': (['solver'], lambda: run(EXT, 'confirm.py\nsecond.py\ndose.py')),
        'controls': (['traces'], controls),
    }


def simulate(work, run, selected=None):
    plan = stages(work, run)
    done = work / 'checks' / 'completed'
    done.mkdir(exist_ok=True)

    def execute(name):
        marker = done / name
        if marker.exists():
            return
        requirements, action = plan[name]
        for required in requirements:
            execute(required)
        action()
        marker.touch()

    for name in selected or plan:
        execute(name)


if __name__ == '__main__':
    main()
