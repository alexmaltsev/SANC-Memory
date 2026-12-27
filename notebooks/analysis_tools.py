from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

def rows(path, sep=','):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter=sep))

blue, green, orange = '#1249b9', '#00834f', '#d75c10'
plt.rcParams.update({'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.grid':True, 'grid.alpha':0.2, 'axes.axisbelow':True,
                     'figure.figsize':(9, 3.3), 'figure.dpi':110})

def crossings(time_ms, voltage):
    # Interpolate upward crossings of 0 mV and retain events at least 100 ms apart.
    indices = np.flatnonzero((voltage[:-1] <= 0) & (voltage[1:] > 0))
    times = []
    for i in indices:
        fraction = -voltage[i] / (voltage[i+1] - voltage[i])
        t = time_ms[i] + fraction * (time_ms[i+1] - time_ms[i])
        if not times or t - times[-1] >= 100:
            times.append(t)
    return np.array(times)

from IPython.display import Markdown, display

model_names = {'minimal':'Four components', 'minus3':'Three currents excluded', 'full':'Full model'}

def table(headers, values):
    def line(row):
        return '| ' + ' | '.join(map(str,row)) + ' |'
    display(Markdown('\n'.join([line(headers), line(['---']*len(headers)), *map(line, values)])))


# Each notebook runs only its own experiments and the steps that supply its inputs.
import sys
from contextlib import redirect_stdout
from io import StringIO
import hashlib
import shutil

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
import reproduce as workflow

steps = {
    'parameter_search': ['adaptive', 'independent', 'modifiers'],
    'induced_dormancy': ['withdrawal'],
    'holding_current': ['holding'],
    'sr_exchange': ['exchange', 'traces', 'reference'],
    'sr_volume': ['volume_grid', 'volume'],
    'calcium_channels': ['volume_grid', 'channels', 'controls', 'holding'],
    'local_ach': ['ach'],
}


class Study:
    def __init__(self, name, source):
        self.name = name
        self.source = source
        self.fresh = source == 'simulate'
        # Give each revision its own working files. Never write into the published data.
        signature = hashlib.sha256((workflow.SOURCE / 'SHA256SUMS.txt').read_bytes()
                                   + Path(workflow.__file__).read_bytes()).hexdigest()[:10]
        base = root / 'reproductions' / 'notebooks' / signature
        if source in ('published', 'simulate'):
            self.out = base / source
            self.sim = self.out / 'simulations'
        else:
            run = Path(source).expanduser()
            if not run.is_absolute():
                run = root / run
            if not (run / 'Table_3.csv').is_file() or not (run / 'Movie_S2.mp4').is_file():
                raise ValueError('Choose a completed reproduction folder.')
            self.out = base / ('analysis-' + hashlib.sha256(str(run).encode()).hexdigest()[:10])
            self.sim = self.out / 'simulations'
            self.out.mkdir(parents=True, exist_ok=True)
            if not self.sim.exists():
                shutil.copytree(run / 'simulations', self.sim, ignore=shutil.ignore_patterns(
                    'runs', 'build', 'adaptive_progress', '*.exe', '*.dll', '*.obj'))
        self.results = self.sim / 'results'
        self.tests = self.sim / workflow.EXT / 'results'
        self._run = workflow.runner(self.sim, self.out)

    def run(self):
        self.out.mkdir(parents=True, exist_ok=True)
        if not self.sim.exists():
            workflow.prepare(self.sim, saved=not self.fresh)
        if self.fresh:
            print('Using simulations in', self.out.relative_to(root).as_posix())
            workflow.simulate(self.sim, self._run, steps[self.name])
        elif self.source == 'published':
            print('Using the published recordings.')
        else:
            print('Using the completed run in', self.source)
        # Prepare the source data needed by the inline plots.
        with redirect_stdout(StringIO()):
            if self.name == 'local_ach':
                self._run(workflow.EXT, 'verify_recordings.py ach\nlocal_ach.py')
            elif self.name == 'calcium_channels':
                self._run(workflow.EXT, 'verify_recordings.py channels\nnewfigs.py 12')
                self._run('controls', 'summary.py')
            elif self.name == 'holding_current':
                self._run(workflow.EXT, 'verify_recordings.py holding')
            elif self.name == 'sr_exchange':
                self._run('.', 'verify_exchange.py')

    def export(self):
        # Use the manuscript plotting scripts for the high-resolution files.
        with redirect_stdout(StringIO()):
            if self.name == 'parameter_search':
                workflow.table1(self.sim, self.out)
                self._run(workflow.EXT, 'newfigs.py 7')
            elif self.name == 'induced_dormancy':
                self._run('.', 'redraw.py Figure_8')
            elif self.name == 'holding_current':
                workflow.table2(self.sim, self.out)
                self._run(workflow.EXT, 'newfigs.py 9')
            elif self.name == 'sr_exchange':
                workflow.table3(self.sim, self.out)
                self._run('.', 'redraw.py Figure_10 Figure_11')
        print('See reproductions/notebooks for the exported files.')

    def movie(self, number):
        self._run(workflow.EXT, f's{number}.py render')
        name = f'Movie_S{number}.mp4'
        (self.sim / workflow.EXT / 'Movies' / name).replace(self.out / name)
        print('Saved', name)
