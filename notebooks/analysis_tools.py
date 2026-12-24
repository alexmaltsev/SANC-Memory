from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

root = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p / 'simulations' / 'Table_1.csv').exists())
sim = root / 'simulations'
results = sim / 'results'
tests = sim / 'common_pool_extension' / 'results'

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
