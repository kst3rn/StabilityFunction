"""Read small, large, parts, line and pencil CSVs in this order. Write tables in cwd."""
from collections import defaultdict
import csv
from statistics import median
import sys


def load(paths, keys, method, count):
    data = defaultdict(lambda: defaultdict(list))
    for path in paths:
        with open(path) as src:
            for row in csv.DictReader(src):
                key = tuple(row[k] for k in keys.split())
                data[key][row[method]].append(int(row['ns']))
    for values in data.values():
        assert all(len(times) == count for times in values.values())
    return {k: {v: median(t) for v, t in group.items()} for k, group in data.items()}


def table(path, keys, rows, base):
    with open(path, 'w') as dst:
        out = csv.writer(dst, lineterminator='\n')
        out.writerow([*keys.split(), 'inputs', 'variant', 'ms', 'speedup'])
        for key, group in rows.items():
            names = sorted(group[0])
            assert all(sorted(g) == names for g in group)
            totals = {n: sum(g[n] for g in group) for n in names}
            for name in names:
                out.writerow([*key, len(group), name, f'{totals[name]/1e6:.7f}',
                              f'{totals[base]/totals[name]:.4f}'])


grid = load(sys.argv[1:3], 'field case degree cache witness', 'variant', 3)
assert len(grid) == 390 and all(len(g) == 11 for g in grid.values())
table('cases.csv', 'field case degree cache witness', {k: [g] for k, g in grid.items()}, 'R')
summary = defaultdict(list)
strategies = defaultdict(list)
for (field, label, degree, cache, witness), group in grid.items():
    family = label.removesuffix('-random')
    for axis, value in [('all', 'all'), ('field', field), ('degree', degree), ('family', family)]:
        summary[axis, value, cache].append(group)
        if int(degree) >= 6:
            strategies[axis, value, cache].append({n: group[n] for n in ('LI', 'LI2', 'LIH', 'LIA')})
table('totals.csv', 'axis value cache', summary, 'R')
table('strategies.csv', 'axis value cache', strategies, 'LI')
for path, keys, method, base, dest in [
        (sys.argv[3], 'degree bits actual_bits family', 'method', 'full', 'decomposition.csv'),
        (sys.argv[4], 'degree case cache witness', 'variant', 'R', 'heavy-line.csv'),
        (sys.argv[5], 'degree case cache witness', 'variant', 'R', 'pencil.csv')]:
    data = load([path], keys, method, 4)
    assert len(data) == (45 if base == 'full' else 30)
    assert all(len(g) == 2 for g in data.values())
    table(dest, keys, {k: [g] for k, g in data.items()}, base)

with open('breakdown.md', 'w') as dst:
    print('# Matched timing breakdown\n', file=dst)
    print('Each cell gives total milliseconds and speedup relative to R. '
          'See the [method and switch definitions](README.md).', file=dst)
    for axis in ('field', 'degree', 'family'):
        for cache in ('cold', 'warm'):
            print(f'\n## {axis.title()}, {cache}\n', file=dst)
            names = ['R', '-', 'L', 'I', 'H', 'LI', 'LH', 'IH', 'LIH']
            print('| Group | N | ' + ' | '.join(names) + ' |', file=dst)
            print('|---'*(2+len(names))+'|', file=dst)
            for (dim, label, mode), groups in summary.items():
                if dim != axis or mode != cache:
                    continue
                totals = {n: sum(g[n] for g in groups) for n in names}
                cells = [f"{totals[n]/1e6:.3f} ({totals['R']/totals[n]:.2f}×)" for n in names]
                print(f'| {label} | {len(groups)} | ' + ' | '.join(cells) + ' |', file=dst)
