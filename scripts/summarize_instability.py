"""Read benchmark CSV on stdin and write per-case medians in nanoseconds."""
import csv
import sys
from collections import defaultdict
from statistics import median

samples = defaultdict(list)
existence = {}
variants = {}
cases = {}
for row in csv.DictReader(sys.stdin):
    field, label, name, cache = (row[k] for k in ('field', 'case', 'variant', 'cache'))
    key = field, label.removesuffix('-random')
    result = int(row['witness'])
    assert existence.setdefault(key, result) == result, (key, name)
    samples[field, label, cache, name].append(int(row['ns']))
    variants[name] = None
    cases[field, label] = None

assert len({len(times) for times in samples.values()}) == 1
out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['field', 'case', 'cache', 'witness', *variants])
for field, label in cases:
    for cache in ('cold', 'warm'):
        result = existence[field, label.removesuffix('-random')]
        times = [median(samples[field, label, cache, name]) for name in variants]
        out.writerow([field, label, cache, result, *times])
