"""Correlate each group's column (30 values) of the non-reproduced columns with every 30-draw
window of the first 200,000 draws of NumPy RandomState(42): standard normal (even and odd
alignment) and uniform. Prints the best |r| per column; writes seed42_window_search.txt.
Run from the repository root: python screen/seed42_window_search.py"""
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

HERE = Path(__file__).resolve().parent
cols = {}
for f in sorted(HERE.glob('in_group_*.csv')):   # each group's column, 30 values
    lines = f.read_text().splitlines()
    for i, n in enumerate(lines[0].split(',')):
        cols[n] = np.array([float(r.split(',')[i]) for r in lines[1:] if r.split(',')[i] != ''])

N = 200000
streams = {'normal': np.random.RandomState(42).standard_normal(N)}
rs = np.random.RandomState(42)
rs.random_sample()
streams['normal_odd'] = rs.standard_normal(N)
streams['uniform'] = np.random.RandomState(42).random_sample(N)

out, best = [], 0.0
for sname, s in streams.items():
    W = sliding_window_view(s, 30)
    W = W - W.mean(1, keepdims=True)
    W = W / np.linalg.norm(W, axis=1, keepdims=True)
    for c, v in cols.items():
        v = (v - v.mean()) / np.linalg.norm(v - v.mean())
        r = W @ v
        k = int(np.argmax(np.abs(r)))
        best = max(best, abs(r[k]))
        out.append(f'{sname:<11} {c:<22} best window starts at draw {k:>6}: r = {r[k]:+.4f}')
out.append(f'largest |r| over all columns and streams: {best:.4f} (1.0000 would be a match)')
(HERE / 'seed42_window_search.txt').write_text('\n'.join(out) + '\n')
print(out[-1])
