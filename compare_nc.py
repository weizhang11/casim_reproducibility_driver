#!/usr/bin/env python3
"""Bit-for-bit comparison of two driver output files.

Every variable's array contents are compared bit for bit, fill values
included.  Differences in dimensions and attributes are listed separately;
the wall-clock timing attributes and the netCDF library properties are
ignored.

Usage:
    python3 compare_nc.py A.nc B.nc [--only PREFIX] [--quiet]

--only member_  compares the member variables alone, which do not depend on
the number of MPI ranks (the domain statistics and domain-mean paths are
sums over ranks and can change in the last bits).

Exit status: 0 if every compared array is identical, 1 if not, 2 if a file
cannot be read.
"""
import argparse
import sys

import numpy as np
from netCDF4 import Dataset

IGNORED_ATTRS = {'_NCProperties', 'wall_time_total_s', 'wall_time_casim_s',
                 'wall_time_perstep_s', 'casim_fraction_pct'}


def raw(var):
    """Array exactly as stored: no masking or scaling."""
    var.set_auto_maskandscale(False)
    return np.asarray(var[...])


def attrs(obj):
    return {k: obj.getncattr(k) for k in obj.ncattrs() if k not in IGNORED_ATTRS}


def attr_diffs(where, a, b):
    out = []
    for k in sorted(set(a) | set(b)):
        if k not in b:
            out.append(f'{where}: attribute {k} only in A')
        elif k not in a:
            out.append(f'{where}: attribute {k} only in B')
        elif not np.array_equal(np.asarray(a[k]), np.asarray(b[k])):
            out.append(f'{where}: attribute {k} differs: {a[k]!r} / {b[k]!r}')
    return out


def compare_arrays(name, a, b):
    """None if identical, else a one-line description of the difference."""
    if a.dtype != b.dtype or a.shape != b.shape:
        return f'{a.dtype}{a.shape} / {b.dtype}{b.shape}'
    if a.tobytes() == b.tobytes():
        return None
    bits = f'u{a.dtype.itemsize}'
    differ = a.view(bits) != b.view(bits)
    dmax = np.max(np.abs(a[differ].astype(float) - b[differ].astype(float)))
    return f'{differ.sum()} of {differ.size} values differ, max |A - B| = {dmax:.3e}'


def main():
    p = argparse.ArgumentParser(description='Bit-for-bit comparison of two driver outputs.')
    p.add_argument('a', help='first file (A)')
    p.add_argument('b', help='second file (B)')
    p.add_argument('--only', default='', metavar='PREFIX',
                   help='compare only the variables whose names start with PREFIX')
    p.add_argument('--quiet', action='store_true', help='print differences and the summary only')
    args = p.parse_args()
    try:
        fa, fb = Dataset(args.a), Dataset(args.b)
    except OSError as e:
        print(f'ERROR: {e}', file=sys.stderr)
        return 2

    va = [v for v in fa.variables if v.startswith(args.only)]
    vb = [v for v in fb.variables if v.startswith(args.only)]
    n_same = n_diff = 0
    for name in va:
        if name not in vb:
            print(f'{name}: only in A')
            n_diff += 1
            continue
        msg = compare_arrays(name, raw(fa[name]), raw(fb[name]))
        if msg is None:
            n_same += 1
            if not args.quiet:
                print(f'{name}: identical')
        else:
            n_diff += 1
            print(f'{name}: DIFFERENT, {msg}')
    for name in vb:
        if name not in va:
            print(f'{name}: only in B')
            n_diff += 1

    meta = []
    if not args.only:
        da = {d: len(fa.dimensions[d]) for d in fa.dimensions}
        db = {d: len(fb.dimensions[d]) for d in fb.dimensions}
        if da != db:
            meta.append(f'dimensions differ: {da} / {db}')
        meta += attr_diffs('global', attrs(fa), attrs(fb))
    for name in va:
        if name in vb:
            meta += attr_diffs(name, attrs(fa[name]), attrs(fb[name]))
    for line in meta:
        print('metadata: ' + line)

    print(f'arrays: {n_same} identical, {n_diff} different; metadata differences: {len(meta)}')
    return 1 if n_diff else 0


if __name__ == '__main__':
    sys.exit(main())
