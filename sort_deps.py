#!/usr/bin/env python3
"""
Topological sort of Fortran source files based on MODULE/USE dependencies.

Usage:
  python3 sort_deps.py <dir> [<dir> ...]

Scans every .F90 file (case-insensitive) recursively under each directory,
builds a dependency graph from MODULE and USE declarations, and writes the
sorted absolute file paths one per line to stdout.  Feeding these paths to
the compiler in order guarantees that every .mod file is written before any
file that USEs it.

Only modules defined within the scanned directories create dependency edges;
external modules (mpi, netcdf, etc.) are silently ignored.
"""
import os
import re
import sys
from collections import defaultdict, deque


def scan(path):
    """Return (provides, requires): sets of lower-case module names."""
    provides, requires = set(), set()
    try:
        with open(path, errors='replace') as fh:
            for raw in fh:
                line = raw.strip().lower()
                # MODULE name, but not MODULE PROCEDURE or END MODULE
                m = re.match(r'^module\s+(\w+)\b', line)
                if m and not line.startswith(('module procedure', 'end module')):
                    provides.add(m.group(1))
                # USE name  or  USE name, ONLY: ...
                m = re.match(r'^use\s+(\w+)\b', line)
                if m:
                    requires.add(m.group(1))
    except OSError:
        pass
    return provides, requires


def collect_files(dirs):
    """Return a deduplicated list of .F90 absolute paths from all dirs."""
    seen, files = set(), []
    for d in dirs:
        for root, _, fnames in os.walk(d):
            for fn in sorted(fnames):           # sorted for determinism
                if fn.lower().endswith('.f90'):
                    path = os.path.abspath(os.path.join(root, fn))
                    if path not in seen:
                        seen.add(path)
                        files.append(path)
    return files


def topo_sort(files):
    info = {f: scan(f) for f in files}

    # module name -> the one file in our tree that defines it
    mod_file = {}
    for f, (provides, _) in info.items():
        for mod in provides:
            if mod in mod_file:
                print(f'sort_deps.py: WARNING: module {mod!r} defined in both '
                      f'{mod_file[mod]} and {f}', file=sys.stderr)
            mod_file[mod] = f

    # dep_of[f] = set of in-tree files that f must follow (i.e., f USEs them)
    dep_of = {f: set() for f in files}
    for f, (_, requires) in info.items():
        for mod in requires:
            provider = mod_file.get(mod)
            if provider and provider != f:
                dep_of[f].add(provider)

    # rdeps[a] = files that cannot be compiled until 'a' is done
    rdeps = defaultdict(set)
    for f, deps in dep_of.items():
        for d in deps:
            rdeps[d].add(f)

    # Kahn's algorithm, ties broken by path name for reproducibility
    in_deg = {f: len(dep_of[f]) for f in files}
    queue  = deque(sorted(f for f in files if in_deg[f] == 0))
    order  = []

    while queue:
        f = queue.popleft()
        order.append(f)
        for dependent in sorted(rdeps[f]):
            in_deg[dependent] -= 1
            if in_deg[dependent] == 0:
                queue.append(dependent)

    if len(order) != len(files):
        remaining = [f for f in files if f not in set(order)]
        print('sort_deps.py: WARNING: possible circular dependency, '
              'appending unsorted files:', file=sys.stderr)
        for f in remaining:
            print(f'  {f}', file=sys.stderr)
        order.extend(remaining)

    return order


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(f'Usage: {sys.argv[0]} <dir> [<dir> ...]', file=sys.stderr)
        sys.exit(1)
    for path in topo_sort(collect_files(sys.argv[1:])):
        print(path)
