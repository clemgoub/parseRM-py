#!/usr/bin/env python3
"""
Compare two directories of parseRM output files (*.tab).

Rows are sorted before comparison, because parseRM.pl prints them in Perl's
random hash order. Integer and text fields must be identical. Fields that
parse as non-integer numbers must agree within a relative tolerance
(default 1e-9), because Perl accumulates averages one base at a time and its
running sum drifts in the last digits.

Exit status 0 when every file matches, 1 otherwise.
"""
import glob
import os
import re
import sys

_INT = re.compile(r'^-?\d+$')


def same(a, b, tol):
    if a == b:
        return True
    if _INT.match(a) and _INT.match(b):
        return False
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    return abs(x - y) <= tol * max(abs(x), abs(y))


def compare(d1, d2, tol=1e-9):
    n1 = {os.path.basename(p) for p in glob.glob(os.path.join(d1, '*.tab'))}
    n2 = {os.path.basename(p) for p in glob.glob(os.path.join(d2, '*.tab'))}
    problems = []
    for name in sorted(n1 ^ n2):
        problems.append('%s: present in only one directory' % name)
    for name in sorted(n1 & n2):
        with open(os.path.join(d1, name), encoding='latin-1') as fh:
            l1 = sorted(fh.read().split('\n'))
        with open(os.path.join(d2, name), encoding='latin-1') as fh:
            l2 = sorted(fh.read().split('\n'))
        if len(l1) != len(l2):
            problems.append('%s: %d vs %d lines' % (name, len(l1), len(l2)))
            continue
        bad = 0
        for a, b in zip(l1, l2):
            fa, fb = a.split('\t'), b.split('\t')
            if len(fa) != len(fb) or not all(same(x, y, tol) for x, y in zip(fa, fb)):
                bad += 1
                if bad <= 3:
                    problems.append('%s:\n   A: %s\n   B: %s' % (name, a[:300], b[:300]))
        if bad:
            problems.append('%s: %d differing lines' % (name, bad))
    return sorted(n1 & n2), problems


if __name__ == '__main__':
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-9
    files, problems = compare(sys.argv[1], sys.argv[2], tol)
    for p in problems:
        print(p)
    print('%d files compared, %s' % (len(files), 'DIFFERENCES' if problems else 'all match'))
    sys.exit(1 if problems else 0)
