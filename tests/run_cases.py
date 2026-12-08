#!/usr/bin/env python3
"""
Run every case in cases.py.

  run_cases.py expected <path/to/parseRM.pl>
      Run the patched Perl script and store its outputs in tests/expected/.
      Needs perl. BioPerl is not needed (tests/stub stands in for Bio::SeqIO).

  run_cases.py check
      Run parseRM.py and compare with tests/expected/. Exit 1 on any difference.

  run_cases.py live <path/to/parseRM.pl>
      Run both and compare directly, without touching tests/expected/.

The reference is parseRM.pl v5.8.2 with tests/parseRM.pl.v5.8.2-fixes.patch
applied, which makes the same 13 corrections as parseRM.py:

  patch -o parseRM_fixed.pl /path/to/parseRM.pl tests/parseRM.pl.v5.8.2-fixes.patch
"""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cases import CASES                      # noqa: E402
from compare_outputs import compare          # noqa: E402

DATA = os.path.join(HERE, 'data')
EXPECTED = os.path.join(HERE, 'expected')
PORT = os.path.join(os.path.dirname(HERE), 'parseRM.py')
SIDE_FILES = ('lib.fa.lengths',)             # written by parseRM.pl only


def run(case, cmd, dest):
    """Run cmd on a fresh copy of the case inputs; move the .tab outputs to dest."""
    name, files, args = case
    work = tempfile.mkdtemp(prefix='parseRM_')
    try:
        for f in files:
            src = os.path.join(DATA, f)
            if os.path.isdir(src):
                shutil.copytree(src, os.path.join(work, f))
            else:
                shutil.copy(src, work)
        p = subprocess.run(cmd + args, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if p.returncode != 0:
            sys.exit('%s: command failed\n%s' % (name, p.stderr.decode('latin-1')[-2000:]))
        if os.path.isdir(dest):
            shutil.rmtree(dest)
        os.makedirs(dest)
        for root, _dirs, fnames in os.walk(work):
            for fn in fnames:
                if fn.endswith('.tab'):
                    rel = os.path.relpath(os.path.join(root, fn), work).replace(os.sep, '__')
                    shutil.copy(os.path.join(root, fn), os.path.join(dest, rel))
    finally:
        shutil.rmtree(work)


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'check'
    if mode in ('expected', 'live'):
        if len(sys.argv) < 3:
            sys.exit(__doc__)
        perl = ['perl', '-I' + os.path.join(HERE, 'stub'), os.path.abspath(sys.argv[2])]
    failed = 0
    tmp = tempfile.mkdtemp(prefix='parseRM_cmp_')
    try:
        for case in CASES:
            name = case[0]
            exp = os.path.join(EXPECTED, name)
            if mode == 'expected':
                run(case, perl, exp)
                print('%-26s stored %d files' % (name, len(os.listdir(exp))))
                continue
            if mode == 'live':
                exp = os.path.join(tmp, 'pl_' + name)
                run(case, perl, exp)
            got = os.path.join(tmp, 'py_' + name)
            run(case, [sys.executable, PORT], got)
            if set(os.listdir(exp)) != set(os.listdir(got)):
                files, problems = [], ['file lists differ: %s vs %s'
                                       % (sorted(os.listdir(exp)), sorted(os.listdir(got)))]
            else:
                files, problems = compare(exp, got)
            print('%-26s %s (%d files)' % (name, 'FAIL' if problems else 'ok', len(files)))
            for p in problems:
                print('   ' + p)
            failed += bool(problems)
    finally:
        shutil.rmtree(tmp)
    if mode != 'expected':
        print('%d/%d cases match' % (len(CASES) - failed, len(CASES)))
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
