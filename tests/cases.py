"""
Parity test cases: (name, files copied from tests/data into the run directory,
command-line arguments). The same arguments go to the patched parseRM.pl and to parseRM.py.
"""
A = 'synth.fa.align'
O = 'synth.fa.out'

CASES = [
    ('align_parse_land_age',   [A],                 ['-i', A, '-p', '-l', '50,1', '-a', '10']),
    ('align_land_bin0.1',      [A],                 ['-i', A, '-l', '5,0.1']),
    ('align_land_bin0.25_age', [A],                 ['-i', A, '-l', '5,0.25', '-a', '8,3']),
    ('align_land_bin0.3',      [A],                 ['-i', A, '-l', '40,0.3']),
    ('align_simple_all',       [A],                 ['-i', A, '-p', '-l', '50,1', '-a', '10', '-s', 'all']),
    ('align_simple_nonTE',     [A],                 ['-i', A, '-p', '-l', '50,2', '-s', 'nonTE']),
    ('align_what_class',       [A],                 ['-i', A, '-p', '-l', '50,1', '-w', 'class,dna']),
    ('align_what_family_cont', [A],                 ['-i', A, '-p', '-l', '50,1', '-w', 'family,hat', '-c']),
    ('align_what_name',        [A],                 ['-i', A, '-p', '-a', '5', '-w', 'name,L1_SYN']),
    ('align_my',               [A],                 ['-i', A, '-p', '-l', '100,5', '-a', '20', '-m', '0.002']),
    ('align_my_simple_all',    [A],                 ['-i', A, '-p', '-l', '100,2.5', '-a', '10,40', '-m', '0.0033', '-s', 'all']),
    ('align_age_file',         [A, 'age.tsv'],      ['-i', A, '-p', '-a', 'age.tsv']),
    ('align_age_file_land',    [A, 'age.tsv'],      ['-i', A, '-p', '-a', 'age.tsv', '-l', '50,5']),
    ('align_edit',             [A, 'edit.tsv'],     ['-i', A, '-p', '-l', '50,1', '-e', 'edit.tsv']),
    ('align_edit_age_file',    [A, 'edit.tsv', 'age.tsv'], ['-i', A, '-p', '-l', '30,3', '-e', 'edit.tsv', '-a', 'age.tsv', '-s', 'all']),
    ('out_edit_age_file',      [O, 'edit.tsv', 'age.tsv'], ['-i', O, '-p', '-l', '45,2', '-e', 'edit.tsv', '-a', 'age.tsv']),
    ('align_glen_int',         [A],                 ['-i', A, '-p', '-g', '103000']),
    ('align_glen_file_rlib',   [A, 'glen.tsv', 'lib.fa'], ['-i', A, '-p', '-g', 'glen.tsv', '-r', 'lib.fa']),
    ('align_fa',               [A, 'synth.fa'],     ['-i', A, '-p', '-f']),
    ('align_fa_subdir',        ['multi'],           ['-i', 'multi/spA.align', '-p', '-f', '-n']),
    ('align_fa_nrem',          [A, 'synth.fa'],     ['-i', A, '-p', '-f', '-n']),
    ('align_kim_no_effect',     [A],                 ['-i', A, '-p', '-l', '50,1', '-k']),
    ('out_parse_land_age',     [O],                 ['-i', O, '-p', '-l', '50,1', '-a', '10']),
    ('out_kim',                [O],                 ['-i', O, '-p', '-l', '60,1', '-a', '10', '-k']),
    ('out_kim_simple_all',     [O],                 ['-i', O, '-p', '-l', '60,0.5', '-a', '4,12', '-k', '-s', 'all']),
    ('out_my',                 [O, 'lib.fa'],       ['-i', O, '-p', '-l', '100,5', '-a', '25', '-m', '0.002', '-r', 'lib.fa']),
    ('out_fa_rlib',            [O, 'synth.fa', 'lib.fa'], ['-i', O, '-p', '-f', '-r', 'lib.fa', '-s', 'all']),
    ('dir_parse_land_age',     ['multi'],           ['-i', 'multi', '-d', '-p', '-l', '50,1', '-a', '10']),
    ('dir_fa_my_file',         ['multi', 'rates.tsv'], ['-i', 'multi/', '-d', '-p', '-f', '-l', '80,4', '-a', '15', '-m', 'rates.tsv']),
    ('dir_glen_file',          ['multi', 'glen.tsv'], ['-i', 'multi', '-d', '-p', '-g', 'glen.tsv', '-s', 'all']),
]
