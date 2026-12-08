# parseRM-py

A Python port of `parseRM.pl` v5.8.2 by Aurélie Kapusta, from
[4ureliek/Parsing-RepeatMasker-Outputs](https://github.com/4ureliek/Parsing-RepeatMasker-Outputs)
(commit `4e7bba5`).

`parseRM.py` reads RepeatMasker `.out` or `.align` files and writes the same
tables as the original: masked bases per repeat, family and class (`-p`),
bases per divergence bin (`-l`), and bases split by age category (`-a`).

This is a legacy port. It reproduces what v5.8.2 does, including the
behaviours listed [below](#upstream-behaviours-kept-as-is) that look like bugs.
Nothing is corrected on this branch, so that results from the two programs
can be compared directly. This is version 1.0.0. Version 2, on the
[`main`](https://github.com/clemgoub/parseRM-py) branch, corrects the
behaviours listed below and gives different results.

If you use it, please cite the original work:
Kapusta, Suh & Feschotte (2017) PNAS, [doi:10.1073/pnas.1616702114](https://doi.org/10.1073/pnas.1616702114),
and link to the original repository.

## Why a port

`parseRM.pl` stores one hash entry for every masked base. That is slow on
large genomes, and upstream issues 2 and 3 report the run time and the memory
use. The port resolves overlaps on intervals instead.
On a 204 Mb slice of a real `.align` file (67,071 annotation lines, 485 sequences),
with `-p -l 50,1 -a 10` on the same laptop, `parseRM.pl` took 5 min 36 s and
`parseRM.py` took 0.7 s. The six output files matched, apart from the
differences listed in the next section.

## Requirements

Python 3.6 or later. No other dependency.

## Usage

Options have the names and meaning they have in `parseRM.pl`.

```bash
python3 parseRM.py -i MySpecies.align -p -l 50,1 -v
```

| Option | Meaning |
|---|---|
| `-i FILE` | RepeatMasker `.out` or `.align` file, or a directory with `-d` |
| `-d` | `-i` is a directory; parse every `.out` and `.align` file in it |
| `-p` | write `<in>.parseRM.summary.tab` and `<in>.parseRM.all-repeats.tab` |
| `-l MAX,BIN` | write `<in>.landscape.Div.{Rname,Rfam,Rclass}.tab` |
| `-a X` or `-a X,Y` | write `<in>.splitage.tab`, splitting bases at these values |
| `-a FILE` | table `Rname<TAB>Rclass<TAB>Rfam<TAB>Lineage`; see the notes below |
| `-m RATE` or `-m FILE` | convert %div to My with a substitution rate; landscape files are then named `.My.` |
| `-f` | look for the masked genome next to the input to get its length |
| `-g FILE` | genome lengths, `fasta_name<TAB>length` |
| `-r LIB.fa` | repeat library, to report consensus lengths |
| `-k` | Jukes-Cantor correction of %div, `.out` files only |
| `-s all` or `-s nonTE` | keep non-TE repeats (all of them, or only class `nonTE`) |
| `-w TYPE,NAME` | restrict to one repeat `name`, `class` or `family` |
| `-c` | with `-w`, match NAME as a pattern instead of exactly |
| `-v` | verbose |

Output files are written next to the input, as the original does.

## Differences from parseRM.pl

Integer and text columns are identical to the original's. The differences
are:

1. Row order. Perl prints hash keys in an order that changes from run to run.
   `parseRM.py` sorts rows by their first column.
2. `AVG_%DIV`, `AVG_%DEL` and `AVG_%INS`. Perl adds one value per masked base
   to a running sum, and rounding errors build up: a single 83 bp fragment at
   4.82% comes out as `4.81999999999999`. `parseRM.py` computes the mean
   without that drift and prints `4.82`. In the tests the two agree to a
   relative difference below 1e-9.
3. `-e` is refused. `parseRM.pl` stops with
   `Can't use string ("1") as a HASH ref` at line 478 whenever `-e` is set.
4. The `Rage` landscape file (written upstream with `-a FILE -l`) is not
   written. Upstream labels its rows with Perl memory addresses such as
   `REF(0x14c9e25d8)`.
5. `<lib>.lengths`. Upstream writes this cache next to the `-r` library.
   `parseRM.py` reads it if it is there and never writes it.
6. `-v` messages are shorter, and `-u` prints the usage.

## Upstream behaviours kept as is

The behaviours below were reproduced by running `parseRM.pl` v5.8.2, most of
them in the test cases. Line numbers refer to `parseRM.pl` at commit
`4e7bba5`.

1. Kimura divergence in `.align` files is not used. Line 330 tests
   `substr($l,0,6) eq "Kimura"`, but `$l` holds a reference at that point, so
   the test is never true. The value from the header line of each alignment
   (raw %div) is used for overlap resolution, bins and age instead. The line
   was correct up to v5.3; `$l` became a reference in v5.4 (commit `95f717b`).
2. `-a FILE` does not assign lineages. The file is loaded into the table
   that corrects class and family, and the lineage table stays empty. Class
   and family from the file are applied, and `AgeCat` is empty in
   `splitage.tab`.
3. `-g INT` has no effect. The length is stored under the input file name
   and looked up under the fasta name, so `%_masked` stays `nd`. `-g FILE`
   works when the first column is the fasta name (`MySpecies.fa`).
4. `-n` has no effect. Genome length includes Ns with or without it. This
   was run on macOS only; upstream gets the length from a `sed | awk` shell
   command, which I expect to behave the same on Linux.
5. `-f` finds the genome only when `-i` has no directory part. With
   `-i dir/MySpecies.align` the lookup fails and `%_masked` stays `nd`.
6. Values at or above MAX are dropped from the landscape. The help says
   they go in the last bin.
7. A bin width that has no exact binary representation can change the number
   of columns. `-l 5,0.1` gives 51 columns, and the last one, `[5;5.1[`, is
   always zero.
8. With `-k` or `-m`, a value of exactly 0 counts as "no value yet". When
   a zero-divergence copy overlaps another annotation that comes later in
   the file, the later one takes the shared bases whatever its divergence,
   and these bases are not counted as overlap.
9. With `-d`, `<dir>.splitage_all.tab` holds the last input only. The
   file is reopened for writing at each input.
10. In `.out` files, any line containing `position`, `score`, `Score` or
    `Gname` is skipped, including annotation lines on a sequence with such
    a name.
11. Two column labels do not describe their content. `AVG_LEN_MASKED` is the repeat's masked length divided
    by the total non-redundant masked length. `%_GENOME` in
    `all-repeats.tab` is a fraction, while `%_masked` in `summary.tab` is a
    percentage.
12. Class and family come from the first line seen for a repeat name,
    ignoring case. `CASE_1#DNA/hAT` followed by `case_1#LTR/Gypsy` puts
    both under DNA/hAT. With `-d`, this carries over from one file to the
    next.
13. A sequence that appears in two separate blocks of the file is handled
    as two sequences, so overlaps between the blocks are not resolved.

Overlaps are resolved base by base. The annotation with the lowest value
(%div, or My with `-m`) wins, and the first one in the file wins a tie. Non-TE classes (`Simple_repeat`, `Low_complexity`,
`Satellite`, `ARTEFACT`, `nonTE`, and classes ending in `RNA` or `omeric`)
are removed before this step unless `-s` keeps them.

## Tests

`tests/data/` holds synthetic inputs written by `tests/make_fixtures.py`;
none of it comes from a real genome. `tests/expected/` holds the output of
`parseRM.pl` v5.8.2 on these inputs for the 25 option combinations in
`tests/cases.py`.

Compare `parseRM.py` with the stored outputs:

```bash
python3 tests/run_cases.py check
```

Run the original and the port side by side (needs `perl` and a copy of
`parseRM.pl`; BioPerl is not needed, `tests/stub` stands in for it):

```bash
python3 tests/run_cases.py live /path/to/parseRM.pl
```

To compare two output directories from your own data:

```bash
python3 tests/compare_outputs.py dir_from_perl dir_from_python
```

## License

MIT, as the original. See [LICENSE](LICENSE).
