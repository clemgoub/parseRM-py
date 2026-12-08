# parseRM-py

A Python port of `parseRM.pl` v5.8.2 by Aurélie Kapusta, from
[4ureliek/Parsing-RepeatMasker-Outputs](https://github.com/4ureliek/Parsing-RepeatMasker-Outputs)
(commit `4e7bba5`).

`parseRM.py` reads RepeatMasker `.out` or `.align` files and writes the same
tables as the original: masked bases per repeat, family and class (`-p`),
bases per divergence bin (`-l`), and bases split by age category (`-a`).

There are two versions.

| Version | Branch | Content |
|---|---|---|
| 2.0.0 | `main` | the port with 13 defects of `parseRM.pl` v5.8.2 corrected, listed [below](#corrections-to-parsermpl-v582) |
| 1.0.0 | [`legacy-5.8.2`](https://github.com/clemgoub/parseRM-py/tree/legacy-5.8.2) | reproduces the output of `parseRM.pl` v5.8.2 as it is, defects included |

Results from version 2 differ from those of `parseRM.pl` v5.8.2, most of
all for `.align` files: version 2 uses the Kimura divergence written under each alignment, while
`parseRM.pl` v5.8.2 and version 1 use the raw %div of the header line. Use
version 1 to reproduce numbers obtained with `parseRM.pl` v5.8.2.

If you use either version, please cite the original work:
Kapusta, Suh & Feschotte (2017) PNAS, [doi:10.1073/pnas.1616702114](https://doi.org/10.1073/pnas.1616702114),
and link to the original repository.

## Why a port

`parseRM.pl` stores one hash entry for every masked base. That is slow on
large genomes, and upstream issues 2 and 3 report the run time and the memory
use. The port resolves overlaps on intervals instead. On a 204 Mb slice of a
real `.align` file (67,071 annotation lines, 485 sequences), with
`-p -l 50,1 -a 10` on the same laptop, `parseRM.pl` took 5 min 36 s and
version 1 of the port took 0.7 s. The six output files matched, apart from
row order and the last digits of the averages (see
[Other differences](#other-differences-from-parsermpl)).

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
| `-l MAX,BIN` | write `<in>.landscape.Div.{Rname,Rfam,Rclass}.tab`, plus `Rage` with `-a FILE` |
| `-a X` or `-a X,Y` | write `<in>.splitage.tab`, splitting bases at these values |
| `-a FILE` | table `Rname<TAB>Rclass<TAB>Rfam<TAB>Lineage`; bases are split by lineage, and class and family are taken from the table |
| `-m RATE` or `-m FILE` | convert %div to My with a substitution rate; landscape files are then named `.My.` |
| `-f` | look for the masked genome next to the input to get its length |
| `-n` | with `-f`, leave Ns out of the genome length |
| `-g INT` or `-g FILE` | genome length, or a table `fasta_name<TAB>length` |
| `-r LIB.fa` | repeat library, to report consensus lengths |
| `-k` | Jukes-Cantor correction of %div, `.out` files only |
| `-e FILE` | table `Rname<TAB>Rclass<TAB>Rfam` to change the class and family of some repeats |
| `-s all` or `-s nonTE` | keep non-TE repeats (all of them, or only class `nonTE`) |
| `-w TYPE,NAME` | restrict to one repeat `name`, `class` or `family` |
| `-c` | with `-w`, match NAME as a pattern instead of exactly |
| `-v` | verbose |

Output files are written next to the input, as the original does.

## Corrections to parseRM.pl v5.8.2

I reproduced each defect by running `parseRM.pl` v5.8.2 before correcting
it. Line numbers refer to `parseRM.pl` at commit `4e7bba5`. The file
`tests/parseRM.pl.v5.8.2-fixes.patch` makes the same corrections in the Perl
script, and the tests compare `parseRM.py` with the patched script.

1. Kimura divergence in `.align` files is now used. In v5.8.2, line 330
   tests `substr($l,0,6) eq "Kimura"` while `$l` holds a reference, so the
   test is never true and the raw %div of the header line is used
   everywhere. The line was correct up to v5.3 and broke in v5.4 (commit
   `95f717b`). Alignments without a Kimura line, such as simple repeats,
   keep the header value.
2. `-e` works. In v5.8.2 it stops with
   `Can't use string ("1") as a HASH ref` at line 478. When `-e` and
   `-a FILE` are both given, `-e` changes class and family and the lineage
   from `-a FILE` is kept.
3. `-a FILE` assigns lineages. In v5.8.2 the lineage table stays empty and
   `AgeCat` is blank. A repeat that is absent from the file gets `na`.
4. The `Rage` landscape file has lineages as row labels. In v5.8.2 the
   labels are Perl memory addresses such as `REF(0x14c9e25d8)`.
5. `-g INT` sets the genome length for every input. In v5.8.2 the value is
   stored under a name that is never looked up, and `%_masked` stays `nd`.
6. `-n` leaves Ns out of the genome length. In v5.8.2 the length includes
   Ns with or without `-n` (run on macOS only).
7. `-f` finds the genome when `-i` has a directory part, as in
   `-i dir/MySpecies.align`.
8. Values at or above MAX go into an extra last column, `[MAX;inf[`. In
   v5.8.2 they are dropped, although its help says they are kept.
9. Bins are computed by index. In v5.8.2 a bin width without an exact
   binary representation can change the number of columns: `-l 5,0.1` gives
   51 columns, the last one `[5;5.1[`. When MAX is not a multiple of BIN,
   the last regular bin now ends at MAX.
10. With `-k` or `-m`, a value of 0 is a value like any other. In v5.8.2 it
    counts as "no value yet": a later annotation overlapping a
    zero-divergence copy takes the shared bases whatever its own value, and
    the overlap is not counted.
11. With `-d`, `<dir>.splitage_all.tab` holds every input. In v5.8.2 it
    holds the last one only.
12. In `.out` files, a line is read when it starts with a number. In v5.8.2
    any line containing `position`, `score`, `Score` or `Gname` is skipped,
    which drops the annotations of a sequence with such a name.
13. Two columns of `all-repeats.tab` changed. `AVG_LEN_MASKED` is renamed
    `FRACTION_OF_MASKED_NR`, because it holds the repeat's masked length
    divided by the total non-redundant masked length. `%_GENOME` is now a
    percentage; it was a fraction.

Points 8 and 13 change the layout of the output files: landscape tables have
one more column, and one column of `all-repeats.tab` has a new name.

## Other differences from parseRM.pl

1. Rows are sorted by their first column. Perl prints hash keys in an order
   that changes from run to run.
2. `AVG_%DIV`, `AVG_%DEL` and `AVG_%INS` differ in their last digits. Perl
   adds one value per masked base to a running sum, and rounding errors build up: a single 83 bp fragment at
   4.82% comes out as `4.81999999999999`. `parseRM.py` computes the mean
   without that drift and prints `4.82`. In the tests the two agree to a
   relative difference below 1e-9.
3. `parseRM.pl` writes a cache, `<lib>.lengths`, next to the `-r` library.
   `parseRM.py` reads it if it is there and never writes it.
4. `-v` messages are shorter, and `-u` prints the usage.

## Behaviour kept from parseRM.pl

Overlaps are resolved base by base. The annotation with the lowest value
(Kimura divergence in `.align`, %div in `.out`, or My with `-m`) wins, and
the first one in the file wins a tie. Non-TE classes (`Simple_repeat`,
`Low_complexity`, `Satellite`, `ARTEFACT`, `nonTE`, and classes ending in
`RNA` or `omeric`) are removed before this step unless `-s` keeps them.

Class and family come from the first line seen for a repeat name, ignoring
case: `CASE_1#DNA/hAT` followed by `case_1#LTR/Gypsy` puts both under
DNA/hAT. With `-d`, this carries over from one file to the next.

A sequence that appears in two separate blocks of the file is handled as two
sequences, so overlaps between the blocks are not resolved.

Averages and medians are taken over masked bases, one value per base. They
are not averages over copies. `FRG_NB_all` counts distinct
(repeat, sequence, start, end) among the lines that win at least one base.
`FRG_NB_Reconstructed_repeats` uses the RepeatMasker ID for `.out` files
(distinct repeat, ID, sequence). For `.align` files the ID is not read, and
this column counts distinct (repeat, sequence, start, end, strand).

## Tests

`tests/data/` holds synthetic inputs written by `tests/make_fixtures.py`;
none of it comes from a real genome. `tests/expected/` holds the output of
the patched `parseRM.pl` on these inputs for the 30 option combinations in
`tests/cases.py`.

Compare `parseRM.py` with the stored outputs:

```bash
python3 tests/run_cases.py check
```

Run the patched original and the port side by side. This needs `perl` and a
copy of `parseRM.pl` v5.8.2. BioPerl is not needed, because `tests/stub`
stands in for it.

```bash
patch -o parseRM_fixed.pl /path/to/parseRM.pl tests/parseRM.pl.v5.8.2-fixes.patch
```

```bash
python3 tests/run_cases.py live parseRM_fixed.pl
```

To compare two output directories from your own data:

```bash
python3 tests/compare_outputs.py dir_from_perl dir_from_python
```

The same tests on the `legacy-5.8.2` branch compare version 1 with the
unpatched `parseRM.pl`.

## License

MIT, as the original. See [LICENSE](LICENSE).
