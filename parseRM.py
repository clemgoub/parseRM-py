#!/usr/bin/env python3
"""
parseRM.py - Python port of parseRM.pl v5.8.2 by Aurelie Kapusta.

Original: https://github.com/4ureliek/Parsing-RepeatMasker-Outputs
          (commit 4e7bba5, MIT license)
Cite:     Kapusta, Suh & Feschotte (2017) PNAS, doi:10.1073/pnas.1616702114

This is the "legacy" port. It reproduces the output of parseRM.pl v5.8.2,
including the behaviours listed under "Upstream behaviours kept as is" in
the README. Nothing is corrected here.

The original stores one hash entry per masked base. This port resolves
overlaps on intervals instead, which gives the same numbers in a fraction of
the time and memory.

Differences from the original, all documented in the README:
  - rows are printed in sorted order (Perl prints them in random hash order)
  - AVG_* columns are exact means; Perl's running sum drifts in the last
    two or three significant digits
  - -e/--edit is refused (it crashes upstream)
  - the Rage landscape file is not written (its row labels are memory
    addresses upstream)
  - <lib>.lengths is read if present but never written

Python 3.6+, standard library only.
"""

import argparse
import bisect
import glob
import math
import os
import re
import sys
from collections import defaultdict

VERSION = "5.8.2-py1"
UPSTREAM = "parseRM.pl v5.8.2 (4ureliek/Parsing-RepeatMasker-Outputs @ 4e7bba5)"


# ---------------------------------------------------------------------------
# Perl semantics helpers
# ---------------------------------------------------------------------------
_NUM_RE = re.compile(r'\s*([+-]?(?:\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?))')


def pnum(v):
    """Numify the way Perl does: leading numeric part, else 0."""
    if isinstance(v, (int, float)):
        return v
    try:
        return float(v)
    except (TypeError, ValueError):
        m = _NUM_RE.match(v or '')
        return float(m.group(1)) if m else 0.0


def ptrue(v):
    """Perl truthiness of a scalar read from a file or computed."""
    if isinstance(v, str):
        return v != '' and v != '0'
    return v != 0


def pstr(v):
    """Stringify the way Perl prints a scalar (%.15g for floats)."""
    if isinstance(v, str):
        return v
    if isinstance(v, int):
        return str(v)
    if v == 0:
        return '0'
    return '%.15g' % v


def psplit(sep, s):
    """Perl split on a literal separator: trailing empty fields are dropped."""
    parts = s.split(sep)
    while parts and parts[-1] == '':
        parts.pop()
    return parts


_UPPER = ''.join(chr(c) for c in range(65, 91))
_LC_TABLE = str.maketrans(_UPPER, _UPPER.lower())


def plc(s):
    """ASCII-only lowercase, as Perl lc does on byte strings."""
    return s.translate(_LC_TABLE)


def filename(path):
    return re.sub(r'.*/(.*)$', r'\1', path)


def get_path(path):
    return re.sub(r'(.*)/.*$', r'\1', path) if '/' in path else '.'


def die(msg):
    sys.stderr.write(msg)
    sys.exit(1)


def lexmin_pos(a, b):
    """Smallest decimal string among the integers a..b (a <= b)."""
    best = str(a)
    p = 10 ** len(best)
    while p <= b:
        s = str(p)
        if s < best:
            best = s
        p *= 10
    return best


# ---------------------------------------------------------------------------
# The parser
# ---------------------------------------------------------------------------
class ParseRM:
    def __init__(self, o):
        self.o = o
        self.V = o.v
        self.TE = {}          # lc(Rname) -> [Rname, Rclass, Rfam, ...]; kept across files
        self.GENLEN = {}
        self.LIBLEN = {}
        self.SRATES = {}
        self.AGE = {}
        self.IFCLASS = set()
        self.FANAME = None
        self.TEAGE = bool(o.age and os.path.exists(o.age))
        self.NONTE = o.simple
        if o.land:
            parts = psplit(',', o.land)
            self.MAX = pnum(parts[0]) if parts else 0.0
            self.BIN = pnum(parts[1]) if len(parts) > 1 else 0.0
            if self.BIN <= 0:
                die("\n ERROR: --land needs <max>,<bin> with bin > 0\n\n")
        self._bin_cache = {}

    def log(self, msg):
        if self.V:
            sys.stderr.write(msg + "\n")

    # ----------------------------------------------------------------- prep
    def load_val(self, data, kind):
        o = self.o
        if os.path.exists(data):
            with open(data, 'r', encoding='latin-1') as fh:
                for l in fh:
                    f = l.rstrip('\n').split()
                    if l[:1].isspace():      # Perl split(/\s+/) keeps a leading empty field
                        f = [''] + f
                    name = f[0] if f else ''
                    d = f[1] if len(f) > 1 else ''
                    self._store_val(kind, name, d)
        else:
            self._store_val(kind, filename(o.inp), data)

    def _store_val(self, kind, name, d):
        if kind == 'div':
            m, n = (psplit(',', d) + ['', ''])[:2] if ',' in d else (d, d)
            self.AGE[name] = (m, n) if pnum(m) < pnum(n) else (n, m)
        elif kind == 'rates':
            self.SRATES[name] = d
        elif kind == 'len':
            self.GENLEN[name] = d

    def load_TE_info(self, path):
        with open(path, 'r', encoding='latin-1') as fh:
            for l in fh:
                l = l.rstrip('\n')
                if not re.search(r'\w', l, re.A):
                    continue
                cols = psplit('\t', l)
                self.TE[plc(cols[0])] = cols

    def prep_parse(self):
        o = self.o
        self.log(" --- Prepping steps for --parse...")
        if o.glen:
            self.log("     - Loading sequence length(s) from %s..." % o.glen)
            self.load_val(o.glen, 'len')
        elif o.fa:
            self.log("     - Getting sequence length(s) from genome file(s)...")
            self.get_tot_length()
        if o.rlib:
            self.log("     - Getting lengths of consensus sequences from %s..." % o.rlib)
            self.get_all_lengths()

    def get_tot_length(self):
        o = self.o
        IN = o.inp
        if not o.dir:
            fa = IN
            m = re.match(r'(.*)\.out', IN, re.S) or re.search(r'(.*)\.align', IN, re.S)
            if m:
                fa = m.group(1)
            if not re.search(r'.fa(sta|$)', fa):
                fa += '.fa'
            cand = self.PATH + '/' + fa
            if not os.path.exists(cand):
                sys.stderr.write("       WARN: %s could not be found, %% genome won't be determined\n" % fa)
                return
            lst = [cand]
        else:
            lst = sorted(glob.glob(IN + '/*fa'))
        for fa in lst:
            if fa == IN or not re.search(r'.fa(sta|$)', fa) or not os.path.isfile(fa):
                continue
            with open(fa, 'rb') as fh:
                if fh.read(1) != b'>':
                    continue
            self.log("        -> %s" % fa)
            # Upstream counts every character on lines without '>'. Ns are never
            # removed, with or without --nrem.
            total = 0
            with open(fa, 'rb', buffering=1 << 22) as fh:
                for raw in fh:
                    if b'>' in raw:
                        continue
                    total += len(raw) - (1 if raw.endswith(b'\n') else 0)
            self.GENLEN[filename(fa)] = total
            self.log("           => %d nt" % total)

    def get_all_lengths(self):
        lib = self.o.rlib
        with open(lib, 'rb') as fh:
            if fh.read(1) != b'>':
                self.log("       WARN: %s not a fasta file? => skipped" % lib)
                return
        lfile = lib + '.lengths'
        if os.path.exists(lfile):
            self.log("           lengths have been previously calculated (%s exists) => extracting" % lfile)
            with open(lfile, 'r', encoding='latin-1') as fh:
                for l in fh:
                    f = l.split()
                    if len(f) < 2:
                        continue
                    self.LIBLEN[plc(psplit('#', f[0])[0])] = f[1]
            return
        # Upstream would also write <lib>.lengths here. This port does not.
        sid, ln = None, 0
        with open(lib, 'r', encoding='latin-1') as fh:
            for l in fh:
                l = l.rstrip('\n')
                if l[:1] == '>':
                    if sid is not None:
                        self.LIBLEN[plc((psplit('#', sid) or [''])[0])] = ln
                    f = l.split()
                    sid = f[0].replace('>', '', 1) if f else ''
                    ln = 0
                else:
                    ln += len(l)
        if sid is not None:
            self.LIBLEN[plc((psplit('#', sid) or [''])[0])] = ln

    # ------------------------------------------------------------ class/fam
    def get_Rclass_Rfam(self, rname, classfam):
        if '/' in classfam:
            p = psplit('/', classfam)
            rc = p[0] if p else ''
            rf = p[1] if len(p) > 1 else ''
        else:
            rf = re.sub(r'^(.*)\..*$', r'\1', classfam, count=1)
            rc = re.sub(r'^.*\.(.*)$', r'\1', classfam, count=1)
        lc = plc(rname)
        te = self.TE.get(lc)
        if te is not None and len(te) > 1 and ptrue(te[1]):
            return te[1], (te[2] if len(te) > 2 else '')
        if te is None:
            te = self.TE[lc] = ['']       # slot 0 stays empty, as upstream
        while len(te) < 3:
            te.append('')
        te[1], te[2] = rc, rf
        return rc, rf

    def get_skip(self, rname, rclass, rfam):
        o = self.o
        skip = False
        if self.NONTE not in ('nonTE', 'all'):
            if rclass == 'nonTE':
                skip = True
        if self.NONTE != 'all':
            if (rclass in ('Simple_repeat', 'Low_complexity', 'Satellite', 'ARTEFACT')
                    or rclass.endswith('RNA') or rclass.endswith('omeric')):
                skip = True
        if o.what:
            p = psplit(',', o.what)
            ftype = p[0] if p else ''
            fname = plc(p[1]) if len(p) > 1 else ''
            target = {'name': plc(rname), 'class': plc(rclass), 'family': plc(rfam)}.get(ftype)
            if target is None:
                skip = True
            elif o.contain:
                if not re.search(fname, target):
                    skip = True
            elif fname != target:
                skip = True
        return skip

    # -------------------------------------------------------------- loading
    def load_RM(self, F):
        """
        Return the list of kept annotations, in file order:
        (div, del, ins, gname, gst, gen, strand_or_block, rname)
        div is the string from the file, or a float when -k applies.
        """
        o = self.o
        big = []
        is_align = '.align' in F
        do_skip = not (self.NONTE == 'all' and not o.what)
        skipped = 0
        with open(F, 'rb', buffering=1 << 22) as fh:
            if is_align:
                for raw in fh:
                    # Upstream lets through any line that starts with a word
                    # character, but only lines starting with a digit are used.
                    # "Kimura (with divCpGMod)" lines are read and then ignored:
                    # the test at parseRM.pl line 330 takes substr() of a
                    # reference, so it never matches.
                    b0 = raw[0]
                    if b0 < 48 or b0 > 57:
                        continue
                    f = raw.split()
                    f = [x.decode('latin-1') for x in f[:10]]
                    f += [''] * (10 - len(f))
                    div, dele, ins, gname, gst, gen = f[1], f[2], f[3], f[4], f[5], f[6]
                    if f[8] == 'C' or f[8] == '+':
                        strand, full = f[8], f[9]
                    else:
                        strand, full = '+', f[8]
                    if '#' in full:
                        p = psplit('#', full)
                        rname = p[0] if p else ''
                        classfam = p[1] if len(p) > 1 else ''
                    else:
                        rname, classfam = full, 'Unknown'
                        if rname not in self.IFCLASS:
                            sys.stderr.write("          WARN: %s had no class or family defined -> set as Unknown\n" % rname)
                            self.IFCLASS.add(rname)
                    rclass, rfam = self.get_Rclass_Rfam(rname, classfam)
                    if do_skip and self.get_skip(rname, rclass, rfam):
                        continue
                    big.append((div, dele, ins, gname, gst, gen, strand, rname))
            else:
                hdr = re.compile(rb'position|[sS]core|Gname')
                word = re.compile(rb'\w', re.A)
                for raw in fh:
                    if raw.endswith(b'\n'):
                        raw = raw[:-1]
                    if hdr.search(raw) or not word.search(raw):
                        continue
                    f = [x.decode('latin-1') for x in raw.split()[:15]]
                    f += [''] * (15 - len(f))
                    div, dele, ins, gname, gst, gen = f[1], f[2], f[3], f[4], f[5], f[6]
                    strand, rname, classfam, block = f[8], f[9], f[10], f[14]
                    if not ptrue(block):
                        skipped += 1
                    if o.kim:
                        try:
                            div = -300 / 4 * math.log(1 - pnum(div) * 4 / 300)
                        except ValueError:
                            die("\nERROR: -k cannot correct %%div = %s (log of a value <= 0), line: %s\n\n"
                                % (f[1], raw.decode('latin-1')))
                    if not ptrue(block):
                        continue
                    rclass, rfam = self.get_Rclass_Rfam(rname, classfam)
                    if do_skip and self.get_skip(rname, rclass, rfam):
                        continue
                    if not f[0][:1].isdigit():
                        continue
                    big.append((div, dele, ins, gname, gst, gen, block, rname))
        if skipped:
            self.log("          WARN: %d lines skipped because they had no block info" % skipped)
        return big, is_align

    # ---------------------------------------------------------------- sweep
    @staticmethod
    def sweep(run, won, wondbl, firstpos, tot):
        """
        Resolve overlaps among the annotations of one run of lines that share
        a sequence name.

        run: list of (start, end, divnum, truthy, idx), in file order.

        Upstream rule, per base: annotations are visited in file order, and an
        annotation takes the base when the base is free or when its value is
        strictly lower than the current one. A stored value that Perl treats
        as false (numeric 0, which only arises with -k or -m) counts as free:
        the next annotation takes the base whatever its value, and no overlap
        is recorded.
        """
        ev = []
        all_true = True
        for j, (s, e, d, t, _i) in enumerate(run):
            if e < s:
                continue
            ev.append((s, 1, j))
            ev.append((e + 1, 0, j))
            if not t:
                all_true = False
        if not ev:
            return
        ev.sort()
        active = []            # fast path: sorted (div, j); general path: sorted j
        prev = None
        k, n = 0, len(ev)
        t_tot = t_dbl = 0
        while k < n:
            pos = ev[k][0]
            if active and pos > prev:
                length = pos - prev
                depth = len(active)
                if all_true:
                    w = active[0][1]
                    dbl = depth - 1
                else:
                    w = -1
                    lowd = 0.0
                    lowt = False
                    dbl = 0
                    for j in active:
                        r = run[j]
                        if lowt:
                            dbl += 1
                        if not lowt or lowd > r[2]:
                            w, lowd, lowt = j, r[2], r[3]
                i = run[w][4]
                won[i] += length
                t_tot += depth * length
                if dbl:
                    wondbl[i] += length
                    t_dbl += dbl * length
                if firstpos is not None:
                    fp = lexmin_pos(prev, pos - 1)
                    cur = firstpos[i]
                    if cur is None or fp < cur:
                        firstpos[i] = fp
            while k < n and ev[k][0] == pos:
                _, typ, j = ev[k]
                key = (run[j][2], j) if all_true else j
                if typ:
                    bisect.insort(active, key)
                else:
                    del active[bisect.bisect_left(active, key)]
                k += 1
            prev = pos
        tot[0] += t_tot
        tot[1] += t_dbl

    # ----------------------------------------------------------- landscape
    def find_bin(self, div):
        """Bin label for a value, with the same float loop as upstream."""
        c = self._bin_cache
        if div in c:
            return c[div]
        res = None
        if not div > self.MAX:
            j = self.BIN
            while j <= self.MAX:
                coord = j - self.BIN
                if coord <= div < j:
                    res = pstr(coord)
                    break
                j += self.BIN
        c[div] = res
        return res

    def bin_keys(self):
        """Column keys and header labels, as the upstream print loops make them."""
        keys, labels = [], []
        K = 0
        while K < self.MAX:
            keys.append(pstr(K))
            labels.append('[%s;%s[' % (pstr(K), pstr(K + self.BIN)))
            K = K + self.BIN
        return keys, labels

    # ----------------------------------------------------------- one file
    def process_file(self, F):
        o = self.o
        FNAME = filename(F)
        self.log("        ..loading in array..")
        big, is_align = self.load_RM(F)
        self.log("          ..done")
        if not big:
            self.log("          WARN: no repeat to parse in %s? Skipping" % FNAME)
            return
        self.log("        ..Looping through array (parsing)..")

        nb = len(big)
        subs = None
        if o.my:
            s = self.SRATES.get(FNAME)
            if s is None or pnum(s) * 2 == 0:
                die("\nERROR: no substitution rate for %s (upstream dies here with "
                    "'Illegal division by zero')\n\n" % FNAME)
            subs = pnum(s)

        # value used for overlap resolution, age and bins
        vals = [None] * nb
        for i in range(nb):
            d = big[i][0]
            if subs is not None:
                d = pnum(d) / 100 / (subs * 2)
            vals[i] = d

        won = [0] * nb
        wondbl = [0] * nb
        firstpos = [None] * nb if o.age else None
        runidx = [0] * nb
        tot = [0, 0]
        i = 0
        nrun = 0
        while i < nb:
            g = big[i][3]
            j = i
            run = []
            while j < nb and big[j][3] == g:
                v = vals[j]
                run.append((int(pnum(big[j][4])), int(pnum(big[j][5])), pnum(v), ptrue(v), j))
                runidx[j] = nrun
                j += 1
            self.sweep(run, won, wondbl, firstpos, tot)
            nrun += 1
            if nrun % 100 == 0:
                self.log("          ..%d Gname done" % nrun)
            i = j
        self.log("          ..done")
        TOT = {'tot': tot[0], 'double': tot[1], 'nr': tot[0] - tot[1]}

        # ---- aggregate per winning annotation
        TE = self.TE
        m_pn = defaultdict(lambda: [0, 0])
        m_pc = defaultdict(lambda: [0, 0])
        m_pf = defaultdict(lambda: [0, 0])
        m_a = defaultdict(lambda: [0, 0])
        frag_nr = defaultdict(set)      # Rname -> RFULLID
        frag_tot = defaultdict(set)     # Rname -> RID
        per_name = defaultdict(list)    # Rname -> [(div, del, ins, won)]
        land = {'Rname': defaultdict(lambda: defaultdict(int)),
                'Rclass': defaultdict(lambda: defaultdict(int)),
                'Rfam': defaultdict(lambda: defaultdict(int))}
        age_first_f = {}                # RFULLID -> ((run, firstpos), type)
        age_first_r = {}
        if o.age and not self.TEAGE:
            name = filename(o.inp) if o.dir else FNAME
            amin, amax = self.AGE[name]
            amin, amax = pnum(amin), pnum(amax)

        for i in range(nb):
            w = won[i]
            if not w:
                continue
            div, dele, ins, gname, gst, gen, sb, rname = big[i]
            te = TE[plc(rname)]
            rclass, rfam = te[1], te[2]
            low = vals[i]
            lown = pnum(low)
            if is_align:
                fullid = "%s-#-%s:%s_%s_%s" % (rname, gname, gst, gen, sb)
            else:
                fullid = "%s-#-%s:%s" % (rname, sb, gname)
            rid = "%s-#-%s:%s-%s" % (rname, gname, gst, gen)
            if o.parse:
                d = wondbl[i]
                for tab, key in ((m_pn, rname), (m_pc, rclass), (m_pf, rfam)):
                    c = tab[key]
                    c[0] += w
                    c[1] += d
                frag_nr[rname].add(fullid)
                frag_tot[rname].add(rid)
                per_name[rname].append((low, dele, ins, w))
            if o.age:
                if self.TEAGE:
                    typ = ''        # upstream looks the lineage up in an empty table
                else:
                    typ = 'na'
                    if lown <= amin:
                        typ = 'LS'
                    if lown >= amax:
                        typ = 'A'
                    if amin < lown < amax:
                        typ = 'nd'
                c = m_a[typ]
                c[0] += w
                c[1] += wondbl[i]
                order = (runidx[i], firstpos[i])
                for tab, key in ((age_first_f, fullid), (age_first_r, rid)):
                    cur = tab.get(key)
                    if cur is None or order < cur[0]:
                        tab[key] = (order, typ)
            if o.land:
                b = self.find_bin(lown)
                if b is not None:
                    land['Rname']["%s\t%s\t%s" % (rname, rclass, rfam)][b] += w
                    land['Rclass'][rclass][b] += w
                    land['Rfam']["%s\t%s" % (rclass, rfam)][b] += w

        self.log("        ..printing parsed data..")
        if o.parse:
            allrep = F + ".parseRM.all-repeats.tab"
            self.print_parsed_summary(F, FNAME, allrep, TOT, m_pc, m_pf)
            self.print_parsed_allrep(allrep, is_align, TOT, m_pn, frag_nr, frag_tot, per_name)
        if o.age:
            c_nr = defaultdict(int)
            c_tot = defaultdict(int)
            for _k, (_o, typ) in age_first_f.items():
                c_nr[typ] += 1
            for _k, (_o, typ) in age_first_r.items():
                c_tot[typ] += 1
            self.print_age(F, TOT, m_a, c_nr, c_tot)
        if o.land:
            self.print_landscape(F, land)
        self.log("          .. done")

    # ------------------------------------------------------------- printing
    def print_parsed_summary(self, F, FNAME, allrep, TOT, m_pc, m_pf):
        out = F + ".parseRM.summary.tab"
        m = re.match(r'(.*)\.out', FNAME, re.S) or re.match(r'(.*)\.align', FNAME, re.S)
        if m:
            self.FANAME = m.group(1)
        if self.FANAME is None:
            self.FANAME = ''
        if not re.search(r'.fa(sta|$)', self.FANAME):
            self.FANAME += '.fa'
        g = self.GENLEN.get(self.FANAME)
        if g is None or not ptrue(g):
            g = self.GENLEN[self.FANAME] = 'nd'
        gl = None if g == 'nd' else pnum(g)
        with open(out, 'w', encoding='latin-1') as fh:
            fh.write("#This file gives some summary info about the masking, total, by class and by family\n")
            fh.write("#(all repeats are detailed in the file %s)\n" % allrep)
            fh.write("#Overlap or double corresponds to DNA fragments that are masked by several elements.\n")
            fh.write("#These amounts need to be subtracted in order to get more accurate TE amount.\n")
            fh.write("#If a .align file was parsed, these amounts will be much higher than for the associated .out\n")
            fh.write("#Note that overlaps may not be parsed correctly if names are not formatted consistently (Rname#Rclass/Rfam)\n")
            per = 'nd' if gl is None else pstr(TOT['nr'] / gl * 100)
            fh.write("\n#TOTAL:\n")
            fh.write("#nt_total_in_genome\tnt_masked-minus-double\t%_masked\tFYI:nt_masked_double\n")
            fh.write("%s\t%d\t%s\t%d\n" % (pstr(g), TOT['nr'], per, TOT['double']))
            for title, col, tab in (("BY CLASS", "class", m_pc), ("BY FAMILY", "family", m_pf)):
                fh.write("\n#%s\n" % title)
                fh.write("#%s\tnt_masked-minus-double\t%%_masked\tFYI:nt_masked_double\n" % col)
                for key in sorted(tab):
                    nt, db = tab[key]
                    per = 'nd' if gl is None else pstr(nt / gl * 100)
                    fh.write("%s\t%d\t%s\t%d\n" % (key, nt, per, db))
        self.log("          -> %s" % out)

    @staticmethod
    def _avg(items, col):
        n = sum(x[3] for x in items)
        return math.fsum(pnum(x[col]) * x[3] for x in items) / n

    @staticmethod
    def _median(items, col):
        """Median over one value per masked base, as upstream does for .out."""
        srt = sorted(((pnum(x[col]), x[col], x[3]) for x in items), key=lambda t: t[0])
        n = sum(t[2] for t in srt)

        def at(k):
            acc = 0
            for num, orig, w in srt:
                acc += w
                if k < acc:
                    return num, orig
            raise IndexError

        if n % 2:
            return pstr(at(n // 2)[1])
        return pstr((at(n // 2)[0] + at(n // 2 - 1)[0]) / 2)

    def print_parsed_allrep(self, allrep, is_align, TOT, m_pn, frag_nr, frag_tot, per_name):
        g = self.GENLEN[self.FANAME]
        gl = None if g == 'nd' else pnum(g)
        with open(allrep, 'w', encoding='latin-1') as fh:
            fh.write("#Rname\tRclass\tRfam\tRlen\tFRG_NB_all")
            fh.write("\tFRG_NB_Reconstructed_repeats")
            fh.write("\tLEN_MASKED_NR\tAVG_%DIV\tMED_%DIV\tAVG_%DEL\tMED_%DEL\tAVG_%INS\tMED_%INS\tAVG_LEN_MASKED\t%_GENOME\n\n")
            for name in sorted(m_pn):
                lc = plc(name)
                rlen = self.LIBLEN.get(lc, 'nd')
                items = per_name[name]
                cols = []
                for c in (0, 1, 2):
                    cols.append(pstr(self._avg(items, c)))
                    cols.append('nd' if is_align else self._median(items, c))
                ln = m_pn[name][0]
                avglen = pstr(ln / TOT['nr'])
                perlen = 'nd' if gl is None else pstr(ln / gl)
                te = self.TE[lc]
                fh.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\n" % (
                    name, te[1], te[2], pstr(rlen), len(frag_tot[name]), len(frag_nr[name]),
                    ln, "\t".join(cols), avglen, perlen))
        self.log("          -> %s" % allrep)

    def print_age(self, F, TOT, m_a, c_nr, c_tot):
        o = self.o
        out = F + ".splitage.tab"
        self.log("          -> %s" % out)
        handles = [open(out, 'w', encoding='latin-1')]
        if o.dir:
            # Upstream reopens this file for every input, so it ends up holding
            # the last input only.
            handles.append(open(o.inp + ".splitage_all.tab", 'w', encoding='latin-1'))
        for fh in handles:
            fh.write("#nr_masked = amount of masked nt to consider\n")
            fh.write("#tot_masked = total amount of masked nt, including redundant maskins / overlaps\n")
            fh.write("#double_masked = total amount of nt that were masked by at least 2 repeats = redundant masking / overlaps\n\n")
            fh.write("#Input_file\tnt_masked-minus-double\ttot_masked\tnt_masked_double\tAgeCat")
            fh.write("\tCounts_this_age\tnr_Counts_this_age\tnr_masked_this_age\t%nr_masked_this_age\n\n")
            for typ in sorted(m_a):
                nr = m_a[typ][0]
                fh.write("%s\t%d\t%d\t%d\t%s\t%s\t%s\t%d\t%s\n" % (
                    F, TOT['nr'], TOT['tot'], TOT['double'], typ,
                    c_tot[typ] or 'na', c_nr[typ] or 'na', nr, pstr(nr / TOT['nr'] * 100)))
            fh.close()

    def print_landscape(self, F, land):
        n = "My" if self.o.my else "Div"
        unit = "Million years" if self.o.my else "% of divergence"
        keys, labels = self.bin_keys()
        heads = {'Rname': "\t\t\t%s bins:\nRname\tRclass\tRfam" % unit,
                 'Rfam': "\t\t%s bins:\nRclass\tRfam" % unit,
                 'Rclass': "\t%s bins:\nRclass" % unit}
        for typ in ('Rclass', 'Rfam', 'Rname'):
            tab = land[typ]
            if not tab:
                continue
            out = "%s.landscape.%s.%s.tab" % (F, n, typ)
            with open(out, 'w', encoding='latin-1') as fh:
                fh.write(heads[typ])
                for lab in labels:
                    fh.write("\t" + lab)
                fh.write("\n\n")
                for key in sorted(tab):
                    row = tab[key]
                    fh.write(key + "".join("\t%d" % row.get(k, 0) for k in keys) + "\n")
            self.log("          -> %s" % out)

    # ------------------------------------------------------------------ run
    def run(self):
        o = self.o
        IN = o.inp
        if o.dir:
            files = sorted(f for f in os.listdir(IN) if not f.startswith('.'))
        else:
            files = [IN]
        self.PATH = get_path(IN)
        if o.parse:
            self.prep_parse()
        if o.age:
            if self.TEAGE:
                self.log("\n --- Loading age info from %s" % o.age)
                sys.stderr.write(
                    " WARN: --age with a file: as in parseRM.pl v5.8.2, the class and family columns\n"
                    "       are applied but the lineage column is not, so AgeCat is left empty.\n")
                self.load_TE_info(o.age)
            else:
                self.log("\n --- Loading age value (%s)" % o.age)
                self.load_val(o.age, 'div')
        if o.my:
            self.log(" --- Loading substitution rates info (%s)" % o.my)
            self.load_val(o.my, 'rates')
        self.log(" --- Now parsing RM output(s)")
        for f in files:
            if not f:
                continue
            F = (IN if o.dir else self.PATH) + "/" + filename(f)
            self.log("     -> %s.." % F)
            if not os.path.exists(F):
                self.log("        ..skipped, does not exist?")
                continue
            if not (F.endswith('.align') or F.endswith('.out')):
                self.log("        ..skipped, not .out or .align?")
                continue
            self.process_file(F)
        self.log(" --- Script done")


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
USAGE = """
   parseRM.py %s - Python port of %s

   PLEASE CITE the original: Kapusta, Suh & Feschotte (2017) PNAS
   (doi: 10.1073/pnas.1616702114), and link to
   https://github.com/4ureliek/Parsing-RepeatMasker-Outputs

   Usage:
   python3 parseRM.py -i <genome.(out|align)>
            [-p] [-f] [-n] [-g <X>] [-r <repeat_library.fa>]
            [-a <file.txt> OR <X,X>] [-m <file.txt> OR <X>] [-l <max,bin>]
            [-d] [-k] [-s <type>] [-w <type,name>] [-c] [-v] [-h]

   Options have the meaning they have in parseRM.pl (see its -h, or the README
   of this repository). Output files are written next to the input, with the
   names the original uses:
     -p  <in>.parseRM.summary.tab, <in>.parseRM.all-repeats.tab
     -l  <in>.landscape.(Div|My).(Rname|Rfam|Rclass).tab
     -a  <in>.splitage.tab

   Typical:
      python3 parseRM.py -i MySpecies.align -p -l 50,1 -v
""" % (VERSION, UPSTREAM)


def main(argv=None):
    ap = argparse.ArgumentParser(add_help=False, usage=USAGE, allow_abbrev=True)
    ap.add_argument('-i', '--in', dest='inp')
    ap.add_argument('-d', '--dir', action='store_true')
    ap.add_argument('-p', '--parse', action='store_true')
    ap.add_argument('-a', '--age')
    ap.add_argument('-l', '--land')
    ap.add_argument('-m', '--my')
    ap.add_argument('-f', '--fa', action='store_true')
    ap.add_argument('-n', '--nrem', action='store_true')
    ap.add_argument('-g', '--glen')
    ap.add_argument('-r', '--rlib')
    ap.add_argument('-k', '--kim', action='store_true')
    ap.add_argument('-s', '--simple', default='no')
    ap.add_argument('-e', '--edit')
    ap.add_argument('-w', '--what')
    ap.add_argument('-c', '--contain', action='store_true')
    ap.add_argument('-u', '--updates', action='store_true')
    ap.add_argument('-h', '--help', action='store_true')
    ap.add_argument('-v', '--v', action='store_true')
    o = ap.parse_args(argv)

    if o.help or o.updates:
        die(USAGE + "\n")
    if not o.inp and not o.parse and not o.age and not o.land:
        die("\n parseRM.py version %s\n\n" % VERSION if o.v else USAGE + "\n")
    if not o.parse and not o.age and not o.land:
        die("\n please chose one of --parse, --age or --land (use -h to see the full usage)\n\n")
    if not o.inp or not os.path.exists(o.inp):
        die("\n %s does not exist?\n\n" % o.inp)
    if o.rlib and not os.path.exists(o.rlib):
        die("\n %s does not exist?\n\n" % o.rlib)
    for val in (o.glen, o.age, o.my):
        if val and not os.path.exists(val) and not re.search(r'[0-9\.,]+', val):
            die("\n %s does not exist as a file but also not numerical?\n\n" % val)
    if o.edit:
        die("\n -e/--edit is not available: parseRM.pl v5.8.2 stops with\n"
            " 'Can't use string (\"1\") as a HASH ref' (line 478) whenever it is set.\n"
            " To change the class or family of some repeats the way upstream allows,\n"
            " pass the same table through -a <file> (see README).\n\n")
    if o.dir and o.inp.endswith('/'):
        o.inp = o.inp[:-1]

    ParseRM(o).run()


if __name__ == '__main__':
    main()
