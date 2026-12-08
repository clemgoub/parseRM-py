#!/usr/bin/env python3
"""
Write the synthetic inputs used by the parity tests into tests/data/.

Nothing here comes from a real genome. The files imitate the layout of
RepeatMasker .align and .out files and are built to hit the corner cases of
parseRM.pl: overlaps, ties, exact duplicates, zero divergence, a sequence
that comes back later in the file, names without class, names that differ
only by case, non-TE classes, and .out fragments that share an ID.

The generator is seeded, so the files are the same on every run.
"""
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data')

REPEATS = [
    'L1_SYN#LINE/L1', 'L1_SYN_5end#LINE/L1', 'L2_SYN#LINE/L2', 'CR1_SYN#LINE/CR1',
    'ALU_SYN#SINE/Alu', 'MIR_SYN#SINE/MIR', 'ERV1_SYN#LTR/ERV1', 'GYPSY_SYN#LTR/Gypsy',
    'HAT1_SYN#DNA/hAT', 'HAT2_SYN#DNA/hAT-Charlie', 'TC1_SYN#DNA/TcMar-Tc1',
    'HELI_SYN#RC/Helitron', 'UNK1_SYN#Unknown', 'UNK2_SYN#Unknown', 'NOCLASS_SYN',
    'DOT_SYN#DNA.hAT', 'DNA_ONLY_SYN#DNA', 'CASE_SYN#DNA/hAT', 'case_syn#LTR/Gypsy',
    'TWICE_SYN#LINE/L1', 'TWICE_SYN#DNA/hAT',
    '(CA)n#Simple_repeat', '(TTAGGG)n#Simple_repeat', 'A-rich#Low_complexity',
    'SAT_SYN#Satellite', 'CEN_SYN#Satellite/centromeric', 'TELO_SYN#telomeric',
    'LSU_SYN#rRNA', 'tRNA_SYN#tRNA', 'U6_SYN#snRNA', 'GENE_SYN#nonTE', 'VEC_SYN#ARTEFACT',
]
SEQS = [('seq1', 60000), ('seq2', 30000), ('contig_score_3', 8000), ('seq4', 5000), ('seq1', 60000)]


def annotations(rng):
    """Yield (seq, seqlen, start, end, strand, repeat, div, del, ins, kimura)."""
    for seq, slen in SEQS:
        pos = rng.randint(1, 200)
        n = 0
        prev = None
        while pos < slen - 600 and n < 220:
            length = rng.randint(30, 900)
            start, end = pos, min(pos + length - 1, slen)
            rep = rng.choice(REPEATS)
            div = rng.choice([0.0, 0.0, round(rng.uniform(0, 4.99), 2), round(rng.uniform(0, 45), 2),
                              round(rng.uniform(0, 60), 2), 5.0, 10.0, 12.5])
            dele = round(rng.uniform(0, 12), 2)
            ins = round(rng.uniform(0, 9), 2)
            kim = round(div * rng.uniform(1.0, 1.3) + rng.uniform(0, 1), 2)
            strand = rng.choice(['C', 'C', '', '', '+'])
            cur = (seq, slen, start, end, strand, rep, div, dele, ins, kim)
            yield cur
            n += 1
            r = rng.random()
            if prev is not None and r < 0.08:
                # same interval again, other repeat, same divergence: a tie
                rep2 = rng.choice(REPEATS)
                yield (seq, slen, start, end, strand, rep2, div, dele, ins, kim)
            elif r < 0.12:
                yield cur                      # exact duplicate line
            prev = cur
            step = rng.random()
            if step < 0.45:
                pos = rng.randint(start, end)  # overlap or nesting
            elif step < 0.55:
                pos = end + 1                  # abutting
            else:
                pos = end + rng.randint(2, 400)


def write_align(path, anns, rng):
    with open(path, 'w') as fh:
        for k, (seq, slen, s, e, strand, rep, div, dele, ins, kim) in enumerate(anns):
            name = rep.split('#')[0]
            left = '(%d)' % (slen - e)
            score = rng.randint(180, 9000)
            rlen = e - s + 1
            if strand == 'C':
                tail = 'C %s (%d) %d %d' % (rep, rng.randint(0, 50), rlen, 1)
            elif strand == '+':
                tail = '+ %s %d %d (%d)' % (rep, 1, rlen, rng.randint(0, 50))
            else:
                tail = '%s %d %d (%d)' % (rep, 1, rlen, rng.randint(0, 50))
            fh.write('%d %.2f %.2f %.2f %s %d %d %s %s m_b1s001i%d %d\n\n'
                     % (score, div, dele, ins, seq, s, e, left, tail, k, k + 1))
            fh.write('  %-13s %10d ACGTACGTACGTACGTACGT %d\n' % (seq[:13], s, s + 19))
            fh.write('                              i    v     -    \n')
            fh.write('%s %-13s %10d ACGTACATACGTCCGTA-GT %d\n\n'
                     % ('C' if strand == 'C' else ' ', name[:13], 1, 19))
            fh.write('Matrix = 20p43g.matrix\n')
            if not rep.endswith('Simple_repeat') and not rep.endswith('Low_complexity'):
                fh.write('Kimura (with divCpGMod) = %.2f\n' % kim)
                fh.write('CpG sites = %d, Kimura (unadjusted) = %.2f\n' % (rng.randint(0, 30), kim + 0.4))
            fh.write('Transitions / transversions = 1.50 (3/2)\n')
            fh.write('Gap_init rate = 0.02 (4 / 199), avg. gap size = 1.25 (5 / 4)\n\n')


def write_out(path, anns, rng):
    with open(path, 'w') as fh:
        fh.write('   SW   perc perc perc  query     position in query    matching  repeat       position in repeat\n')
        fh.write('score   div. del. ins.  sequence  begin end   (left)   repeat    class/family begin  end  (left)  ID\n\n')
        rid = 0
        for k, (seq, slen, s, e, strand, rep, div, dele, ins, kim) in enumerate(anns):
            if '#' in rep:
                name, cf = rep.split('#')
            else:
                name, cf = rep, 'Unknown'
            if rng.random() < 0.65:
                rid += 1                       # otherwise share the previous ID
            st = 'C' if strand == 'C' else '+'
            rlen = e - s + 1
            pos = ('(%d) %d %d' % (3, rlen, 1)) if st == 'C' else ('%d %d (%d)' % (1, rlen, 3))
            ident = '' if k % 97 == 50 else str(max(rid, 1))
            star = ' *' if (ident and rng.random() < 0.05) else ''
            fh.write('%6d %5.1f %4.1f %4.1f  %s %8d %8d (%d) %s %s %s %s %s%s\n'
                     % (rng.randint(180, 9000), div, dele, ins, seq, s, e, slen - e, st, name, cf, pos, ident, star))


def main():
    os.makedirs(DATA, exist_ok=True)
    os.makedirs(os.path.join(DATA, 'multi'), exist_ok=True)
    rng = random.Random(20190403)
    a1 = list(annotations(rng))
    write_align(os.path.join(DATA, 'synth.fa.align'), a1, rng)
    write_out(os.path.join(DATA, 'synth.fa.out'), a1, rng)
    a2 = list(annotations(rng))[:300]
    a3 = list(annotations(rng))[:250]
    write_align(os.path.join(DATA, 'multi', 'spA.align'), a2, rng)
    write_out(os.path.join(DATA, 'multi', 'spB.out'), a3, rng)

    # genome: the lengths in SEQS, with a run of N in each sequence
    def fasta(path, seqs):
        with open(path, 'w') as fh:
            for name, ln in seqs:
                fh.write('>%s synthetic\n' % name)
                body = ('ACGT' * (ln // 4 + 1))[:ln - 500] + 'N' * 300 + 'n' * 200
                for i in range(0, ln, 60):
                    fh.write(body[i:i + 60] + '\n')
    fasta(os.path.join(DATA, 'synth.fa'), SEQS[:4])
    fasta(os.path.join(DATA, 'multi', 'spA.fa'), SEQS[:4])
    fasta(os.path.join(DATA, 'multi', 'spB.fa'), SEQS[:2])

    with open(os.path.join(DATA, 'lib.fa'), 'w') as fh:
        for k, rep in enumerate(REPEATS[:20]):
            fh.write('>%s synthetic consensus\n' % rep)
            fh.write('ACGTTGCA' * (20 + 7 * k) + '\n' + 'ACG' * k + '\n')
    with open(os.path.join(DATA, 'glen.tsv'), 'w') as fh:
        fh.write('synth.fa\t103000\nspA.fa\t103000\nspB.fa\t90000\n')
    with open(os.path.join(DATA, 'rates.tsv'), 'w') as fh:
        fh.write('spA.align\t0.0025\nspB.out\t0.0041\n')
    with open(os.path.join(DATA, 'age.tsv'), 'w') as fh:
        fh.write('L1_SYN\tLINE\tL1-edited\tancient\n')
        fh.write('UNK1_SYN\tDNA\thAT\tlineage\n')
        fh.write('(CA)n\tLTR\tReclassified\tlineage\n')
    with open(os.path.join(DATA, 'edit.tsv'), 'w') as fh:
        fh.write('L1_SYN\tLINE\tL1-renamed\n')
        fh.write('HAT1_SYN\tDNA\thAT-Ac\n')
        fh.write('NOCLASS_SYN\tSINE\ttRNA-derived\n')


if __name__ == '__main__':
    main()
