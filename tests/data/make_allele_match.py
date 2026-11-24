#!/usr/bin/env python3
"""Builds the small panel and table of the allele-matching test (tests/pipeline.rs).

    python3 make_allele_match.py && bgzip -f am.tsv && tabix -f -s 1 -b 2 -e 2 -S 1 am.tsv.gz

The panel `am` has 60 variants on chromosome 1 and 50 founders with random genotypes. Three
places are special:
  * position 2000 holds two variants with the same two alleles the other way round, an
    insertion (REF C, ALT CA; id ins) and a deletion (REF CA, ALT C; id del). The table has a
    row for each.
  * position 3000 (id one_way, REF G, ALT GT): the table has a row with the alleles this way
    round and a row with them the other way round (a different variant that the panel lacks).
  * position 4000 (id twice): the table lists it twice with different values.
As in a fileset written by plink2 from a VCF, the first allele of the variant file is ALT.
"""
import random

random.seed(7)
n_samples, n_variants = 50, 60
variants = []                      # (id, pos, ref, alt)
for k in range(n_variants):
    variants.append((f"v{k}", 1000 + 100 * k, "A", "G"))
variants[10] = ("ins", 2000, "C", "CA")
variants[11] = ("del", 2000, "CA", "C")
variants[20] = ("one_way", 3000, "G", "GT")
variants[30] = ("twice", 4000, "T", "C")

with open("am.fam", "w") as f:
    for i in range(n_samples):
        f.write(f"s{i}\ts{i}\t0\t0\t2\t-9\n")
with open("am.bim", "w") as f:
    for vid, pos, ref, alt in variants:
        f.write(f"1\t{vid}\t0\t{pos}\t{alt}\t{ref}\n")
with open("am.bed", "wb") as f:
    f.write(bytes([0x6c, 0x1b, 0x01]))
    for _ in variants:
        freq = random.uniform(0.2, 0.8)
        codes = []
        for _ in range(n_samples):
            dose = (random.random() < freq) + (random.random() < freq)
            codes.append({0: 0b11, 1: 0b10, 2: 0b00}[dose])   # PLINK1: 00 hom A1, 10 het, 11 hom A2
        row = bytearray((n_samples + 3) // 4)
        for i, c in enumerate(codes):
            row[i // 4] |= c << (2 * (i % 4))
        f.write(bytes(row))

rows = []                          # (pos, ref, alt, beta, se, id)
for vid, pos, ref, alt in variants:
    rows.append((pos, ref, alt, round(random.gauss(0, 0.1), 4), 0.05, vid))
rows.append((3000, "GT", "G", 0.3333, 0.05, "other_way"))
rows.append((4000, "T", "C", 0.4444, 0.05, "twice_again"))
rows.sort(key=lambda r: r[0])
with open("am.tsv", "w") as f:
    f.write("chr\tpos\tREF\tALT\tbeta\tse\tN\tsnp\n")
    for pos, ref, alt, beta, se, vid in rows:
        f.write(f"1\t{pos}\t{ref}\t{alt}\t{beta}\t{se}\t1000\t{vid}\n")
