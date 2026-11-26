#!/usr/bin/env python
from __future__ import annotations

import sys

import hail as hl

ht_path, out_path, tmp_dir = sys.argv[1:4]
hl.init(local="local[8]", tmp_dir=tmp_dir, quiet=True)
ht = hl.read_table(ht_path)
ht = ht.filter(hl.len(ht.alleles) == 2)
ht = ht.key_by()
ht = ht.select(
    chrom=ht.locus.contig, pos=ht.locus.position, ref=ht.alleles[0], alt=ht.alleles[1],
    AF=ht.AF, ld_score=ht.ld_score,
)
ht.export(out_path)
