"""Randomized check of apply_mutations against a deliberately naive string model.

The oracle below rebuilds the mutated sequence base by base with plain Python
strings: slow, but simple enough to be obviously right. If the vectorized
implementation and the oracle ever disagree, the implementation is wrong.
"""
import random

import numpy as np
import pytest

from seqmat import SeqMat

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def oracle(seq: str, start: int, muts):
    """Apply non-overlapping (pos, ref, alt) mutations, any convention, to a + strand string."""
    base = {start + i: b for i, b in enumerate(seq)}
    deleted, inserted = set(), {}
    for pos, ref, alt in muts:
        # strip shared anchor bases (VCF style); insertion goes after the last shared base
        k = 0
        while ref != "-" and alt != "-" and k < min(len(ref), len(alt)) and ref[k] == alt[k]:
            k += 1
        if k:
            r, a = ref[k:] or "-", alt[k:] or "-"
            anchor = pos + k - 1
            p = pos + k
        else:
            r, a, anchor, p = ref, alt, pos, pos
        if r != "-" and a != "-" and len(r) == len(a) == 1:
            base[p] = a
        elif r == "-":
            inserted.setdefault(anchor, []).append(a)
        else:
            for i in range(len(r)):
                deleted.add(p + i)
            if a != "-":
                inserted.setdefault(p, []).append(a)
    out = []
    for pos in range(start, start + len(seq)):
        if pos not in deleted:
            out.append(base[pos])
        out.extend(inserted.get(pos, []))
    return "".join(out)


def random_batch(rng: random.Random, seq: str, start: int, n: int):
    """Non-overlapping random mutations in mixed SeqMat / VCF conventions, with correct refs."""
    muts, pos = [], start + 1
    end = start + len(seq) - 6
    while len(muts) < n and pos < end:
        pos += rng.randint(2, 8)
        if pos >= end:
            break
        off = pos - start
        here = seq[off]
        kind = rng.choice(["snp", "ins", "del", "vcf_ins", "vcf_del"])
        if kind == "snp":
            muts.append((pos, here, rng.choice([b for b in "ACGT" if b != here])))
        elif kind == "ins":
            muts.append((pos, "-", "".join(rng.choices("ACGT", k=rng.randint(1, 4)))))
        elif kind == "del":
            k = rng.randint(1, 3)
            muts.append((pos, seq[off:off + k], "-"))
            pos += k
        elif kind == "vcf_ins":
            muts.append((pos, here, here + "".join(rng.choices("ACGT", k=rng.randint(1, 4)))))
        else:
            k = rng.randint(1, 3)
            muts.append((pos, seq[off:off + k + 1], here))
            pos += k
    return muts


@pytest.mark.parametrize("seed", range(40))
@pytest.mark.parametrize("rev", [False, True])
def test_apply_mutations_matches_oracle(seed, rev):
    rng = random.Random(seed)
    start = 1000
    seq = "".join(rng.choices("ACGT", k=200))
    muts = random_batch(rng, seq, start, n=rng.randint(1, 15))

    sm = SeqMat(seq, indices=np.arange(start, start + len(seq)))
    if rev:
        sm.reverse_complement()
    sm.apply_mutations(muts)

    expected = oracle(seq, start, muts)
    assert sm.seq == (revcomp(expected) if rev else expected), muts
    # strand flag and reference survive the round trip
    assert sm.rev is rev
    assert sm.alignment()[0].replace("-", "") == (revcomp(seq) if rev else seq)


@pytest.mark.parametrize("rev", [False, True])
def test_mut_type_and_positions(rev):
    sm = SeqMat("ACGTACGTAC", indices=np.arange(1, 11))
    if rev:
        sm.reverse_complement()
    sm.apply_mutations([(2, "C", "T"), (4, "-", "GG"), (7, "GT", "-")])
    by_type = {}
    for row in sm.seq_array:
        by_type.setdefault(row["mut_type"], []).append(int(row["index"]))
    assert sorted(by_type[b"snp"]) == [2]
    assert sorted(by_type[b"ins"]) == [4, 4]
    assert sorted(by_type[b"del"]) == [7, 8]
    # insertions and SNPs are tracked; untouched bases are not
    assert sm.mutated_positions == {2, 4}
