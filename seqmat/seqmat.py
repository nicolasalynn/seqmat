"""SeqMat: genomic sequence matrix with mutation tracking, complement, slicing, and FASTA loading."""
from __future__ import annotations

import copy
import logging
import operator
import os
import threading
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Tuple, Union

import numpy as np
import pysam
from functools import lru_cache

if TYPE_CHECKING:
    import pandas as pd

from .config import get_organism_config

_log = logging.getLogger(__name__)

Mutation = Tuple[int, str, str]

# Byte-level complement table for ``bytes.translate`` (used by complement /
# reverse_complement). Covers upper/lower case and the IUPAC ambiguity codes.
# Bytes not listed (e.g. the '-' sentinel used for inserted-base references)
# map to themselves.
_BYTES_COMPLEMENT = bytes.maketrans(
    b"ACGTRYKMBVDHSWNacgtrykmbvdhswn",
    b"TGCAYRMKVBHDSWNtgcayrmkvbhdswn",
)


def _complement_str(s: str) -> str:
    """Complement (not reverse) a short allele string; '-' is left unchanged."""
    return s.encode("ascii").translate(_BYTES_COMPLEMENT).decode("ascii")


# Open FASTA handles, one per (file, process, thread). Opening is the expensive
# part of a fetch: pysam parses the .fai (and, for bgzipped FASTAs, the .gzi block
# index, ~1 MB for hg38) every time, while the fetch itself takes microseconds.
# pysam handles must not be shared across threads or forked processes, hence the key.
_FASTA_HANDLES: Dict[Tuple[str, int, int], "pysam.FastaFile"] = {}


def _fasta_handle(fasta_path: str) -> "pysam.FastaFile":
    key = (fasta_path, os.getpid(), threading.get_ident())
    fa = _FASTA_HANDLES.get(key)
    if fa is None:
        fa = _FASTA_HANDLES[key] = pysam.FastaFile(fasta_path)
    return fa


def clear_fasta_cache() -> None:
    """Close cached FASTA handles and forget cached regions (e.g. after replacing a FASTA)."""
    for fa in _FASTA_HANDLES.values():
        try:
            fa.close()
        except Exception:  # pragma: no cover - handle from another process/thread
            pass
    _FASTA_HANDLES.clear()
    _fetch_fasta_region.cache_clear()


@lru_cache(maxsize=8)
def _fetch_fasta_region(fasta_path: str, chrom: str, start: int, end: int) -> str:
    """Cached FASTA region fetch. start is 1-based, end is inclusive."""
    return _fasta_handle(fasta_path).fetch(chrom, start - 1, end).upper()


# eq=False: the generated __eq__ would compare numpy arrays inside a tuple and raise
# "truth value of an array is ambiguous". Identity equality (and hashability) instead.
@dataclass(slots=True, eq=False)
class SeqMat:
    """Sequence matrix with indices, mutations (SNP/ins/del), complement, slicing, remove_regions, from_fasta."""

    name: str = field(default="wild_type")
    version: str = field(default="1.0")
    source: str = field(default="Unknown")
    notes: dict = field(default_factory=dict)

    seq_array: np.ndarray = field(init=False, repr=False)
    insertions: Dict[int, List[Tuple[int, str]]] = field(default_factory=lambda: defaultdict(list), init=False, repr=False)
    mutations: List[Dict[str, Any]] = field(default_factory=list, init=False, repr=False)
    mutated_positions: set[int] = field(default_factory=set, init=False, repr=False)
    rev: bool = field(default=False, init=False, repr=False)
    predicted_splicing: Optional["pd.DataFrame"] = field(default=None, init=False, repr=False)
    _cow: bool = field(default=False, init=False, repr=False)

    def __init__(
        self,
        nucleotides: Union[str, np.ndarray] = "",
        indices: Optional[np.ndarray] = None,
        conservation: Optional[np.ndarray] = None,
        reference: Optional[Union[str, np.ndarray]] = None,
        name: str = 'wild_type',
        source: Optional[str] = None,
        version: str = '1.0',
        notes: Optional[dict] = None,
        rev: bool = False,
        seq: Optional[str] = None,
    ) -> None:
        if seq is not None and not nucleotides:
            nucleotides = seq
        self.name = name
        self.version = version
        self.source = source or "Unknown"
        self.notes = notes or {}
        self.rev = rev
        self.predicted_splicing = None
        self._cow = False
        self.insertions = defaultdict(list)
        self.mutations = []
        self.mutated_positions = set()

        # Prepare sequence
        if isinstance(nucleotides, str):
            nts = np.frombuffer(nucleotides.encode('ascii'), dtype='S1')
        else:
            nts = np.asarray(nucleotides, dtype='S1')
        L = len(nts)

        # Indices default to 1-based
        if indices is None:
            indices = np.arange(1, L+1, dtype=np.int64)
        else:
            indices = np.asarray(indices, dtype=np.int64)
        if len(indices) != L:
            raise ValueError(f"Indices length {len(indices)} != sequence length {L}")

        # Structured dtype: 20 bytes per base. mut_type only ever holds
        # b'', b'snp', b'ins' or b'del', so S3 (it was S10: 27 bytes per base).
        dtype = np.dtype([
            ('nt', 'S1'), ('index', np.int64), ('subidx', np.int16),
            ('ref', 'S1'), ('cons', np.float32), ('mut_type', 'S3'), ('valid', bool)
        ])
        arr = np.zeros(L, dtype=dtype)
        arr['nt'] = nts
        arr['index'] = indices
        arr['subidx'] = 0

        # Reference
        if reference is None:
            arr['ref'] = nts
        else:
            if isinstance(reference, str):
                ref_arr = np.frombuffer(reference.encode('ascii'), dtype='S1')
            else:
                ref_arr = np.array(reference, dtype='S1')
            if len(ref_arr) != L:
                raise ValueError("Reference length mismatch")
            arr['ref'] = ref_arr

        # Conservation
        if conservation is not None:
            cons = np.asarray(conservation, dtype=np.float32)
            if len(cons) != L:
                raise ValueError("Conservation length mismatch")
            arr['cons'] = cons
        else:
            arr['cons'] = 0.0

        arr['mut_type'] = b''
        arr['valid'] = arr['nt'] != b'-'
        self.seq_array = arr

    @classmethod
    def from_fasta(
        cls,
        genome: str,
        chrom: str,
        start: int,
        end: int,
        source_fasta: Optional[Path] = None,
        **kwargs
    ) -> SeqMat:
        """
        Load a genomic interval from FASTA.

        Args:
            genome: Genome identifier (e.g. 'hg38')
            chrom: Chromosome name
            start: Start position (1-based)
            end: End position (1-based, inclusive)
            source_fasta: Path to the FASTA file. If None, uses 'fasta_full_genome' from config.
            **kwargs: Additional arguments for SeqMat constructor

        Returns:
            SeqMat object containing the requested sequence
        """
        if source_fasta is None:
            config = get_organism_config(genome)
            # Prefer single full-genome FASTA (no per-chromosome split needed)
            source_fasta = config.get('fasta_full_genome') or config.get('fasta')
            if source_fasta is None:
                raise ValueError(
                    f"No FASTA configured for genome '{genome}'. Set 'fasta_full_genome' or 'fasta' in config. "
                    f"Run setup_genomics_data() or set_fasta_path()."
                )

        seq = _fetch_fasta_region(str(source_fasta), chrom, start, end)
        # pysam silently truncates at the contig end, so size indices from the result.
        indices = np.arange(start, start + len(seq), dtype=np.int64)
        kwargs.setdefault("name", f"{chrom}:{start}-{end}")
        return cls(nucleotides=seq, indices=indices, source=genome, **kwargs)

    @classmethod
    def from_fasta_file(cls, fasta_path: Union[str, Path], chrom: str, start: int, end: int, **kwargs) -> SeqMat:
        """Load a genomic interval directly from a FASTA file path"""
        seq = _fetch_fasta_region(str(fasta_path), chrom, start, end)
        indices = np.arange(start, start + len(seq), dtype=np.int64)
        kwargs.setdefault("name", f"{chrom}:{start}-{end}")
        return cls(nucleotides=seq, indices=indices, **kwargs)

    def __len__(self) -> int:
        """Return the number of valid bases in the sequence."""
        return int(self.seq_array['valid'].sum())

    def __repr__(self) -> str:
        """Return a concise representation of the SeqMat object."""
        return f"<SeqMat {self.name}: {len(self)} bp, {len(self.mutated_positions)} muts>"

    @property
    def seq(self) -> str:
        """Return the current sequence as a string (only valid bases)."""
        return self.seq_array['nt'][self.seq_array['valid']].tobytes().decode()

    @property
    def reference_seq(self) -> str:
        """Return the reference sequence as a string (only valid bases)."""
        return self.seq_array['ref'][self.seq_array['valid']].tobytes().decode()

    def alignment(self) -> Tuple[str, str]:
        """Return gapped reference and mutated sequences aligned to each other.

        Deletions appear as '-' in the mutated string, insertions appear as '-'
        in the reference string, and SNPs show the differing bases at the same
        position.

        Returns:
            (reference, mutated) tuple of equal-length strings.
        """
        arr = self.seq_array
        ref = arr['ref'].tobytes().decode()
        mut = np.where(arr['valid'], arr['nt'], b'-').tobytes().decode()
        return ref, mut

    @property
    def index(self) -> np.ndarray:
        """Return the genomic indices of valid bases."""
        return self.seq_array['index'][self.seq_array['valid']]

    @property
    def mutation_vector(self) -> np.ndarray:
        """Return a binary vector indicating mutated positions (1=mutated, 0=not mutated)."""
        valid_mask = self.seq_array['valid']
        indices = self.seq_array['index'][valid_mask]
        mutated_array = np.array(list(self.mutated_positions), dtype=np.int64)
        return np.isin(indices, mutated_array).astype(np.int8)

    def _ensure_writable(self) -> None:
        """Copy seq_array if it is shared via copy-on-write."""
        if self._cow:
            self.seq_array = self.seq_array.copy()
            self._cow = False

    def __deepcopy__(self, memo: dict) -> SeqMat:
        """COW-aware deep copy — shares seq_array, copies on first write."""
        new = object.__new__(type(self))
        new.name = self.name
        new.version = self.version
        new.source = self.source
        new.notes = copy.deepcopy(self.notes, memo)
        new.rev = self.rev
        new.predicted_splicing = copy.deepcopy(self.predicted_splicing, memo)
        new.insertions = copy.deepcopy(self.insertions, memo)
        new.mutations = copy.deepcopy(self.mutations, memo)
        new.mutated_positions = set(self.mutated_positions)
        # COW: share seq_array
        new.seq_array = self.seq_array
        new._cow = True
        self._cow = True
        return new

    def clone(self, start: Optional[int] = None, end: Optional[int] = None) -> SeqMat:
        """
        Create a copy of this SeqMat, optionally sliced to a specific range.

        Args:
            start: Start position (genomic coordinate)
            end: End position (genomic coordinate)

        Returns:
            A new SeqMat object
        """
        new = copy.copy(self)
        new.notes = copy.deepcopy(self.notes)
        new.insertions = copy.deepcopy(self.insertions)
        new.mutations = copy.deepcopy(self.mutations)
        new.mutated_positions = set(self.mutated_positions)
        if start is not None or end is not None:
            lo = start if start is not None else self.index.min()
            hi = end if end is not None else self.index.max()
            lo, hi = min(lo, hi), max(lo, hi)
            mask = (self.seq_array['index'] >= lo) & (self.seq_array['index'] <= hi)
            new.seq_array = self.seq_array[mask].copy()
            new._cow = False
        else:
            # COW: share seq_array, copy on first write
            new.seq_array = self.seq_array
            new._cow = True
            self._cow = True
        return new

    def __getitem__(
        self, key: Union[int, slice, Tuple[int, int]]
    ) -> Union[np.void, SeqMat]:
        """
        Access sequence by genomic position or range.
        
        Args:
            key: Position (int), slice, or (start, end) tuple
            
        Returns:
            Single base record (if int) or new SeqMat (if slice/tuple)
        """
        if isinstance(key, slice):
            return self.clone(key.start, key.stop)
        if isinstance(key, tuple) and len(key) == 2:
            return self.clone(*key)
        try:
            # operator.index accepts any integer-like (int, np.int64, ...), unlike
            # isinstance(key, int), which rejects NumPy integers.
            pos = operator.index(key)
        except TypeError:
            raise TypeError("Index must be int, slice or (start,end)") from None
        hits = np.flatnonzero(self.seq_array['index'] == pos)
        if hits.size == 0:
            raise KeyError(f"{pos} not in SeqMat")
        return self.seq_array[hits[0]]

    def _classify_mutation(self, ref: str, alt: str) -> str:
        """Classify a mutation type based on reference and alternate alleles."""
        if ref == '-':
            return 'ins'
        if alt == '-':
            return 'del'
        if len(ref) == len(alt) == 1:
            return 'snp'
        return 'complex'

    @staticmethod
    def _all_simple_snps(muts: List[Mutation]) -> bool:
        """Fast guard: True iff every mutation is a single-base SNP (no '-')."""
        # Tight C-level any/all over a generator — faster than an explicit loop.
        DASH = '-'
        return all(
            len(ref) == 1 and len(alt) == 1 and ref != DASH and alt != DASH
            for _, ref, alt in muts
        )

    def _validate_mutation_batch(
        self,
        muts: List[Mutation],
        *,
        allow_multiple_insertions: bool = True
    ) -> bool:
        """
        Ensure no two mutations in batch have overlapping reference spans.

        Args:
            muts: List of (pos, ref, alt) tuples
            allow_multiple_insertions: Whether to allow multiple insertions at same position
            
        Returns:
            True if valid, False if conflicts found
        """
        # Fast path: when every mutation is a single-base SNP, two of them conflict
        # iff they share a position. O(N) — no span construction, no sort.
        if self._all_simple_snps(muts):
            seen: dict = {}
            for i, (pos, _, _) in enumerate(muts):
                if pos in seen:
                    _log.warning(
                        "Found conflicting mutations:\n  #%d: %s  <-->  #%d: %s",
                        seen[pos], muts[seen[pos]], i, muts[i],
                    )
                    return False
                seen[pos] = i
            return True

        # General path: sweep-line sort by start; an interval overlaps with an
        # earlier one iff it overlaps with the max-end-so-far one.
        spans = []
        for i, (pos, ref, alt) in enumerate(muts):
            is_ins = (ref == '-')
            if is_ins:
                start, end = pos, pos
            else:
                start, end = pos, pos + len(ref) - 1
            spans.append((start, end, i, is_ins))
        spans.sort(key=lambda s: (s[0], s[1]))

        conflicts: List[Tuple[int, int]] = []
        max_end = -1
        max_end_owner = -1
        max_end_is_ins = False
        for sb, eb, ib, is_ins_b in spans:
            if sb <= max_end:
                if not (is_ins_b and max_end_is_ins and allow_multiple_insertions):
                    conflicts.append((max_end_owner, ib))
            if eb > max_end:
                max_end = eb
                max_end_owner = ib
                max_end_is_ins = is_ins_b

        if conflicts:
            lines = ["Found conflicting mutations:"]
            for ia, ib in conflicts:
                lines.append(f"  #{ia}: {muts[ia]}  <-->  #{ib}: {muts[ib]}")
            _log.warning("\n".join(lines))
            return False

        return True

    @staticmethod
    def _normalize_mutation(pos: int, ref: str, alt: str) -> Tuple[int, str, str]:
        """Trim the shared leading bases of ``ref``/``alt`` (VCF-style anchors).

        ``(4, 'T', 'TGG')`` and ``(4, '-', 'GG')`` both mean "insert GG after
        position 4". Trimming the anchor base moves ``pos`` one to the right, so
        for a pure insertion we step back to the last shared base: SeqMat
        insertions are placed *after* their position.
        """
        trimmed = False
        while ref != '-' and alt != '-' and ref[0] == alt[0]:
            pos += 1
            ref = ref[1:] or '-'
            alt = alt[1:] or '-'
            trimmed = True
        if trimmed and ref == '-' and alt != '-':
            pos -= 1
        return pos, ref, alt

    def apply_mutations(
        self,
        mutations: Union[Mutation, List[Mutation]],
        *,
        permissive_ref: bool = False
    ) -> SeqMat:
        """
        Apply SNPs/insertions/deletions to the sequence.

        Mutations are always defined relative to the positive strand, with 1-based
        genomic positions. Both conventions are accepted for indels:

        * SeqMat style: ``(pos, '-', 'GG')`` inserts after ``pos``;
          ``(pos, 'CA', '-')`` deletes ``pos`` and ``pos + 1``.
        * VCF style (shared anchor base): ``(pos, 'T', 'TGG')``, ``(pos, 'TCA', 'T')``.

        Reference alleles are checked against the sequence for SNPs *and* deletions
        unless ``permissive_ref=True``. All checks run before anything is written,
        so a batch that fails validation leaves the sequence untouched.

        Args:
            mutations: Single mutation or list of (pos, ref, alt) tuples
            permissive_ref: If True, skip reference validation

        Returns:
            Self (for chaining)
        """
        if isinstance(mutations, tuple):
            mutations = [mutations]
        else:
            mutations = list(mutations)
        if not self._validate_mutation_batch(mutations):
            return self

        self._ensure_writable()

        # Bounds from the first/last valid base. Works for either strand orientation.
        valid_index = self.seq_array['index'][self.seq_array['valid']]
        if len(valid_index):
            index_min, index_max = sorted((int(valid_index[0]), int(valid_index[-1])))
        else:
            index_min, index_max = 0, -1

        # Normalize, classify, and bucket. Pure SNPs share one vectorized fast path;
        # everything else is applied one at a time.
        snp_batch: List[Tuple[int, str, str]] = []
        snp_records: List[Dict[str, Any]] = []
        other: List[Tuple[int, str, str, str]] = []
        for pos, ref, alt in mutations:
            pos, ref, alt = self._normalize_mutation(pos, ref, alt)
            if ref == '-' and alt == '-':
                continue
            if pos < index_min or pos > index_max:
                continue
            if ref != '-' and alt != '-' and len(ref) == 1 and len(alt) == 1:
                snp_batch.append((pos, ref, alt))
                snp_records.append({'pos': pos, 'ref': ref, 'alt': alt, 'type': 'snp'})
            else:
                other.append((pos, ref, alt, self._classify_mutation(ref, alt)))

        if not other:
            # SNP-only batch: works on either strand without flipping the array
            # (see _substitute_batch), so no O(sequence length) copies.
            applied = self._substitute_batch(snp_batch, permissive_ref)
            self.mutations.extend(rec for rec, ok in zip(snp_records, applied) if ok)
            return self

        # Indels change the array's shape, which is simplest on the + strand.
        # Flip once, apply everything, flip back (also on error).
        flip = self.rev
        if flip:
            self.reverse_complement()
        try:
            if not permissive_ref:
                for pos, ref, _, typ in other:
                    if typ in ('del', 'complex'):
                        self._check_span_ref(pos, ref)
            applied = self._substitute_batch(snp_batch, permissive_ref)
            self.mutations.extend(rec for rec, ok in zip(snp_records, applied) if ok)
            # Deletions only flip flags; insertions all go in with one array rebuild.
            for pos, ref, alt, typ in other:
                if typ in ('del', 'complex'):
                    self._delete(pos, ref)
            self._insert_many([(pos, alt) for pos, _, alt, typ in other if typ in ('ins', 'complex')])
            self.mutations.extend(
                {'pos': pos, 'ref': ref, 'alt': alt, 'type': typ} for pos, ref, alt, typ in other
            )
        finally:
            if flip:
                self.reverse_complement()
        return self

    def _ascending_view(self) -> Tuple[np.ndarray, bool]:
        """Return ``(view, is_rev)`` where ``view`` is ``seq_array`` in ascending
        genomic order. On the reverse strand this is a reversed *view* (no copy),
        so writes through it land in ``seq_array``. The bases in it are still the
        stored (complemented) ones."""
        if self.rev:
            return self.seq_array[::-1], True
        return self.seq_array, False

    def _substitute_batch(
        self, snps: List[Tuple[int, str, str]], permissive: bool
    ) -> np.ndarray:
        """Apply many single-base substitutions in one vectorized pass.

        All entries must be (pos, ref, alt) with ``len(ref) == len(alt) == 1`` and
        neither equal to the ``'-'`` sentinel, alleles given on the + strand.
        Returns a bool array of length ``len(snps)`` indicating which mutations were
        actually applied (positions not in the index, e.g. removed by splicing,
        are skipped). Raises ``ValueError`` on a reference mismatch, before writing.
        """
        m = len(snps)
        applied = np.zeros(m, dtype=bool)
        if m == 0 or len(self.seq_array) == 0:
            return applied

        arr, is_rev = self._ascending_view()
        positions = np.fromiter((s[0] for s in snps), dtype=np.int64, count=m)
        ref_bytes = ''.join(s[1] for s in snps).encode('ascii')
        alt_bytes = ''.join(s[2] for s in snps).encode('ascii')
        if is_rev:
            # The array stores the - strand: compare/write complemented alleles.
            ref_bytes = ref_bytes.translate(_BYTES_COMPLEMENT)
            alt_bytes = alt_bytes.translate(_BYTES_COMPLEMENT)
        refs = np.frombuffer(ref_bytes, dtype='S1')
        alts = np.frombuffer(alt_bytes, dtype='S1')

        arr_idx = arr['index']
        n = len(arr_idx)
        idxs = np.searchsorted(arr_idx, positions, side='left')
        present = (idxs < n) & (arr_idx[np.minimum(idxs, n - 1)] == positions)
        if not present.any():
            return applied

        sel_idxs = idxs[present]
        if not permissive:
            mismatch = arr['ref'][sel_idxs] != refs[present]
            if mismatch.any():
                bad_pos = int(positions[present][mismatch][0])
                raise ValueError(
                    f"Ref mismatch @{bad_pos}. Use apply_mutations(..., permissive_ref=True) "
                    "to skip reference validation."
                )

        arr['nt'][sel_idxs] = alts[present]
        arr['mut_type'][sel_idxs] = b'snp'
        self.mutated_positions.update(positions[present].tolist())
        applied[present] = True
        return applied

    def _span_rows(self, pos: int, length: int) -> np.ndarray:
        """Row numbers of the reference (subidx == 0) bases in ``[pos, pos+length-1]``.
        Requires the array to be in ascending order (+ strand)."""
        idx = self.seq_array['index']
        lo = np.searchsorted(idx, pos, side='left')
        hi = np.searchsorted(idx, pos + length - 1, side='right')
        rows = np.arange(lo, hi)
        return rows[self.seq_array['subidx'][lo:hi] == 0]

    def _check_span_ref(self, pos: int, ref: str) -> None:
        """Raise ``ValueError`` if the stored reference over a deletion span disagrees with ``ref``."""
        rows = self._span_rows(pos, len(ref))
        if rows.size == 0:
            return
        offsets = self.seq_array['index'][rows] - pos
        expected = np.frombuffer(ref.encode('ascii'), dtype='S1')[offsets]
        mismatch = self.seq_array['ref'][rows] != expected
        if mismatch.any():
            bad = int(self.seq_array['index'][rows][mismatch][0])
            raise ValueError(
                f"Ref mismatch @{bad} in deletion ({pos}, {ref!r}). Use "
                "apply_mutations(..., permissive_ref=True) to skip reference validation."
            )

    def _insert(self, pos: int, seq: str) -> None:
        """Insert ``seq`` after genomic position ``pos`` (array must be on the + strand)."""
        self._insert_many([(pos, seq)])

    def _insert_many(self, items: List[Tuple[int, str]]) -> None:
        """Insert several ``(pos, seq)`` after their positions in one array rebuild.

        Each insertion into a NumPy array is an O(n) copy, so inserting them one at
        a time costs O(n * k). ``np.insert`` with all target offsets does a single
        copy. It orders equal offsets stably, so several insertions after the same
        base keep the order they were given in (matching their ``subidx``).
        """
        if not items:
            return
        dtype = self.seq_array.dtype
        chunks = []
        anchors = []
        for pos, seq in items:
            subid = len(self.insertions[pos]) + 1
            self.insertions[pos].append((subid, seq))
            e = np.zeros(len(seq), dtype=dtype)
            e['nt'] = np.frombuffer(seq.encode('ascii'), dtype='S1')
            e['index'] = pos
            e['subidx'] = subid
            e['ref'] = b'-'
            e['mut_type'] = b'ins'
            e['valid'] = True
            chunks.append(e)
            anchors.append(np.full(len(seq), pos, dtype=np.int64))
        offsets = np.searchsorted(self.seq_array['index'], np.concatenate(anchors), side='right')
        self.seq_array = np.insert(self.seq_array, offsets, np.concatenate(chunks))
        self.mutated_positions.update(pos for pos, _ in items)

    def _delete(self, pos: int, ref: str) -> None:
        """Mark the reference bases in ``[pos, pos+len(ref)-1]`` as deleted (+ strand)."""
        rows = self._span_rows(pos, len(ref))
        self.seq_array['valid'][rows] = False
        self.seq_array['mut_type'][rows] = b'del'

    def _complement_in_place(self) -> None:
        """Complement ``nt`` and ``ref`` in place using ``bytes.translate``.

        ~10x faster than numpy fancy indexing for the typical sequence sizes we see.
        """
        for col in ('nt', 'ref'):
            c = self.seq_array[col]
            c[:] = np.frombuffer(c.tobytes().translate(_BYTES_COMPLEMENT), dtype='S1')

    def complement(self, copy: bool = False) -> SeqMat:
        """Complement the sequence (A<->T, C<->G) in place or return a copy.

        Both the current bases and the stored reference are complemented, so
        ``seq`` and ``reference_seq`` always describe the same strand.
        """
        target = self.clone() if copy else self
        target._ensure_writable()
        target._complement_in_place()
        return target

    def reverse_complement(self, copy: bool = False) -> SeqMat:
        """Reverse-complement the sequence in place or return a copy.

        ``nt`` and ``ref`` are complemented as well, and ``rev`` is toggled.
        """
        target = self.clone() if copy else self
        target._ensure_writable()
        # One contiguous copy of the reversed records, then complement two columns.
        # Measured ~3x faster than reversing column by column: assigning a strided
        # field view is about as slow as copying the whole record slab.
        target.seq_array = target.seq_array[::-1].copy()
        target._complement_in_place()
        target.rev = not target.rev
        return target

    def remove_regions(self, regions: List[Tuple[int, int]]) -> SeqMat:
        """
        Excise given genomic intervals (inclusive on both ends).

        Args:
            regions: List of (start, end) tuples to remove

        Returns:
            New SeqMat with regions removed
        """
        src = self.seq_array
        indices = src['index']
        n = len(indices)
        remove = np.zeros(n, dtype=bool)

        ascending = n < 2 or indices[0] <= indices[-1]
        sorted_idx = indices if ascending else indices[::-1]

        for lo, hi in regions:
            lo, hi = min(lo, hi), max(lo, hi)
            i = np.searchsorted(sorted_idx, lo)
            j = np.searchsorted(sorted_idx, hi, side='right')
            if ascending:
                remove[i:j] = True
            else:
                remove[n - j:n - i] = True

        # Build the new SeqMat directly (no COW clone). A single boolean index over
        # the record array measured ~12x faster than filtering column by column.
        new = copy.copy(self)
        new.notes = copy.deepcopy(self.notes)
        new.insertions = copy.deepcopy(self.insertions)
        new.mutations = list(self.mutations)
        new.mutated_positions = set(self.mutated_positions)
        new._cow = False
        new.seq_array = src[~remove]
        return new

    def summary(self) -> str:
        """Return a summary of the SeqMat object."""
        return (f"SeqMat '{self.name}': {len(self)}bp valid, mutations={len(self.mutations)}, "
                f"inserts at {list(self.insertions.keys())}")

    def to_dict(self) -> Dict[str, Any]:
        """Convert SeqMat to a dictionary representation."""
        return {
            'name': self.name,
            'sequence': self.seq,
            'reference': self.reference_seq,
            'mutations': self.mutations,
            'length': len(self),
            'mutated_positions': list(self.mutated_positions)
        }
    
    def to_fasta(self, wrap: int = 80) -> str:
        """
        Export sequence in FASTA format.
        
        Args:
            wrap: Line length for sequence wrapping
            
        Returns:
            FASTA-formatted string
        """
        header = f">{self.name}"
        if self.mutations:
            header += f" mutations={len(self.mutations)}"
        
        seq = self.seq
        lines = [header]
        for i in range(0, len(seq), wrap):
            lines.append(seq[i:i+wrap])
        
        return '\n'.join(lines)
    
    def reset_mutation_vector(self) -> None:
        """
        Reset mutation tracking (mutated_positions, mut_type) while preserving
        the current nucleotides (nt) and reference info.
        This means the current sequence becomes the new baseline.
        """
        self._ensure_writable()
        # Clear existing mutation annotations
        self.seq_array['ref'] = self.seq_array['nt']    # new reference = current nt
        self.seq_array['mut_type'] = b''                # clear mutation type
        self.insertions.clear()                         # clear insertion tracking
        self.mutations.clear()                          # clear mutation history
        self.mutated_positions.clear()                  # clear mutation set


    # ---------- Fast I/O ----------
    def save_seqmat(self, path: Union[str, Path], *, compressed: bool = False) -> Path:
        """
        Save the entire SeqMat to a single .npz (fast).
        - The structured seq_array is stored verbatim (zero copy conversion).
        - Python containers (insertions, mutations, mutated_positions, notes) are pickled.
        - If predicted_splicing exists, it is saved to a sibling .parquet file.

        Args:
            path: target file path ('.npz' will be appended if missing)
            compressed: if True, use np.savez_compressed (slower, smaller)

        Returns:
            The written .npz Path
        """
        path = Path(path)
        if path.suffix.lower() != ".npz":
            path = path.with_suffix(".npz")

        meta = {
            "name": self.name,
            "version": self.version,
            "source": self.source,
            "rev": self.rev,
            "has_predicted_splicing": self.predicted_splicing is not None,
        }

        # For maximum speed, use np.savez (zip, no deflate). Set allow_pickle=True for load.
        saver = np.savez_compressed if compressed else np.savez

        # Write atomically: write a temp file, then rename over the target.
        # Pass an open file handle: given a *path* that doesn't end in ".npz",
        # np.savez silently appends ".npz", so the rename would miss the file.
        tmp = path.with_name(path.name + ".tmp")
        with open(tmp, "wb") as fh:
            saver(
                fh,
                seq_array=self.seq_array,                                 # structured array
                meta=np.array(meta, dtype=object),                        # small dict (pickled)
                notes=np.array(self.notes, dtype=object),                 # user metadata (pickled)
                insertions=np.array(dict(self.insertions), dtype=object), # defaultdict(list) (pickled)
                mutations=np.array(self.mutations, dtype=object),         # list[dict] (pickled)
                mutated_positions=np.array(list(self.mutated_positions), dtype=np.int64),
            )
        os.replace(tmp, path)

        # Save DataFrame separately if present (fast columnar)
        if self.predicted_splicing is not None:
            self.predicted_splicing.to_parquet(path.with_suffix(".parquet"), index=False)

        return path

    @classmethod
    def read_seqmat(cls, path: Union[str, Path]) -> "SeqMat":
        """
        Load a SeqMat saved by save_seqmat() (fast).
        Returns:
            SeqMat instance with all fields restored.
        """
        path = Path(path)
        if path.suffix.lower() != ".npz":
            path = path.with_suffix(".npz")

        # Build a blank instance and populate directly to avoid recomputing arrays
        obj = object.__new__(cls)
        with np.load(path, allow_pickle=True) as z:
            meta = z["meta"].item()
            obj.seq_array = z["seq_array"]
            obj.notes = z["notes"].item()
            obj.insertions = defaultdict(list, z["insertions"].item())
            obj.mutations = z["mutations"].tolist()
            obj.mutated_positions = set(z["mutated_positions"].tolist())
        obj.name = meta.get("name", "wild_type")
        obj.version = meta.get("version", "1.0")
        obj.source = meta.get("source", "Unknown")
        obj.rev = bool(meta.get("rev", False))
        obj.predicted_splicing = None
        parquet = path.with_suffix(".parquet")
        if meta.get("has_predicted_splicing") and parquet.exists():
            import pandas as pd
            obj.predicted_splicing = pd.read_parquet(parquet)
        obj._cow = False
        return obj