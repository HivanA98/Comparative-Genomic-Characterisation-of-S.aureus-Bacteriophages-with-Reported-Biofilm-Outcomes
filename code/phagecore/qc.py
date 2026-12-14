"""
phagecore.qc
============
Quality-control gates, outlier flagging, and sequence-level deduplication.

This is the layer that was MISSING from the original S1/S2/S4. Its job is to
turn silent corruption into explicit, auditable flags:

  * CDS=0 on a genome large enough to require genes  -> qc_status FAIL_NO_CDS
  * genome size / GC outside profile bounds          -> qc_flags size/gc outlier
  * identical nucleotide sequences across accessions -> duplicate group + one
    representative chosen by a documented, deterministic rule (provenance kept,
    nothing deleted)

Nothing here removes data. It annotates. The researcher decides what to exclude,
which matches a conservative, defensible workflow (and lets the same run serve
both "report prevalence over all genomes" and "analyse unique sequences only").
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Optional

from .genbank_io import ParsedGenome

log = logging.getLogger("phagecore.qc")


@dataclass
class QCResult:
    """QC verdict for one genome."""
    qc_status: str = "PASS"          # PASS | FAIL_NO_CDS | WARN
    qc_flags: list[str] = field(default_factory=list)
    annotation_present: bool = True  # False when only 'source' (no gene/CDS) exists
    duplicate_group: str = ""        # md5-derived group id when in a dup cluster
    is_representative: bool = True    # one True per duplicate group
    note: str = ""


def evaluate_qc(pg: ParsedGenome, seq_len: int, n_cds: int, gc: float,
                profile) -> QCResult:
    """
    Per-genome QC against the host profile's plausibility bounds.

    `profile` supplies: min_cds_genome_size_bp, size_bounds_bp, gc_bounds_pct.
    """
    r = QCResult()
    census = pg.feature_census
    non_source = {k: v for k, v in census.items() if k != "source"}
    r.annotation_present = bool(non_source)

    # --- biologically impossible: large genome, zero CDS ---
    if n_cds == 0 and seq_len >= profile.min_cds_genome_size_bp:
        r.qc_status = "FAIL_NO_CDS"
        if not r.annotation_present:
            r.note = ("annotation absent (only 'source' feature) — re-download a "
                      "RefSeq/annotated version of this accession")
        else:
            present = ", ".join(f"{k}={v}" for k, v in sorted(non_source.items()))
            r.note = (f"0 CDS but other features present ({present}) — CDS likely "
                      f"stored under a non-standard structure; re-download RefSeq "
                      f"or re-annotate (e.g. Pharokka)")
        r.qc_flags.append("no_cds")

    # --- size / GC outlier flags (warn, do not fail) ---
    #
    # v3.8: BOUNDS MAY BE None, AND THAT IS A STATE, NOT A GAP.
    #
    # Bootstrap.yaml sets gc_bounds_pct and size_bounds_bp to null deliberately,
    # with the reason written into the profile: "An envelope derived from nothing
    # would emit PASS on everything, which is a false assurance. S1 writes
    # qc_status = uncalibrated instead."
    #
    # The engine never implemented that. It unpacked the tuple unconditionally,
    # so every Bootstrap run died at the first genome with
    # `TypeError: cannot unpack non-iterable NoneType object` — after the
    # four-source load had already succeeded, which made it look like a parsing
    # fault rather than a missing QC state.
    #
    # The fix is NOT to substitute a default envelope. A borrowed envelope on an
    # uncharacterised set is exactly the false assurance the profile refuses:
    # it would stamp PASS on genomes nothing has calibrated. `uncalibrated` is a
    # fourth qc_status alongside PASS / WARN / FAIL_NO_CDS, and it propagates.
    uncalibrated_axes = []

    if profile.size_bounds_bp is None:
        uncalibrated_axes.append("size")
    else:
        lo_bp, hi_bp = profile.size_bounds_bp
        if seq_len < lo_bp:
            r.qc_flags.append("size_below_expected")
        elif seq_len > hi_bp:
            r.qc_flags.append("size_above_expected")  # e.g. jumbo Twort-like phages

    if profile.gc_bounds_pct is None:
        uncalibrated_axes.append("gc")
    else:
        lo_gc, hi_gc = profile.gc_bounds_pct
        if gc < lo_gc:
            r.qc_flags.append("gc_below_expected")
        elif gc > hi_gc:
            r.qc_flags.append("gc_above_expected")    # e.g. FV3 at 43.5% — verify host

    if uncalibrated_axes:
        r.qc_flags.append("bounds_uncalibrated_" + "_".join(uncalibrated_axes))
        # FAIL_NO_CDS is a biological finding and outranks a missing envelope.
        if r.qc_status == "PASS":
            r.qc_status = "uncalibrated"
            if not r.note:
                r.note = (f"no calibrated envelope for: {', '.join(uncalibrated_axes)}"
                          f" — Bootstrap or draft profile; QC not asserted")

    if r.qc_status == "PASS" and r.qc_flags:
        r.qc_status = "WARN"
    return r


def assign_duplicates(genomes: list[ParsedGenome],
                      prefer_refseq: bool = True) -> list[QCResult]:
    """
    Group genomes with identical nucleotide sequence (seq_md5) and choose ONE
    representative per group.

    Returns a list of QCResult-with-dup-fields-filled, ONE PER INPUT GENOME, in
    the same order as `genomes`. The caller zips it with `genomes` positionally
    and merges each into the per-genome QCResult from evaluate_qc.

    B2 (2026-11-30): the result was previously a {accession: QCResult} dict and
    the representative test was `g.accession == rep.accession`. Both broke when
    two input genomes shared an accession — the same record deposited twice, e.g.
    PneumoniaePhage NC_014036.1 under folder names KP15 and P15: the dict
    collapsed them to a single entry, and the accession test marked BOTH
    representative, so `~is_representative` could drop neither and the distinct
    count inflated by one (58 rows / 57 genomes). Two genomes sharing an
    accession now each receive their own verdict and exactly one is
    representative. Nothing is removed — the non-representative row is kept and
    flagged, matching this module's contract.

    REVISED 2026-11-30: the first fix keyed an intermediate dict on `id(g)` and
    tested `g is rep`. That swapped an accession collision for an identity one —
    the same object passed twice yields TWO representatives. Both the grouping
    and the representative test are now POSITIONAL (index into `genomes`), which
    cannot collide, so the invariant no longer depends on the caller never
    aliasing a genome.

    Representative rule (deterministic, documented in SUPPLEMENTARY):
      prefer_refseq=True  -> keep the RefSeq (NC_) copy; uniform NCBI annotation
                             maximises keyword recall in S2/S4. This matches the
                             22-phage validated set, which is RefSeq-dominant.
      prefer_refseq=False -> keep the primary INSDC deposit (original, citable).
      Ties broken by accession then source_file, so two genomes sharing an
      accession still order deterministically (stable, reproducible).
    """
    # KEYED BY POSITION, NOT BY OBJECT. The first B2 fix keyed an intermediate
    # dict on `id(g)` and tested `g is rep`. That removed the accession
    # collision but introduced an identity one: pass the SAME object twice and
    # both entries share a key and both satisfy `g is rep`, so the group reports
    # TWO representatives — measured, 2 of 2. The caller cannot currently do it
    # (both S1 paths build one shim per row), but "exactly one representative
    # per group" is the invariant this function exists to hold, and it must not
    # depend on the caller never aliasing. An index cannot collide.
    by_md5: dict[str, list[int]] = {}
    for i, g in enumerate(genomes):
        by_md5.setdefault(g.seq_md5, []).append(i)

    out: list[Optional[QCResult]] = [None] * len(genomes)
    for md5, idxs in by_md5.items():
        if len(idxs) == 1:
            out[idxs[0]] = QCResult(duplicate_group="", is_representative=True)
            continue
        group_id = md5[:10]

        def sort_key(i: int):
            # provenance preference, then accession, then source_file so two
            # genomes sharing an accession still order deterministically; the
            # index last so the order never depends on sort stability, even for
            # two entries whose other three keys are identical.
            g = genomes[i]
            pref = (0 if g.is_refseq == prefer_refseq else 1)
            return (pref, g.accession, str(getattr(g, "source_file", "") or ""), i)

        ranked = sorted(idxs, key=sort_key)
        rep_idx = ranked[0]
        rep = genomes[rep_idx]
        others = ", ".join(genomes[i].accession for i in ranked[1:])
        for i in idxs:
            is_rep = (i == rep_idx)
            out[i] = QCResult(
                qc_flags=["duplicate_sequence"] if not is_rep else [],
                duplicate_group=group_id,
                is_representative=is_rep,
                note=(f"identical genome; representative={rep.accession}"
                      if not is_rep else
                      f"representative of duplicate group {group_id} "
                      f"(identical: {others})"),
            )
    assert all(r is not None for r in out), "every input genome must get a verdict"
    return out


def merge_dup_into_qc(qc: QCResult, dup: QCResult) -> QCResult:
    """Fold duplicate-group fields from assign_duplicates into a per-genome QC."""
    qc.duplicate_group = dup.duplicate_group
    qc.is_representative = dup.is_representative
    for fl in dup.qc_flags:
        if fl not in qc.qc_flags:
            qc.qc_flags.append(fl)
    if dup.note:
        qc.note = (qc.note + " | " + dup.note).strip(" |")
    if not dup.is_representative and qc.qc_status == "PASS":
        qc.qc_status = "WARN"
    return qc
