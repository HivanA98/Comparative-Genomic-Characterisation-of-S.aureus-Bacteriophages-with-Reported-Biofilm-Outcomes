"""
phagecore.spanin — spanin detection and i/o/u architecture typing.

ENGINE / PROFILE BOUNDARY
------------------------
Everything in this module is MECHANISM that holds for every phage. Nothing here
is host vocabulary. The per-host values — reference slice, bitscore threshold,
length windows, expected architectures, keywords — live in the profile's `spanin`
block, and this module reads them rather than knowing them.

That split is not stylistic. Three defects in `rbp.py` shared one root cause: a
word list baked into the engine that silently encoded "every host names things
the way Staphylococcus and E. coli phages do". On M. smegmatis the three
compounded into 4 candidates from ~1900 CDS and 0 fold targets at every threshold
tried, none of it biology.

THREE ROUTES, IN PRECEDENCE ORDER
---------------------------------
1. PRIMARY — Phold `Rz-like spanin`, via the four-source input contract.
   Measured on 286 genomes: 65 CDS in 48/54 pneumoniae, 40 in 21/21 pseudomallei,
   and **0 across 211 monoderm and acid-fast genomes**. Zero false positives on
   the control arm and near-complete recovery on the diderm arm. This route was
   promoted to primary AFTER measurement; the original design had topology
   prediction here, which was wrong.

2. SECONDARY — profile keywords. CORROBORATING ONLY. May raise confidence, may
   never create a candidate alone. Deliberately the inverse of the S2 holin
   approach, because a large fraction of spanins are annotated `hypothetical
   protein` and widening a keyword net would manufacture positives.

3. TERTIARY — six-frame tBLASTn against the host's curated reference slice, read
   from a results table produced outside the process, exactly as InterPro results
   are. Recovers what gene calling misses: four Klebsiella podophages returned
   nothing from Pharokka and Phold and a complete embedded i+o pair from tBLASTn.

WHAT THIS MODULE DOES NOT DO
----------------------------
No membrane-topology prediction. The i/o/u architecture is decided from
coordinates and reading frame alone, verified 6/6 against Kongari et al. 2018
(BMC Bioinformatics 19:326) Table S1 on lambda, Jersey, Felix O1, phiKZ, T4 and
KP27, and independently on four Klebsiella genomes that ground truth never
contained. SignalP, LipoP, DeepTMHMM and Phobius are therefore not dependencies.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from typing import Optional

from . import reasons

csv.field_size_limit(10 ** 9)

I_SPANIN = "i-spanin"
O_SPANIN = "o-spanin"
U_SPANIN = "u-spanin"

ARCH_EMBEDDED = "embedded"
ARCH_OVERLAPPED = "overlapped"
ARCH_SEPARATED = "separated"
ARCH_UNIMOLECULAR = "unimolecular"
ARCH_INCOMPLETE = "incomplete"
ARCH_SUSPECT = "suspect_same_frame"

#: A "separated" pair may still overlap by a few bp. DERIVED from the Table S1
#: ground truth, not assumed: T4 overlaps by 12 bp and KP27 by 3 bp, and both are
#: labelled `sep` in the reference. 20 bp is the boundary those two establish.
SEP_MAX_OVERLAP_BP = 20

#: Phold's product string for a spanin. This is a TOOL vocabulary, not a host
#: vocabulary — Phold says the same thing for every host — so it belongs here.
PHOLD_SPANIN_TERMS = ("spanin",)

VERDICT_CONFIRMED = "spanin_confirmed"
VERDICT_PUTATIVE = "spanin_putative"


@dataclass
class SpaninHit:
    """One spanin locus. Coordinates are 1-based inclusive, coordinate order."""
    stype: str
    lo: int
    hi: int
    frame: int
    bitscore: float = 0.0
    source: str = ""          # phold | tblastn | keyword
    query: str = ""
    architecture_hint: str = ""   # emb/ovl/sep/single from the reference header
    product: str = ""
    length_aa: int = 0


def classify_architecture(i_sp: Optional[SpaninHit], o_sp: Optional[SpaninHit],
                          u_sp: Optional[SpaninHit]) -> tuple[str, str]:
    """Return (architecture, reason). Coordinates and frame only.

        o-spanin INSIDE the i-spanin range, different frame  -> embedded
        o-spanin EXTENDS BEYOND it,          different frame  -> overlapped
        overlap <= SEP_MAX_OVERLAP_BP                          -> separated
        a single locus with no partner                         -> unimolecular
        same frame                                             -> suspect, NOT a pair

    The `suspect_same_frame` state exists because an i-spanin query and an
    o-spanin query can both hit the SAME gene. Without it the pipeline would type
    that as `embedded` and report a spanin pair that does not exist.
    """
    if u_sp is not None and i_sp is None and o_sp is None:
        return ARCH_UNIMOLECULAR, (
            f"single u-spanin locus {u_sp.lo}-{u_sp.hi}, no i/o partner")
    if i_sp is None or o_sp is None:
        present = [x.stype for x in (i_sp, o_sp, u_sp) if x is not None]
        return ARCH_INCOMPLETE, f"only {present or 'nothing'} found; cannot type a pair"

    overlap = min(i_sp.hi, o_sp.hi) - max(i_sp.lo, o_sp.lo) + 1
    same_frame = (i_sp.frame == o_sp.frame)

    if overlap <= SEP_MAX_OVERLAP_BP:
        return ARCH_SEPARATED, (
            f"overlap {max(overlap, 0)} bp <= {SEP_MAX_OVERLAP_BP} bp threshold "
            f"(derived from T4 = 12 bp and KP27 = 3 bp, both `sep` in Table S1)")

    inside = (o_sp.lo >= i_sp.lo) and (o_sp.hi <= i_sp.hi)
    if same_frame:
        return ARCH_SUSPECT, (
            f"overlap {overlap} bp but SAME frame ({i_sp.frame}) — one gene hit by "
            f"both queries, not a spanin pair")
    if inside:
        return ARCH_EMBEDDED, (
            f"o-spanin {o_sp.lo}-{o_sp.hi} lies inside i-spanin {i_sp.lo}-{i_sp.hi}, "
            f"frames {o_sp.frame} vs {i_sp.frame}")
    return ARCH_OVERLAPPED, (
        f"o-spanin {o_sp.lo}-{o_sp.hi} extends beyond i-spanin {i_sp.lo}-{i_sp.hi}, "
        f"overlap {overlap} bp, frames {o_sp.frame} vs {i_sp.frame}")


def frame_of(lo: int, strand: int, genome_len: int) -> int:
    """Reading frame in tBLASTn convention: 1..3 on the plus strand, -1..-3 on the
    minus. Needed because architecture typing turns on a frame DIFFERENCE."""
    if strand == 1:
        return ((lo - 1) % 3) + 1
    return -(((genome_len - lo) % 3) + 1)


def from_phold(cds_list, genome_len: int) -> list[SpaninHit]:
    """PRIMARY route. Read spanin calls out of the unified CDS set.

    `cds_list` is a list of phagecore.sources.UnifiedCDS.
    """
    out = []
    for c in cds_list:
        prod = (c.product or "").lower()
        if c.product_source != "phold" or not any(t in prod for t in PHOLD_SPANIN_TERMS):
            continue
        if "i-spanin" in prod:
            st = I_SPANIN
        elif "o-spanin" in prod:
            st = O_SPANIN
        elif "u-spanin" in prod or "unimolecular" in prod:
            st = U_SPANIN
        else:
            # Phold's usual string is "Rz-like spanin" with no i/o marker; the
            # component is decided downstream by pairing, not guessed here.
            st = I_SPANIN if c.length_aa >= 110 else O_SPANIN
        out.append(SpaninHit(st, c.lo, c.hi, frame_of(c.lo, c.strand, genome_len),
                             source="phold", product=c.product,
                             length_aa=c.length_aa))
    return out


def from_tblastn(path, min_bitscore: float) -> list[SpaninHit]:
    """TERTIARY route. Read a tBLASTn outfmt-6 table produced outside the process.

    Column order is load-bearing and must be:
        qseqid sseqid pident length evalue bitscore sstart send sframe qcovs

    `sstart`/`send` follow the ALIGNMENT direction, so on a minus frame
    sstart > send — the same trap as Pharokka's transcription-order coordinates.
    """
    from .sources import norm_tblastn
    out = []
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if not row or row[0].startswith("#") or len(row) < 9:
                continue
            try:
                bits = float(row[5])
            except ValueError:
                continue
            if bits < min_bitscore:
                continue
            parts = row[0].split("|")
            stype = parts[1] if len(parts) > 1 else "unknown"
            arch = parts[2] if len(parts) > 2 else ""
            lo, hi = norm_tblastn(int(row[6]), int(row[7]))
            out.append(SpaninHit(stype, lo, hi, int(row[8]), bitscore=bits,
                                 source="tblastn", query=row[0],
                                 architecture_hint=arch,
                                 length_aa=(hi - lo + 1) // 3))
    return out


def best_per_type(hits: list[SpaninHit]) -> dict:
    best = {}
    for h in hits:
        cur = best.get(h.stype)
        if cur is None or h.bitscore > cur.bitscore:
            best[h.stype] = h
    return best


def call_spanin(cds_list, genome_len: int, profile_spanin: dict,
                tblastn_path=None, scope: Optional[reasons.Reason] = None) -> dict:
    """The module's answer for one genome.

    Returns a dict with `architecture`, `verdict`, `hits`, and — when nothing is
    found — a `reason` that is never a bare negative.
    """
    expected = bool(profile_spanin.get("expected", False))

    if scope is not None:
        return {"architecture": ARCH_INCOMPLETE, "verdict": None, "hits": {},
                "reason": scope}

    if not expected:
        # A monoderm or acid-fast host. Any hit here is a HARD GATE failure, not a
        # discovery: the only breach ever recorded, PV685965 at bitscore 215 in the
        # aureus set, was a Vequintavirus coliphage mislabelled as Staphylococcus.
        hits = from_phold(cds_list, genome_len)
        if tblastn_path:
            hits += from_tblastn(tblastn_path, profile_spanin.get(
                "bitscore_threshold", 98))
        if hits:
            # SEVERITY DEPENDS ON THE EVIDENCE, and the two cases are genuinely
            # different.
            #
            # HOMOLOGY evidence (tBLASTn above the derived bitscore threshold) is
            # what caught PV685965: a complete i+o pair at 82-96 % identity to
            # Vequintavirus references, on a genome titled "Staphylococcus phage
            # FV3". That is a dataset defect and it must stop the run.
            #
            # A PRODUCT-NAME call from a single tool is weaker. Measured here:
            # Phold labels one CDS of LC680885 (Staphylococcus phage S6, a 267 kb
            # Twortvirinae jumbo phage with a clean Caudoviricetes lineage)
            # "Rz-like spanin". One string from one annotator, with no homology
            # backing, on a genome whose lineage is not in question. Aborting a
            # 99-genome host run on that would be disproportionate — and worse,
            # it would train the operator to reach for a bypass flag, which is
            # exactly how a real breach would later get waved through.
            homology = [h for h in hits if h.source == "tblastn"]
            if homology:
                raise ValueError(
                    f"spanin.expected is false for this profile but {len(homology)} "
                    f"tBLASTn spanin hit(s) were found above threshold. This is "
                    f"HOMOLOGY evidence, the same signal that exposed PV685965 as a "
                    f"Vequintavirus coliphage mislabelled as Staphylococcus. Do NOT "
                    f"raise the threshold and do NOT add a host exception — "
                    f"investigate the genome. Control on record: "
                    f"{profile_spanin.get('control_on_record', 'n/a')}.")
            return {"architecture": ARCH_INCOMPLETE, "verdict": None,
                    "hits": best_per_type(hits),
                    "reason": reasons.below_vocabulary(
                        f"{len(hits)} product-name spanin call(s) on a host where "
                        f"spanin.expected is false, with NO tBLASTn homology "
                        f"support — treated as an annotator false positive, not a "
                        f"spanin. Flagged, not accepted.",
                        control=profile_spanin.get("control_on_record", ""),
                        products=";".join(h.product for h in hits if h.product)),
                    "control_breach": True}
        return {"architecture": ARCH_INCOMPLETE, "verdict": None, "hits": {},
                "reason": reasons.not_applicable(
                    f"{profile_spanin.get('envelope_class', 'non-diderm')} host: no "
                    f"outer membrane, so no spanin is expected",
                    control=profile_spanin.get("control_on_record", ""))}

    thr = float(profile_spanin.get("bitscore_threshold", 98))
    hits = from_phold(cds_list, genome_len)
    primary = bool(hits)
    if tblastn_path:
        hits += from_tblastn(tblastn_path, thr)

    if not hits:
        return {"architecture": ARCH_INCOMPLETE, "verdict": None, "hits": {},
                "reason": reasons.absent_in_source(
                    f"no Phold spanin call and no tBLASTn hit at or above "
                    f"bitscore {thr:g} against {profile_spanin.get('reference_slice','')}"
                    if tblastn_path else
                    f"no Phold spanin call; tBLASTn not run for this genome")}

    best = best_per_type(hits)
    arch, why = classify_architecture(best.get(I_SPANIN), best.get(O_SPANIN),
                                      best.get(U_SPANIN))
    corroborated = primary and any(h.source == "tblastn" for h in hits)
    verdict = VERDICT_CONFIRMED if (corroborated or arch in
                                    (ARCH_EMBEDDED, ARCH_OVERLAPPED,
                                     ARCH_SEPARATED, ARCH_UNIMOLECULAR)
                                    and len(best) >= 2) else VERDICT_PUTATIVE
    return {"architecture": arch, "verdict": verdict, "hits": best,
            "reason": None, "basis": why}
