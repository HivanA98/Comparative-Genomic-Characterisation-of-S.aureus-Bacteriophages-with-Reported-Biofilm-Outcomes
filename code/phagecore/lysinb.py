"""
phagecore.lysinb — LysinA / LysinB disambiguation for acid-fast hosts.

WHY THIS IS A DISAMBIGUATION PASS AND NOT A DETECTOR
----------------------------------------------------
Mycobacteria carry a mycolyl-arabinogalactan-peptidoglycan complex. LysinA
hydrolyses the peptidoglycan; LysinB is an esterase that releases mycolic acid
from the arabinogalactan layer, and lysis is inefficient without it.

The design assumption going in was that Phold misses LysinB. Measured on the
100-genome smegmatis set, that assumption was wrong in an informative way:

    deposited layer, 12,309 CDS   `lysin B` in 90 genomes, `lysin A` in 96
    Pharokka + Phold, 45,534 CDS  ZERO for lysin b / lysinb / mycolyl /
                                  arabinogalactan / cutinase

    of the 90 deposited LysinB:   67 matched a Phold call at exact coordinates
                                  23 start-shifted, STOP IDENTICAL in all 23
                                   0 uncalled
    what Phold calls all 90:      `endolysin`, function `lysis`
    what Phold calls LysinA:      94 of 96 also `endolysin`

So the tools DETECT every one of them and COLLAPSE the pair into a single label.
What is lost is the DISTINCTION, not the detection. Under the v3.5 scheme that is
`below_detection_vocabulary`, and the module's job is to split a set of
`endolysin` calls into LysinA and LysinB — not to find anything new.

Consequence for the build: no third InterPro folder, no alpha/beta hydrolase scan
on the critical path, no new external tool. This is the smallest of the three
v3.5-v3.7 modules.

THE DISCRIMINATOR IS GENE ORDER, AND LENGTH MUST NEVER OVERRIDE IT
------------------------------------------------------------------
Tested on all 90 pairs:

    LysinA UPSTREAM of LysinB (gene order)   90 / 90 = 100.0 %
    LysinA LONGER than LysinB (length)       57 / 90 =  63.3 %

52 of 96 LysinA are SHORTER than the longest LysinB, and the MK112xxx / MK279xxx
group inverts the pair outright — LysinA 434-438 aa against LysinB 451 aa. A
length rule would silently swap the assignment for that whole clade.

Length is retained as CORROBORATION and as a plausibility window only. The
windows in the profile OVERLAP on purpose, and `test_profiles.py` asserts that
they do, because the overlap is the evidence that length cannot decide.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Optional

from . import reasons

LYSIN_A = "lysinA"
LYSIN_B = "lysinB"

#: Word-boundary matching is MANDATORY. A substring search for `lysin a` returns
#: 130 CDS on this set, every one of them `tail protein with lysin activity` (101)
#: or `minor tail protein with lysin activity` (29). None is LysinA.
_LYSIN_A_RE = re.compile(r"\blysin\s*a\b", re.I)
_LYSIN_B_RE = re.compile(r"\blysin\s*b\b", re.I)

#: What the tools collapse the pair into. A candidate must already carry one of
#: these before disambiguation is attempted — the module splits, it does not find.
COLLAPSED_TERMS = ("endolysin", "lysin", "amidase", "peptidoglycan hydrolase")


@dataclass
class LysinCall:
    role: str                 # lysinA | lysinB
    cds_id: str
    protein_id: str
    lo: int
    hi: int
    strand: int
    length_aa: int
    rank: int                 # position of the CDS in coordinate order
    product: str
    evidence: str             # deposited_term | gene_order
    source: str               # deposited | phold | pharokka


def _deposited_role(text: str) -> Optional[str]:
    """Read the role straight off the deposited annotation when it is stated.

    This is the ONLY source that states it: 90 `lysin B` and 96 `lysin A` in the
    deposited layer against 0 in Pharokka and Phold. It is the exact inverse of
    the spanin case, where Phold beats the deposited layer, and the two together
    are why attribute-level provenance is the only thing that can express both.
    """
    if _LYSIN_B_RE.search(text):
        return LYSIN_B
    if _LYSIN_A_RE.search(text):
        return LYSIN_A
    return None


def disambiguate(candidates, profile_lysinb: dict) -> dict:
    """Split collapsed lysis candidates into LysinA and LysinB.

    `candidates` is a list of objects carrying at least: cds_id, protein_id, lo,
    hi, strand, length_aa, product, and `deposited_text` (product + note + gene
    from the deposited record, empty when the CDS is phanotate_only).

    Returns {"calls": [LysinCall], "reason": Reason | None, "basis": str}.
    """
    if not profile_lysinb.get("expected", False):
        return {"calls": [], "reason": reasons.not_applicable(
            "host is not acid-fast: no mycolyl-arabinogalactan layer, so no LysinB "
            "is expected"), "basis": ""}

    max_gap = int(profile_lysinb.get("max_rank_gap", 3))
    win = profile_lysinb.get("length_windows_aa", {})

    ordered = sorted(candidates, key=lambda c: (c.lo, c.hi))
    for n, c in enumerate(ordered):
        c._rank = n

    lysis_like = [c for c in ordered
                  if any(t in (c.product or "").lower() for t in COLLAPSED_TERMS)
                  or _deposited_role(getattr(c, "deposited_text", "") or "")]
    if not lysis_like:
        return {"calls": [], "reason": reasons.below_vocabulary(
            "no CDS carries a collapsed lysis term; the pair cannot be split from "
            "a set that does not contain it"), "basis": ""}

    calls, claimed = [], set()

    # ROUTE 1 — the deposited layer states the role outright. Highest precedence,
    # because it is the only source that carries the distinction at all.
    for c in lysis_like:
        role = _deposited_role(getattr(c, "deposited_text", "") or "")
        if role:
            calls.append(_mk(c, role, "deposited_term", "deposited"))
            claimed.add(c.cds_id)

    have_a = any(x.role == LYSIN_A for x in calls)
    have_b = any(x.role == LYSIN_B for x in calls)

    # ROUTE 2 — gene order, for a genome whose deposited layer is silent. Among
    # collapsed `endolysin` calls lying within max_rank_gap of each other, the
    # most UPSTREAM is LysinA and the next is LysinB. 90/90 on this set.
    if not (have_a and have_b):
        pool = [c for c in lysis_like if c.cds_id not in claimed]
        for a, b in zip(pool, pool[1:]):
            if b._rank - a._rank > max_gap:
                continue
            if not have_a:
                calls.append(_mk(a, LYSIN_A, "gene_order", "phold"))
                have_a = True
            if not have_b:
                calls.append(_mk(b, LYSIN_B, "gene_order", "phold"))
                have_b = True
            break

    if not have_b:
        basis = (f"{len(lysis_like)} collapsed lysis call(s) found but no second "
                 f"candidate within {max_gap} CDS downstream; LysinB cannot be "
                 f"separated from LysinA on gene order")
        return {"calls": calls, "reason": reasons.below_vocabulary(basis),
                "basis": basis}

    # Length is checked LAST and only as corroboration. A window miss is reported,
    # never used to reassign a role — the MK112xxx clade inverts the pair.
    notes = []
    for c in calls:
        w = win.get(c.role)
        if w and not (w[0] <= c.length_aa <= w[1]):
            notes.append(f"{c.role} {c.cds_id} is {c.length_aa} aa, outside the "
                         f"derived window {w[0]}-{w[1]} — reported, NOT reassigned")
    return {"calls": calls, "reason": None, "basis": "; ".join(notes)}


def _mk(c, role, evidence, source) -> LysinCall:
    return LysinCall(role=role, cds_id=c.cds_id,
                     protein_id=getattr(c, "protein_id", "") or "",
                     lo=c.lo, hi=c.hi, strand=c.strand,
                     length_aa=c.length_aa, rank=c._rank,
                     product=c.product, evidence=evidence, source=source)
