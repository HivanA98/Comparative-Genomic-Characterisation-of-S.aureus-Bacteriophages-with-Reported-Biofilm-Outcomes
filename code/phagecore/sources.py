"""
phagecore.sources — the V.4 four-source input contract.

WHAT THIS REPLACES
------------------
Before v3.5 every stage read ONE GenBank file per genome and the operator chose
which one. That produced four failed re-baseline attempts on a single host,
because no single file is correct for every genome:

  - 8 ECel genomes are deposited with a complete nucleotide sequence and ZERO CDS
    features. The deposited .gb alone yields nothing.
  - MN336262/MN336263 carry 165/164 deposited CDS of which 130 are
    `hypothetical protein`, and the only lysis term is `putative holin`. The
    annotation exists; the vocabulary does not.
  - PV685963/PV685964 yield endolysin rows from BOTH the deposited record and the
    Pharokka re-annotation. Supplying both files double-counted them: 412 audit
    rows where 387 were correct.

THE CONTRACT
------------
Four sources per genome, each read ONLY for what it alone can supply. No .gbk is
read: the three tool .gbk files are alternative serialisations of data the TSVs
already carry, and the one thing they add — the translation — is derivable.

    deposited .gb    accession, taxonomy, organism, NUCLEOTIDE SEQUENCE, length,
                     GC, deposited CDS set, and terms only it carries (lysin B:
                     90 CDS in 100 smegmatis genomes, 0 in Pharokka and Phold)
    pharokka  TSV    CDS calls, coordinates, transl_table, PHROG, VFDB, CARD
    phold     TSV    product name (best source: +6,226 CDS over Pharokka on the
                     6-host set, 0 of 794 genomes regressed), function category,
                     annotation_confidence, annotation_source
    phynteny  TSV    PHROG category for residual unknowns, WITH confidence
                     (median 0.236 — never load-bearing for a module call)

THREE COORDINATE CONVENTIONS, MEASURED
--------------------------------------
    pharokka  _cds_final_merged_output.tsv   minus-strand start > stop  100.0 %   1-based
    phold     _per_cds_predictions.tsv       minus-strand start > end   100.0 %   1-based
    phynteny  phynteny.tsv                   minus-strand start > end     0.0 %   0-BASED

Phynteny silently normalises to coordinate order AND shifts to 0-based half-open,
so a naive coordinate join across the three matches 0 of 117,502 CDS. After
normalisation: 117,502 of 117,502.
"""
from __future__ import annotations

import csv
import logging
import hashlib
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Optional

from . import reasons

csv.field_size_limit(10 ** 9)

log = logging.getLogger("phagecore.sources")

# ---------------------------------------------------------------------------
# CDS merge thresholds — RE-DERIVED, and the derivation is the point
# ---------------------------------------------------------------------------
# The project rule is that a threshold is re-derived empirically on every set
# change and never transferred. That rule was applied here, and the honest result
# is that the values did NOT need to move — which is a different outcome from
# "we kept them", and the difference is the derivation.
#
#   measure                        6-phage reference   313 genomes / 49,588 calls
#   phanotate_only median length         36-51 aa            42 aa
#   shared-call median length           103-132 aa           126 aa
#   phanotate_only below 50 aa               76 %            61.8 %
#   Phold-function rate, shared            50.2 %            49.1 %
#   Phold-function rate, phanotate_only     3.4 %             9.6 %
#   ratio                                     15x              5.1x
#
# The medians reproduce almost exactly. The function-rate ratio is real but weaker
# at scale, so the ORIGINAL justification (a fifteen-fold difference) overstated
# the case and is superseded here.
#
# The larger set supports the boundaries better than the aggregate ratio did.
# Phold-function rate for phanotate_only calls, by length band, against the shared
# rate in the same band:
#
#     band        n     phanotate_only     shared
#     0-30      432          0.0 %          1.6 %
#     30-50    4358          1.1 %          8.1 %
#     50-70    1313          4.9 %         13.5 %
#     70-100    724         16.9 %         22.2 %
#     100-150   417         39.6 %         42.2 %     <- indistinguishable
#     150-300   331         62.5 %         71.8 %
#     300+      182         74.2 %         93.8 %
#
# 50 aa is where the function rate leaves the floor (1.1 % below it). 100 aa is
# where a phanotate-only call becomes statistically indistinguishable from a call
# both sources make (39.6 % against 42.2 %). Those are the two boundaries the rule
# already used, now with a per-band basis rather than an aggregate one.
#
# WHY THIS THRESHOLD HELD WHILE THE PROFILE GC BOUNDS WENT STALE. A GC bound
# describes a GENOME SET: add 80 genomes and the set is a different set, which is
# why coli ran to 50/100 out of bounds. This threshold describes a relationship
# between ORF length and evidence of function — a property of gene calling, not of
# any particular collection. The distinction is worth keeping, but it is not a
# licence to assume: it was established by re-deriving, and the next threshold may
# well move.
#
# RE-DERIVE AGAIN when the six remaining hosts join (313 -> 856 genomes).
#: NOT A THRESHOLD. It selects the number quoted in `filter_reason` and changes
#: no reported set -- see the B7 note in merge_sources for the measurement and
#: for why turning it into a hard drop would delete 29 Rz-like spanin calls.
PHANOTATE_ONLY_MIN_AA = 50

#: A phanotate-only ORF at or above this length enters regardless of function.
PHANOTATE_ONLY_KEEP_AA = 100

CALL_BOTH = "both"
CALL_PHANOTATE_ONLY = "phanotate_only"
CALL_DEPOSITED_ONLY = "deposited_only"


# ---------------------------------------------------------------------------
# Coordinate normalisation — the single most-tested rule in the engine
# ---------------------------------------------------------------------------

def norm_pharokka(start: int, stop: int) -> tuple[int, int]:
    """Pharokka and Phold: transcription order, 1-based inclusive.

    On the minus strand start > stop. Verified on 51,131 minus-strand CDS across
    11 hosts: 100.0 % of them.

    >>> norm_pharokka(1, 1695)
    (1, 1695)
    >>> norm_pharokka(19913, 19704)
    (19704, 19913)
    """
    return (start, stop) if start <= stop else (stop, start)


def norm_phynteny(start: int, end: int) -> tuple[int, int]:
    """Phynteny: 0-based half-open, already in coordinate order.

    >>> norm_phynteny(0, 1695)
    (1, 1695)
    """
    return (start + 1, end)


def stop_key(lo: int, hi: int, strand: int) -> tuple[int, int]:
    """The join key across gene callers. NOT (lo, hi).

    DEFECT FOUND AND FIXED IN v3.5. The first version of merge_sources() joined on
    the full coordinate triple, which treats a start-codon difference as two
    different genes. Measured over 313 genomes and 49,588 calls: **16.9 % of shared
    calls are START-SHIFTED with an identical stop**. Exact matching therefore
    reported agreement at 59.8 % where stop matching reports 81.9 %, and it moved
    6,864 shared genes into the phanotate_only and deposited_only buckets — which
    then fed the merge-rule threshold derivation.

    RE-DERIVED 2026-11-30 on the current 943-genome / 14-arm corpus (D2). The
    16.9 % above is SUPERSEDED as a figure and kept visible as the original
    measurement, per the project's no-silent-overwrite rule:

        start-shifted shared calls : 14,836 of 118,362 = 12.53 %

    The FINDING is unchanged and plainer at scale: one shared call in eight
    disagrees on the start while agreeing on the stop, so the stop is the stable
    identity and a coordinate-triple join would still mis-bucket ~14.8k genes.
    Only the magnitude moved, as a set-dependent measurement should be expected
    to (sec.7).

    Independently confirmed on a different axis: of the 90 deposited smegmatis
    LysinB, 23 are start-shifted relative to the Pharokka call and ALL 23 have an
    identical stop coordinate, 0 exceptions.

    Gene callers disagree about where translation STARTS far more often than about
    where it STOPS, because the stop is fixed by the reading frame and the start is
    a choice among upstream codons. So the stop is the stable identity of a gene.
    """
    return (hi, strand) if strand == 1 else (lo, strand)


def norm_tblastn(sstart: int, send: int) -> tuple[int, int]:
    """tBLASTn sstart/send follow the ALIGNMENT direction, so on a minus frame
    sstart > send. Same class of trap as the Pharokka convention.

    >>> norm_tblastn(46427, 45966)
    (45966, 46427)
    """
    return (sstart, send) if sstart <= send else (send, sstart)


# ---------------------------------------------------------------------------
# Translation — derived, never read
# ---------------------------------------------------------------------------

def translate_cds(genome_seq, lo: int, hi: int, strand: int,
                  transl_table: int = 11) -> str:
    """Derive the protein for a CDS from the genome sequence and its coordinates.

    THE ALTERNATIVE START CODON RULE IS NOT OPTIONAL. TTG and GTG initiate
    translation as formyl-Met and are recorded as `M` in the deposited
    translation, but a plain translate() renders them `L` and `V`. Measured over
    2,939 CDS: ATG 2,411, TTG 312, GTG 209, plus 4 rarer — 18.0 % of CDS start
    with a non-ATG codon.

    RE-DERIVED 2026-11-30, full corpus, 943 deposited records (D2). The 18.0 %
    above is SUPERSEDED as a figure and kept visible:

        ATG 106,673  GTG 8,930  TTG 5,510  CTG 81  ATT 46  ATA 33  ATC 28
        non-ATG : 14,629 of 121,302 = 12.06 %

    Note GTG now outnumbers TTG, the reverse of the 2,939-CDS sample. Neither
    changes the rule, which is a property of the bacterial genetic code and not
    of any collection.

    Without the rule, 18 % of derived proteins carry a wrong first residue. That
    crashes nothing. It breaks sequence-MD5 deduplication in S5, changes what is
    submitted to InterPro, and silently prevents `depolymerase_known_cases` from
    matching the proteins it was curated against.

    Validated: 3,186 of 3,186 CDS reproduce the deposited translation exactly,
    across four hosts, with this rule applied. Without it, 3,021 of 3,186.

    RE-DERIVED 2026-11-30 on all 943 deposited records, every single-part CDS
    carrying a /translation (D2). This one STRENGTHENS at scale:

        with the rule : 121,300 of 121,302  (99.998 %)
        without it    : 106,674 of 121,302  (87.941 %)
        -> the rule fixes 14,626 CDS

    The 2 residual mismatches are both explained and neither is a rule fault:
    NC_017968.1 YP_006382257.1 is truncated at the record boundary with length
    302, not a multiple of 3, so the trailing partial codon is dropped (this
    function already warns); and NC_001317.1 NP_052272.1 starts on TTT, not a
    bacterial initiator, where the submitter recorded the literal Phe and this
    rule forces M. The rule rewrites EVERY first residue, which is broader than
    the TTG/GTG it documents: 1 observable case in 121,302.

    This is a property of the bacterial/phage genetic code, true for every host,
    so it lives in the ENGINE and never in a profile.
    """
    sub = genome_seq[lo - 1:hi]
    if strand == -1:
        sub = sub.reverse_complement()

    # A CDS whose length is not a multiple of 3 loses its trailing partial codon
    # here, silently, with only a BiopythonWarning. Report it: a frame-length
    # error is evidence about the CALL, not a rounding detail.
    if (hi - lo + 1) % 3:
        log.warning("CDS %d..%d (%+d) length %d is not a multiple of 3; the "
                    "trailing partial codon is dropped",
                    lo, hi, strand, hi - lo + 1)

    protein = str(sub.translate(table=int(transl_table), cds=False)).rstrip("*")
    if protein and protein[0] != "M":
        protein = "M" + protein[1:]

    # INTERNAL STOP. rstrip() removes only a TERMINAL stop; a stop in the MIDDLE
    # of the ORF survives and flows into every downstream FASTA -- the files sent
    # to InterProScan and ColabFold, both of which reject `*` as a residue.
    #
    # Specific to the four-source path. The legacy path read the protein from the
    # GenBank /translation qualifier, which never contains `*`. Here the protein
    # is DERIVED: the deposited nucleotide sequence is translated at the caller's
    # coordinates, so if those coordinates run through a stop codon, it appears.
    #
    # DO NOT STRIP IT. An internal stop is not a formatting problem, it is
    # evidence that the ORF CALL IS WRONG -- coordinate error, frameshift,
    # sequencing gap, pseudogene, or a caller predicting through a stop. Deleting
    # the `*` would splice two separate frames into one protein that never
    # existed and submit it to a domain search as though it were real; any domain
    # found at that junction is an artefact. The engine contract is explicit:
    # biologically impossible output is FLAGGED, never emitted silently.
    if "*" in protein:
        log.warning("INTERNAL STOP in derived CDS %d..%d (%+d): %d stop(s) in "
                    "%d aa -- ORF call is suspect; the candidate is quarantined "
                    "from submission files, not from the audit",
                    lo, hi, strand, protein.count("*"), len(protein))
    return protein


def protein_md5(protein: str) -> str:
    return hashlib.md5(protein.rstrip("*").upper().encode()).hexdigest()


# ---------------------------------------------------------------------------
# The unified CDS
# ---------------------------------------------------------------------------

@dataclass
class UnifiedCDS:
    """One CDS, assembled from every source that saw it, with provenance per field.

    ENFORCEMENT RULE, inherited: two fields may be compared only if their source
    tags match. `product_source` exists so that a comparison across genomes can
    check it before comparing `product`.
    """
    lo: int
    hi: int
    strand: int
    cds_id: str = ""                    # pharokka gene id, e.g. FDBQMEDQ_CDS_0020
    protein_id: str = ""                # deposited protein_id, when the call is shared
    protein: str = ""                   # DERIVED
    seq_md5: str = ""
    length_aa: int = 0
    transl_table: int = 11

    product: str = ""
    product_source: str = ""            # phold | pharokka | deposited | none
    function: str = ""                  # phold function category
    annotation_confidence: str = ""
    annotation_method: str = ""
    phrog: str = ""

    phynteny_category: str = ""
    phynteny_confidence: Optional[float] = None

    call_source: str = ""               # both | phanotate_only | deposited_only
    start_shifted: Optional[int] = None  # deposited start when the callers disagree
                                         # on it but agree on the stop (16.9 % of
                                         # shared calls). Recorded, never discarded.
    has_internal_stop: bool = False      # `*` inside the DERIVED protein. The ORF
                                         # call ran through a stop codon, so the
                                         # sequence splices two frames. Kept in
                                         # the audit, QUARANTINED from every
                                         # submission FASTA.
    nested_at_shared_stop: bool = False  # a second deposited CDS sharing this stop
    reported: bool = True               # False when the merge rule filters it out
    filter_reason: str = ""
    source_evidence: dict = field(default_factory=dict, repr=False, compare=False)

    @property
    def key(self) -> tuple[int, int, int]:
        return (self.lo, self.hi, self.strand)


@dataclass
class GenomeSources:
    """Every source for one genome, reconciled."""
    accession: str = ""
    accession_base: str = ""
    organism: str = ""
    taxonomy: list = field(default_factory=list)
    length_bp: int = 0
    gc_percent: float = 0.0
    seq_md5: str = ""

    cds: list = field(default_factory=list)
    scope: Optional[reasons.Reason] = None
    lineage_note: str = ""

    counts: dict = field(default_factory=dict)
    source_files: dict = field(default_factory=dict)

    @property
    def reported_cds(self) -> list:
        return [c for c in self.cds if c.reported]

    def summary(self) -> dict:
        return {
            "Accession": self.accession,
            "Organism": self.organism,
            "Genome_Size_bp": self.length_bp,
            "GC_Percent": round(self.gc_percent, 2),
            "CDS_reported": len(self.reported_cds),
            "CDS_both": self.counts.get(CALL_BOTH, 0),
            "CDS_phanotate_only": self.counts.get(CALL_PHANOTATE_ONLY, 0),
            "CDS_deposited_only": self.counts.get(CALL_DEPOSITED_ONLY, 0),
            "CDS_filtered": self.counts.get("filtered", 0),
            "Scope": self.scope.as_cell() if self.scope else "in_scope",
            "Lineage_Note": self.lineage_note,
        }


# ---------------------------------------------------------------------------
# Readers — one per source, each reading only what that source alone supplies
# ---------------------------------------------------------------------------

def _rows(path: Path):
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def read_pharokka(path: Path) -> dict:
    """-> {(lo, hi, strand): row-dict}. CDS calls and coordinates."""
    out = {}
    for r in _rows(path):
        lo, hi = norm_pharokka(int(r["start"]), int(r["stop"]))
        strand = -1 if str(r.get("strand", "")).strip() in ("-", "-1") else 1
        out[(lo, hi, strand)] = r
    return out


def read_phold(path: Path) -> dict:
    """-> {(lo, hi, strand): row-dict}. Product names, the best source."""
    out = {}
    for r in _rows(path):
        lo, hi = norm_pharokka(int(r["start"]), int(r["end"]))
        strand = -1 if str(r.get("strand", "")).strip() in ("-", "-1") else 1
        out[(lo, hi, strand)] = r
    return out


def read_phynteny(path: Path) -> dict:
    """-> {(lo, hi, strand): row-dict}. NOTE the 0-based conversion."""
    out = {}
    for r in _rows(path):
        lo, hi = norm_phynteny(int(r["start"]), int(r["end"]))
        strand = -1 if str(r.get("strand", "")).strip() in ("-", "-1") else 1
        out[(lo, hi, strand)] = r
    return out


def read_deposited(record) -> tuple[dict, list]:
    """-> ({(lo,hi,strand): SeqFeature}, [compound features]).

    Compound locations are returned separately rather than flattened: a naive
    int(location.start)/int(location.end) on an origin-wrapping CDS returns the
    outer bounds and produces a 14,670 aa protein on a 44 kb genome (SPP1
    SPP1p001, true length 185 aa).

    THE CALLER ONLY COUNTS THEM, so a compound deposited CDS never enters the
    union. Measured across all 943 genomes (B5, 2026-11-30) rather than left as
    an open question:

        compound deposited CDS dropped from the union : 225, in 154 genomes
          with ANY overlapping pharokka/phold call    : 225  (100.0 %)
          with an INFORMATIVE overlapping call        : 218  (96.9 %)
          loci invisible to every source              : 0
        of the 15 that carry a functional annotation (13 endolysin/lysin,
          2 terminase large subunit), the tool call at the same locus names the
          same function in all 15
        compound CDS matching any tabulated module keyword set : 2
          (`minor tail protein`, SmegmatisPhage NC_022066.1 / NC_026584.1)

    So the tool arms cover every one of these loci and no module call is lost
    anywhere in the corpus. The cost is 2 loci of `RBP_loci_GB` in 2 of 943
    genomes, with no Yes/No cell changed. Widening the union to flatten
    compound locations would re-open the SPP1p001 failure above for no measured
    gain, so it is deliberately not done — and
    `test_compound_cds_is_in_the_GB_arm_but_NOT_in_the_merged_union` pins both
    halves of the resulting asymmetry.
    """
    out, compound = {}, []
    for f in record.features:
        if f.type != "CDS":
            continue
        if len(f.location.parts) > 1:
            compound.append(f)
            continue
        lo, hi = int(f.location.start) + 1, int(f.location.end)
        st = f.location.strand or 1
        out.setdefault(stop_key(lo, hi, st), []).append((lo, hi, st, f))
    return out, compound


# ---------------------------------------------------------------------------
# The merge
# ---------------------------------------------------------------------------

def _clean(v) -> str:
    s = str(v or "").strip()
    return "" if s.lower() in ("", "nan", "none", "na", "unknown function") else s


#: Product strings that are PRESENT but carry no functional information. They are
#: not empty, so they satisfy a naive precedence test and overwrite a better name
#: from a lower-precedence source.
#:
#: DEFECT FOUND BY S2, v3.5. The precedence Phold > Pharokka > deposited was
#: applied unconditionally. On MW354668 the deposited record says
#: "putative short tail fiber" and Phold says "hypothetical protein"; Phold won,
#: the RBP call was LOST, and S2 reported `Tail_Fiber_RBP_Present = No` for a
#: genome that plainly has one. Measured across the same 100 subtilis genomes,
#: the unconditional rule also dropped 9 genomes' RBP_Count.
#:
#: The rule is therefore: prefer the highest-precedence source that has something
#: INFORMATIVE to say. Phold still wins whenever Phold made a real call — which
#: is the finding that put it first (+6,226 CDS over Pharokka, 0 of 794 genomes
#: regressed). It does not win by saying nothing more loudly.
UNINFORMATIVE_PRODUCTS = frozenset({
    "hypothetical protein", "hypothetical", "unknown", "unknown function",
    "unknown protein", "putative protein", "uncharacterized protein",
    "uncharacterised protein", "predicted protein", "no product", "product",
    "phage protein", "conserved hypothetical protein",
})


def _informative(v) -> str:
    """Return the product only if it carries functional information."""
    s = _clean(v)
    return "" if s.lower().strip(" .") in UNINFORMATIVE_PRODUCTS else s


def merge_sources(record, pharokka: dict, phold: dict, phynteny: dict,
                  expected_host_genus: str = "") -> GenomeSources:
    """Assemble one genome from its four sources.

    The CDS set is a UNION with source tags, never one source alone: the two
    callers agree on 94.9 % and each finds genes the other misses.
    """
    seq = record.seq
    up = str(seq).upper()
    g = GenomeSources(
        accession=record.id,
        accession_base=record.id.split(".")[0],
        organism=record.annotations.get("organism", ""),
        taxonomy=list(record.annotations.get("taxonomy", []) or []),
        length_bp=len(seq),
        gc_percent=100.0 * (up.count("G") + up.count("C")) / max(1, len(up)),
        seq_md5=hashlib.md5(up.encode()).hexdigest(),
    )

    declared_host = ""
    for f in record.features:
        if f.type == "source":
            declared_host = " ".join(f.qualifiers.get("host", [])
                                     + f.qualifiers.get("lab_host", []))
            break
    g.scope = reasons.scope_check(g.taxonomy, declared_host, expected_host_genus)
    g.lineage_note = reasons.lineage_host_conflict(g.taxonomy, expected_host_genus) or ""

    dep, compound = read_deposited(record)
    if compound:
        g.counts["deposited_compound_cds"] = len(compound)

    counts = {CALL_BOTH: 0, CALL_PHANOTATE_ONLY: 0, CALL_DEPOSITED_ONLY: 0,
              "filtered": 0}

    pk_by_stop = {stop_key(*k): k for k in pharokka}
    for sk in sorted(set(pk_by_stop) | set(dep), key=lambda x: (x[0], x[1])):
        pk_key = pk_by_stop.get(sk)
        dep_all = dep.get(sk, [])

        # Two deposited CDS can share a stop (nested genes, different starts). Pair
        # the caller's call with the CLOSEST deposited sibling; the rest are emitted
        # below as deposited_only rather than dropped.
        dep_hit = None
        if dep_all:
            if pk_key is not None:
                dep_hit = min(dep_all, key=lambda d: abs(d[0] - pk_key[0])
                              + abs(d[1] - pk_key[1]))
            else:
                dep_hit = dep_all[0]

        # When both callers see the gene, the PHAROKKA coordinates are used, because
        # the Phold and Phynteny tables are keyed to them. The deposited start is
        # recorded via start_shifted rather than silently discarded.
        if pk_key is not None:
            lo, hi, strand = pk_key
        else:
            lo, hi, strand, _f = dep_hit

        pk = pharokka.get(pk_key) if pk_key else None
        dp = dep_hit[3] if dep_hit else None
        ph = phold.get(pk_key) if pk_key else None
        py = phynteny.get(pk_key) if pk_key else None

        table = int(_clean(pk.get("transl_table") if pk else None) or 11)
        c = UnifiedCDS(lo=lo, hi=hi, strand=strand, transl_table=table)
        c.protein = translate_cds(seq, lo, hi, strand, table)
        c.has_internal_stop = "*" in c.protein
        c.seq_md5 = protein_md5(c.protein)
        # length_aa would count `*` as a residue, shifting two load-bearing
        # thresholds: the >=700 aa carrier gate in S5 and the <=1200 aa ColabFold
        # limit. Exclude it from the count.
        c.length_aa = len(c.protein.replace("*", ""))

        if pk:
            c.cds_id = _clean(pk.get("gene"))
            c.phrog = _clean(pk.get("phrog"))
        if dp:
            c.protein_id = (dp.qualifiers.get("protein_id") or [""])[0]
            if pk_key is not None and dep_hit[:3] != (lo, hi, strand):
                c.start_shifted = dep_hit[0] if strand == 1 else dep_hit[1]

        # PRODUCT PRECEDENCE: Phold > Pharokka > deposited, but only among sources
        # that actually say something. A source contributing "hypothetical protein"
        # does not outrank a source naming the gene -- see UNINFORMATIVE_PRODUCTS.
        dep_prod = " ".join(dp.qualifiers.get("product", [])) if dp else ""
        ph_prod = ph.get("product") if ph else ""
        pk_prod = pk.get("annot") if pk else ""
        # Preserve matched evidence independently of the selected product.
        c.source_evidence = {
            name: value for name, value, match in (
                ("deposited", dep_prod, dp is not None),
                ("pharokka", pk_prod, pk is not None),
                ("phold", ph_prod, ph is not None),
                ("phynteny", py.get("phynteny_category") if py else "", py is not None),
            ) if match
        }

        # Phold's function/confidence metadata is attached whenever Phold saw this
        # CDS, independently of which source supplies the product NAME.
        if ph:
            c.function = _clean(ph.get("function"))
            c.annotation_confidence = _clean(ph.get("annotation_confidence"))
            c.annotation_method = _clean(ph.get("annotation_method"))

        if _informative(ph_prod):
            c.product, c.product_source = _clean(ph_prod), "phold"
        elif _informative(pk_prod):
            c.product, c.product_source = _clean(pk_prod), "pharokka"
        elif _informative(dep_prod):
            c.product, c.product_source = _clean(dep_prod), "deposited"
        elif _clean(ph_prod):
            # nothing informative anywhere: keep the placeholder, but record that
            # it is a placeholder rather than a name
            c.product, c.product_source = _clean(ph_prod), "phold_uninformative"
        elif _clean(pk_prod):
            c.product, c.product_source = _clean(pk_prod), "pharokka_uninformative"
        elif _clean(dep_prod):
            c.product, c.product_source = _clean(dep_prod), "deposited_uninformative"
        else:
            c.product_source = "none"

        if py:
            c.phynteny_category = _clean(py.get("phynteny_category"))
            try:
                c.phynteny_confidence = float(py.get("phynteny_confidence"))
            except (TypeError, ValueError):
                c.phynteny_confidence = None

        if pk and dp:
            c.call_source = CALL_BOTH
        elif pk:
            c.call_source = CALL_PHANOTATE_ONLY
        else:
            c.call_source = CALL_DEPOSITED_ONLY

        if c.call_source == CALL_PHANOTATE_ONLY:
            # ONE decision, and a Phold function rescues a call of ANY length.
            # B7 (2026-11-30): this was written as two branches, `< MIN_AA` and
            # `< KEEP_AA`, both guarded by `not has_function` and both setting
            # reported=False -- so the first was subsumed and MIN_AA could not
            # change any reported set. Measured by mutating it: at 10, 50, 95
            # and 99 the reported count on the J2 set was 4156 every time.
            #
            # The audit called MIN_AA dead. That was too strong, and the
            # correction matters: it is live as a REPORTING BAND, because it
            # picks the number in `filter_reason`, which reaches Table2A. It is
            # not, and must not become, a threshold.
            #
            # WHY IT MUST NOT. The 45-line derivation above reads as though
            # `< 50 aa` should drop outright -- "50 aa is where the function
            # rate leaves the floor". Implementing that literally was measured
            # across the corpus before being rejected: a true two-tier filter
            # would newly drop 308 phanotate_only CDS that are under 50 aa but
            # DO carry a Phold function, and 158 of them carry an INFORMATIVE
            # product. Ranked by what would be lost:
            #
            #     29  rz-like spanin      23  tail protein
            #     15  membrane protein     6  transcription factor
            #      4  holin                4  tail assembly chaperone
            #      3  tail fiber protein   3  hnh endonuclease
            #
            # 29 Rz-like spanin calls is disqualifying on its own. §9 makes
            # Phold's `Rz-like spanin` the PRIMARY spanin route, and an
            # o-spanin is genuinely this small -- λ Rz1's mature domain is
            # 40 aa, so KR052143.1's 43 aa `Rz-like spanin` is the right size
            # for a real one, not noise. A length gate that overrides positive
            # functional evidence would delete the thing the module exists to
            # find, which is the §9 lesson about widening or narrowing a net on
            # a prior instead of a measurement.
            has_function = bool(c.function) or (
                c.annotation_confidence.lower() == "high")
            if c.length_aa < PHANOTATE_ONLY_KEEP_AA and not has_function:
                c.reported = False
                band = (PHANOTATE_ONLY_MIN_AA
                        if c.length_aa < PHANOTATE_ONLY_MIN_AA
                        else PHANOTATE_ONLY_KEEP_AA)
                c.filter_reason = (
                    f"phanotate_only, {c.length_aa} aa < {band}, "
                    f"no Phold function")

        counts[c.call_source] += 1
        if not c.reported:
            counts["filtered"] += 1
        g.cds.append(c)

        # unpaired deposited siblings at the same stop (nested genes). Emitted as
        # deposited_only rather than dropped — the dict overwrite that lost them
        # surfaced only as a 1-CDS residual in the S1 arithmetic check.
        for sib in dep_all:
            if sib is dep_hit:
                continue
            slo, shi, sst, sf = sib
            s = UnifiedCDS(lo=slo, hi=shi, strand=sst, transl_table=table)
            s.protein = translate_cds(seq, slo, shi, sst, table)
            s.has_internal_stop = "*" in s.protein
            s.seq_md5 = protein_md5(s.protein)
            s.length_aa = len(s.protein.replace("*", ""))
            s.protein_id = (sf.qualifiers.get("protein_id") or [""])[0]
            s.product = _clean(" ".join(sf.qualifiers.get("product", [])))
            s.product_source = "deposited" if s.product else "none"
            s.call_source = CALL_DEPOSITED_ONLY
            s.nested_at_shared_stop = True
            counts[CALL_DEPOSITED_ONLY] += 1
            counts["nested_shared_stop"] = counts.get("nested_shared_stop", 0) + 1
            g.cds.append(s)

    g.counts.update(counts)
    return g


# ---------------------------------------------------------------------------
# Discovery — the four-file contract on disk
# ---------------------------------------------------------------------------

REQUIRED = ("deposited", "pharokka", "phold")
OPTIONAL = ("phynteny",)

#: Two on-disk layouts are supported, because both exist in practice.
#:
#:   TOOL-MAJOR (the operator's `input/` convention, and the default)
#:       input/Deposit/<accession>*.gb
#:       input/Pharokka/<genome>/*_cds_final_merged_output.tsv
#:       input/Phold/<genome>/*_per_cds_predictions.tsv
#:       input/Phynteny/<genome>/phynteny.tsv
#:
#:   GENOME-MAJOR (one directory per genome)
#:       <root>/<genome>/pharokka/*_cds_final_merged_output.tsv
#:       <root>/<genome>/phold/*_per_cds_predictions.tsv
#:       <root>/<genome>/phynteny/phynteny.tsv
#:
#: Sub-directory names are matched CASE-INSENSITIVELY. `Deposit` vs `deposit`
#: vs `deposited` is invisible on Windows NTFS and fatal on Linux — the same
#: class of failure as the `Marshill` / `MarsHill` label mismatch already
#: recorded in the container layer.
LAYOUT_TOOL_MAJOR = "tool_major"
LAYOUT_GENOME_MAJOR = "genome_major"

_SUBDIR_ALIASES = {
    "deposited": ("deposit", "deposited", "genbank", "gb"),
    "pharokka":  ("pharokka",),
    "phold":     ("phold",),
    "phynteny":  ("phynteny", "pyhnteny"),   # the misspelling occurs in the wild
}


def _find_subdir(root: Path, key: str) -> Optional[Path]:
    """Case-insensitive, alias-aware sub-directory lookup."""
    if not root.is_dir():
        return None
    wanted = _SUBDIR_ALIASES[key]
    for child in root.iterdir():
        if child.is_dir() and child.name.lower() in wanted:
            return child
    return None


def detect_layout(root: Path) -> str:
    """Decide which layout `root` uses, without guessing silently."""
    root = Path(root)
    if _find_subdir(root, "pharokka") and _find_subdir(root, "phold"):
        return LAYOUT_TOOL_MAJOR
    return LAYOUT_GENOME_MAJOR


def locate_sources_tool_major(root: Path, accession_base: str,
                              genome_name: str = "") -> dict:
    """Find the four sources for one genome in the `input/` layout."""
    root = Path(root)
    found = {}
    dep_dir = _find_subdir(root, "deposited")
    if dep_dir:
        hits = (sorted(dep_dir.glob(f"{accession_base}*.gb"))
                + sorted(dep_dir.glob(f"{accession_base}*.gbff")))
        if hits:
            found["deposited"] = hits[0]
    for key, pat in (("pharokka", "*_cds_final_merged_output.tsv"),
                     ("phold", "*_per_cds_predictions.tsv"),
                     ("phynteny", "phynteny.tsv")):
        sub = _find_subdir(root, key)
        if not sub:
            continue
        cand = sub / genome_name if genome_name else None
        hits = sorted(cand.glob(pat)) if cand and cand.is_dir() else []
        if not hits:
            # fall back to matching by accession prefix, so a directory named
            # slightly differently from the .gb file still resolves
            for d in sub.iterdir():
                if d.is_dir() and d.name.startswith(accession_base):
                    hits = sorted(d.glob(pat))
                    if hits:
                        break
        if hits:
            found[key] = hits[0]
    found["_missing_required"] = [k for k in REQUIRED if k not in found]
    return found


def locate_sources(genome_dir: Path, deposited_dir: Optional[Path],
                   accession_base: str) -> dict:
    """Find the four sources for one genome. Missing REQUIRED files are reported,
    never silently substituted — the substitution habit is what produced four
    failed re-baseline attempts.

    THREE PHYSICAL LAYOUTS ARE SUPPORTED for the deposited record, tried in this
    order, because all three exist in practice and none should be assumed:

      1. NESTED PER GENOME (genome-major with deposited as a fourth sibling):
             <genome_dir>/deposited/<accession>*.gb
         Sub-folder name matched case-insensitively via the same aliases as the
         tool-major layout (deposit, deposited, genbank, gb). This is the
         confirmed physical layout as of the V.4 Input/ tree: one genome folder
         holding all four sources side by side.

      2. FLAT, SEPARATE (the genome-major/--deposited convention):
             <deposited_dir>/<accession>*.gb
         Matched by accession glob, entirely independent of genome_dir. Used when
         `deposited_dir` is given and route 1 finds nothing.

      3. Neither present -> `deposited` is reported missing in
         `_missing_required`, and the run aborts (or the genome is skipped under
         --allow-missing-sources). Nothing is ever substituted.

    A `.gbk` sitting inside pharokka/, phold/ or phynteny/ alongside its required
    TSV — the operator's own contingency copy for genomes whose deposited record
    has zero CDS — is harmless and invisible here: the glob patterns below match
    only the TSV filename, never `*.gbk`. No `.gbk` is ever read by this contract,
    by design; see the module docstring.
    """
    genome_dir = Path(genome_dir)
    found = {}

    dep = []
    nested = _find_subdir(genome_dir, "deposited")
    if nested:
        dep = (sorted(nested.glob(f"{accession_base}*.gb"))
               + sorted(nested.glob(f"{accession_base}*.gbff")))
    if not dep and deposited_dir:
        dep = (sorted(Path(deposited_dir).glob(f"{accession_base}*.gb"))
               + sorted(Path(deposited_dir).glob(f"{accession_base}*.gbff")))
    if dep:
        found["deposited"] = dep[0]

    # B6 (2026-11-30): these three were hard-coded lowercase literals while the
    # deposited lookup above already went through `_find_subdir`. So the
    # alias-aware, case-insensitive rule that §3 states unconditionally --
    # "sub-directory names match case-insensitively, and `Phynteny`/`Pyhnteny`
    # both resolve" -- held on the TOOL-MAJOR path and not on this one, which is
    # the path every runner takes via `--sources`.
    #
    # Two measured consequences. `Pyhnteny`, the misspelling the alias table
    # exists to absorb, failed HERE even on NTFS; and because phynteny is
    # OPTIONAL the failure was SILENT -- no abort, exit 0, and the whole
    # Phynteny residual column set quietly reporting `unavailable`. On a
    # case-sensitive filesystem the same applied to any casing variant of all
    # three, where a miscased pharokka/phold at least aborts loudly via
    # `_missing_required` while a miscased phynteny does not.
    for sub, pat in (("pharokka", "*_cds_final_merged_output.tsv"),
                     ("phold", "*_per_cds_predictions.tsv"),
                     ("phynteny", "phynteny.tsv")):
        subdir = _find_subdir(genome_dir, sub)
        hits = sorted(subdir.glob(pat)) if subdir else []
        if hits:
            found[sub] = hits[0]
    found["_missing_required"] = [k for k in REQUIRED if k not in found]
    return found
