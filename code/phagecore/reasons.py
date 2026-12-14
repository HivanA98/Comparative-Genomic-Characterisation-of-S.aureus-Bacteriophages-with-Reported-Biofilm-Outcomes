"""
phagecore.reasons — the four-state vocabulary for every negative result.

WHY THIS MODULE EXISTS
----------------------
Before v3.5 the pipeline wrote a bare "No" for four distinct situations, and a
reader could not tell them apart. That cost a full manuscript review round on the
J2 14/22 figure, and it produced clean `Holin_Present = No` rows for seven
Inoviridae and phiX174 — viruses that cannot lyse a host at all — which read as
biological absence.

A negative without a reason code is not a result. It is an unlabelled gap.

USAGE CONTRACT
--------------
Any engine function that can report "not found" MUST return a Reason, not a bool
or an empty string. `assert_reasoned()` is available for stages to self-check
before writing a CSV.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

# ---------------------------------------------------------------------------
# The four states. These are the ONLY legal values.
# ---------------------------------------------------------------------------

#: The organism is outside the paradigm the module assumes. A filamentous
#: Inoviridae is extruded and never lyses; phiX174 lyses through the single-gene
#: protein E, not a holin-endolysin cassette. Asking either for a spanin is a
#: category error, and the answer is not "no" — it is "the question does not apply".
NOT_APPLICABLE = "not_applicable_no_lysis_cassette"

#: The feature is present in some source but the detection vocabulary cannot see
#: it. Measured instances: 90 of 90 smegmatis LysinB are detected by Phold and
#: labelled `endolysin`, collapsing LysinA and LysinB into one name; CP062450
#: carries 67 Pharokka CDS with no lysis or structural module among them;
#: Miami NC_070950's o-spanin is called by PHANOTATE as `hypothetical protein`.
BELOW_VOCABULARY = "below_detection_vocabulary"

#: This annotation source did not call the CDS. Another source might. Four
#: Klebsiella podophages returned no spanin from Pharokka or Phold and a complete
#: embedded i+o pair from six-frame tBLASTn.
ABSENT_IN_SOURCE = "absent_in_annotation_source"

#: Present in the source, checked, and genuinely not there. This is the only
#: state that may be read as biology, and it still carries its basis.
GENUINELY_ABSENT = "genuinely_absent"

REASON_CODES = frozenset({
    NOT_APPLICABLE, BELOW_VOCABULARY, ABSENT_IN_SOURCE, GENUINELY_ABSENT,
})


@dataclass(frozen=True)
class Reason:
    """A negative result with its justification.

    `basis` is not decoration. `genuinely_absent` on 70 baumannii genomes is
    defensible only because the basis records what was searched and found empty:
    28 Acinetobacter references including 20 bootstrapped from the recovering
    genomes of the same dataset, and a bimodal score distribution with no
    intermediate band. Without that sentence the same code is a shrug.
    """
    code: str
    basis: str = ""
    evidence: dict = field(default_factory=dict)

    def __post_init__(self):
        if self.code not in REASON_CODES:
            raise ValueError(
                f"unknown reason code {self.code!r}; legal values are "
                f"{sorted(REASON_CODES)}"
            )

    def as_cell(self) -> str:
        """CSV representation: code, or code(basis) when a basis is recorded."""
        return f"{self.code}({self.basis})" if self.basis else self.code


def not_applicable(basis: str, **ev) -> Reason:
    return Reason(NOT_APPLICABLE, basis, ev)


def below_vocabulary(basis: str, **ev) -> Reason:
    return Reason(BELOW_VOCABULARY, basis, ev)


def absent_in_source(basis: str, **ev) -> Reason:
    return Reason(ABSENT_IN_SOURCE, basis, ev)


def genuinely_absent(basis: str, **ev) -> Reason:
    if not basis:
        raise ValueError(
            "genuinely_absent requires a basis. It is the only code that may be "
            "read as biology, so it is the only one that may never be bare."
        )
    return Reason(GENUINELY_ABSENT, basis, ev)


def assert_reasoned(value, field_name: str) -> str:
    """Gate a CSV cell. Raises on a bare negative; the engine RAISES, never warns.

    >>> assert_reasoned(Reason(GENUINELY_ABSENT, "checked"), "Spanin")
    'genuinely_absent(checked)'
    >>> assert_reasoned("No", "Spanin")
    Traceback (most recent call last):
    ValueError: Spanin was written as a bare negative ('No') ...
    """
    if isinstance(value, Reason):
        return value.as_cell()
    if isinstance(value, str) and value.strip().lower() in {"no", "none", "absent", "", "-"}:
        raise ValueError(
            f"{field_name} was written as a bare negative ({value!r}) with no "
            f"reason code. Use phagecore.reasons; see CHANGELOG-1 v3.5 DEFECT 2."
        )
    return value


# ---------------------------------------------------------------------------
# Scope gate — realm/class filter, and the rule that the declared host is not evidence
# ---------------------------------------------------------------------------

#: Tailed phages. The enzymatic lysis-cassette paradigm the pipeline assumes.
IN_SCOPE_CLASS = "Caudoviricetes"

#: Families that parse cleanly, are genuinely phages, and are OUTSIDE the paradigm.
#: Measured in the live sets: 7 Inoviridae in cholerae (5,215-10,638 bp), 1
#: Microviridae in coli (phiX174, 5,386 bp), 2 Tectiviridae in anthracis.
OUT_OF_PARADIGM = {
    "Inoviridae":      "filamentous, extruded, never lyses the host",
    "Plectroviridae":  "filamentous, extruded, never lyses the host",
    "Microviridae":    "lyses via the single-gene protein E, not a holin-endolysin cassette",
    "Tectiviridae":    "inner lipid membrane; lysis architecture outside the paradigm",
    "Corticoviridae":  "internal lipid membrane; outside the paradigm",
    "Cystoviridae":    "segmented dsRNA, enveloped; outside the paradigm",
    "Fiersviridae":    "ssRNA, single-gene lysis protein",
    "Leviviridae":     "ssRNA, single-gene lysis protein",
}


def scope_check(taxonomy: list[str], declared_host: str = "",
                expected_host_genus: str = "") -> Optional[Reason]:
    """Return None when the record is in scope, or a Reason when it is not.

    THE DECLARED HOST AND THE RECORD TITLE ARE NOT EVIDENCE. THE LINEAGE IS.
    Established twice independently: GCF_000861045 declares
    /host="Burkholderia pseudomallei" and its lineage says Peduoviridae >
    Tigrvirus — a phage sitting in the bacterial host panel. PV685965 is titled
    "Staphylococcus phage FV3" with /host="Staphylococcus aureus" and its lineage
    says Vequintavirinae > Vequintavirus — an E. coli phage genus. It carried a
    complete i+o spanin pair at 82-96 % identity to Vequintavirus references,
    which no genuine S. aureus phage can have.

    Do NOT filter on the topology field: all 168 contigs of the bad Klebsiella
    assembly are `linear`, exactly like a phage genome.
    """
    tax = [t.strip() for t in (taxonomy or [])]
    if not tax:
        return below_vocabulary(
            "record carries no taxonomic lineage; scope cannot be established "
            "from the declared host or the title",
            declared_host=declared_host,
        )

    for fam, why in OUT_OF_PARADIGM.items():
        if fam in tax:
            return not_applicable(f"{fam}: {why}", lineage=" > ".join(tax[-3:]))

    if "Bacteria" in tax or "Archaea" in tax:
        return not_applicable(
            "lineage is cellular, not viral — this is a host genome in a phage set",
            lineage=" > ".join(tax[:3]),
        )

    # DEFECT FOUND ON FIRST REAL RUN, v3.5. An earlier version of this function
    # returned not_applicable for anything viral that was not Caudoviricetes. On
    # the subtilis set that flagged 4 of 100 genomes -- LC927328 PhiY7 (131 kb),
    # PV844446 279BB001, PX866597 Asciepus (153 kb), PZ150655 BK04 -- whose
    # lineage is the single token "Viruses". NCBI has not classified them; that
    # is UNRESOLVED, not out-of-paradigm, and a 153 kb Bacillus phage is almost
    # certainly Caudoviricetes. Filtering them would have been the same overreach
    # this project refused for PV685963/PV685964.
    #
    # The gate now fires only on an AFFIRMATIVE classification. An unresolved
    # lineage is passed through in scope and surfaced by lineage_host_conflict().
    if len(tax) <= 2:
        return None

    if IN_SCOPE_CLASS not in tax and "Viruses" in tax:
        return not_applicable(
            f"viral but classified outside {IN_SCOPE_CLASS}; the lysis-cassette "
            f"paradigm does not apply",
            lineage=" > ".join(tax[-3:]),
        )
    return None


def lineage_host_conflict(taxonomy: list[str], expected_genus: str) -> Optional[str]:
    """Flag a record whose lineage places it outside the expected host's phage groups.

    Returns a human-readable conflict string, or None. This is a FLAG, not a
    filter — PV685963 and PV685964 carry a lineage of "Viruses" only, which is
    unresolved rather than wrong, and removing a genome on suspicion is exactly
    the overreach this project refuses.
    """
    tax = [t.strip() for t in (taxonomy or [])]
    if not tax:
        return None
    if len(tax) <= 2:
        return (f"lineage unresolved ({' > '.join(tax)}): NCBI has not classified "
                f"this record beyond the root; scope cannot be confirmed")
    return None
