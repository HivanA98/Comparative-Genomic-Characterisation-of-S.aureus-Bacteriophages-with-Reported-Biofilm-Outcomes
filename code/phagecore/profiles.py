"""
phagecore.profiles
==================
Host-profile system — the seam along which Phase 2 (other bacteria) plugs in.

A HostProfile carries every piece of HOST-SPECIFIC knowledge that the engine
needs but must not hard-code:

  * taxonomy_overrides     subfamily -> family map (curated, citable)
  * size/GC/CDS bounds      plausibility envelope for QC
  * keyword sets            holin / RBP / lysis collection vocabularies
  * length priors           endolysin length windows used by ranking
  * VAPH length threshold   above which a lytic CDS is a virion-associated enzyme
  * reference accession     tBLASTn LysK reference for keyword-missed endolysins
  * active_lysis_modules    which detection modules run (Phase 2: +spanin/+lysinB)
  * curation registry       KNOWN_CASES — manually validated per-host exceptions

v3.0 ships ONE CALIBRATED built-in profile, `staphylococcus_aureus` (from the
22-phage validated set + 150/105-phage stress tests), PLUS TWO UNVALIDATED
SCAFFOLDS (`gram_negative_generic`, `mycobacterium`) whose lysis biology still
needs the spanin / lysinB modules (registered as stubs that fail loudly).
Additional host profiles are supplied as YAML files at
runtime (--profile path/to/ecoli.yaml). The YAML loader is OPTIONAL: if PyYAML
is not installed, the built-in Staph profile still works, so Phase 1 has zero
new dependencies. PyYAML is only needed to load external profiles in Phase 2.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

log = logging.getLogger("phagecore.profiles")


# ===========================================================================
# Profile container
# ===========================================================================

@dataclass
class HostProfile:
    name: str
    display_name: str
    gram: str                                   # "positive" | "negative" | "acid-fast"

    # --- taxonomy ---
    default_class: str
    taxonomy_overrides: dict                     # subfamily -> family

    # --- QC plausibility envelope ---
    min_cds_genome_size_bp: int                  # >= this with 0 CDS => FAIL
    size_bounds_bp: tuple                        # (lo, hi) warn outside
    gc_bounds_pct: tuple                         # (lo, hi) warn outside

    # --- detection vocabularies ---
    holin_keywords: tuple
    rbp_keywords: tuple
    lysis_keywords: tuple                        # broad collection net
    nonlytic_markers: tuple
    vaph_markers: tuple
    lytic_domain_terms: tuple

    # --- endolysin length priors / ranking ---
    vaph_length_threshold_aa: int
    endolysin_canonical_window_aa: tuple         # strong bonus
    endolysin_plausible_window_aa: tuple         # weak bonus

    # --- tBLASTn fallback ---
    reference_accession: str                     # auto-extracted LysK reference

    # --- special-case runtime flag sets ---
    intron_split_accessions: frozenset
    hnh_fragmented_accessions: frozenset

    # --- curation registry (validated exceptions) ---
    known_cases: dict

    # --- Phase 2 module switchboard ---
    # Modules registered in phagecore.lysis; only those listed here run.
    active_lysis_modules: tuple = ("endolysin", "holin")
    # v3.6 / v3.7 per-host module VALUES, loaded as plain dicts. The i/o/u
    # architecture MECHANICS live in phagecore.spanin and are deliberately NOT
    # reachable from a profile — in a profile they could drift per host, which is
    # the defect class behind the three rbp.py failures.
    spanin: dict = field(default_factory=dict)
    lysinB: dict = field(default_factory=dict)
    # v3.8 Bootstrap: stage scope is enforced by the engine, not by convention.
    bootstrap_mode: bool = False
    allowed_stages: tuple = ()
    refused_stages: dict = field(default_factory=dict)

    # --- v3.0: host naming of neutral evidence keys ---
    # Maps an engine evidence key (phagecore.lysis.EV_*) -> the display label
    # this host wants in the audit CSV. Engine falls back to a neutral default
    # for any key omitted. This is where "LysK-type" (a Staph name) now lives,
    # OUT of the engine. NOTE (v3.0 semantics change): `lytic_domain_terms` is
    # now the set of EVIDENCE KEYS that count as a free endolysin for this host
    # (consumed by classify_candidate), NOT free-text domain substrings as in
    # v2.x where the field was defined but never read.
    domain_labels: dict = field(default_factory=dict)

    # --- v3.0 S5 (RBP/depolymerase) host CONTENT (Tier-3 boundary) ---
    biofilm_matrix: str = ""                       # e.g. "PNAG/PIA" | "EPS/TasA/gamma-PGA"
    matrix_depolymerase_terms: tuple = ()          # enzyme signatures on the THESIS axis
    ambiguous_matrix_terms: tuple = ()             # host-specific ambiguity (Staph: GH73)
    s2_annotation_gap_accessions: tuple = ()       # per-host S2="No" list (was S2_NO_ACCESSIONS)
    depolymerase_known_cases: tuple = ()           # curated dicts {accession,verdict,evidence,source}

    # --- v3.0 S5-S7 host anchors (CONFIG; content stays per-host data) ---
    host_reference_acc: str = ""          # S7: reference host genome accession
                                          #     (e.g. NC_007795.1 aureus, NC_000964.3 subtilis)
    trna_ground_truth_acc: str = ""       # S6: primary anchor (complete isotype/anticodon annotation)
    trna_secondary_anchor_acc: str = ""   # S6: secondary anchor for concordance cross-check
    trna_canonical_isotypes: tuple = ()   # S6: DERIVED from the anchor(s), never assumed

    # --- precision denylist ---
    # Products/domains that match a broad collection keyword (e.g. "hydrolase")
    # but are NOT peptidoglycan hydrolases. Caught at classification time so they
    # are never selected as the endolysin representative (dUTPase, chaperonin,
    # ribonuclease, NTPase, tail spike, ...). Empty by default for safety.
    non_endolysin_markers: tuple = ()

    # --- dedup behaviour ---
    prefer_refseq_representative: bool = True


# ===========================================================================
# Built-in Staphylococcus aureus profile (Phase 1)
# Calibrated against the 22-phage validated set + 105-phage stress test.
# ===========================================================================

STAPH_AUREUS = HostProfile(
    name="staphylococcus_aureus",
    display_name="Staphylococcus aureus",
    gram="positive",
    default_class="Caudoviricetes",
    # Resolved from lineage first; this map is the curated fallback only.
    # Confirmed entries from the validated work are kept; entries that newly
    # appear at 105-scale are left to the lineage or flagged for ICTV check
    # rather than guessed.
    taxonomy_overrides={
        "Twortvirinae": "Herelleviridae",
        "Rakietenvirinae": "Rountreeviridae",
        "Azeredovirinae": "Unassigned",      # no family in NCBI lineage (EW, SA13)
        # Wallmarkvirinae / Bronfenbrennervirinae / Vequintavirinae intentionally
        # NOT guessed here: resolved from lineage when present, else flagged.
    },
    min_cds_genome_size_bp=10_000,           # any phage >=10 kb must have CDS
    size_bounds_bp=(15_000, 300_000),        # 16.9 kb micro .. 274 kb jumbo (observed)
    gc_bounds_pct=(28.0, 38.0),              # Staph-phage typical; FV3 43.5% -> flag
    holin_keywords=(
        "holin", "putative holin", "class i holin", "class ii holin",
        "phage holin",
    ),
    rbp_keywords=(
        "tail fiber", "tail fibre", "receptor binding protein",
        "receptor-binding protein", "tail spike", "tailspike", "tail-spike",
        "host recognition protein", "adsorption protein",
        "baseplate receptor-binding", "host specificity protein",
        # bare "rbp" handled with word-boundary matching in lysis.py
    ),
    lysis_keywords=(
        "lysin", "endolysin", "lysk", "amidase", "chap", "peptidase",
        "hydrolase", "muramidase", "glucosaminidase", "glycosidase",
        "lysozyme", "peptidoglycan", "nlpc", "p60",
    ),
    nonlytic_markers=("ybia", "nadar"),
    vaph_markers=(
        "tail", "baseplate", "structural", "virion", "lid_weld",
        "phage_lysozyme2", "tail-anchored", "tail associated", "tail-associated",
    ),
    # v3.0: EVIDENCE KEYS that count as a free endolysin (consumed by
    # classify_candidate). This set is the former hardcoded classify tuple,
    # moved out of the engine; it reproduces the v2.x free/not-free decision
    # byte-for-byte on the 150-set (hydrolase_generic / peptidase_generic are
    # deliberately EXCLUDED -> they stay 'uncertain', exactly as before).
    lytic_domain_terms=(
        "chap", "amidase", "chap_amidase", "peptidase_m15", "glucosaminidase",
        "nlpc_p60", "muramidase", "glycosidase", "endolysin_generic",
        "peptidoglycan_hydrolase",
    ),
    vaph_length_threshold_aa=700,            # Twort 1269-aa tail lysozyme is VAPH
    endolysin_canonical_window_aa=(440, 520),# full LysK
    endolysin_plausible_window_aa=(200, 600),
    reference_accession="MN336261",          # Sb1_8383 LysK
    intron_split_accessions=frozenset({"MN047438", "MF398190"}),
    hnh_fragmented_accessions=frozenset({"MN336262", "MN336263"}),
    known_cases={
        "MN047438": dict(status="intron-split", identity=None,
            note="lysK.1 N-terminal amidase moiety (~209 aa); full LysK ~495 aa "
                 "across a self-splicing intron (Kornienko 2020, Viruses, TU16)."),
        "MF398190": dict(status="intron-split", identity=None,
            note="lysK.1 N-terminal amidase moiety (~209 aa); same architecture "
                 "as MN047438."),
        "MN045228": dict(status="tblastn-recovered", identity=99.0,
            note="free LysK missed by keyword scan; recovered by tBLASTn vs "
                 "Sb1_8383 at 99% (full ~495 aa, CHAP+Amidase+SH3b)."),
        "NC_019726": dict(status="tblastn-recovered", identity=99.0,
            note="free 495-aa LysK recovered by tBLASTn vs Sb1_8383 at 99%; "
                 "keyword scan returned a 295-aa virion-associated NlpC/P60."),
        "MN336262": dict(status="hnh-disrupted", identity=None,
            note="no intact endolysin ORF (HNH endonuclease insertion); 141-aa "
                 "CHAP fragment recovered by tBLASTn (Kornienko 2023)."),
        "MN336263": dict(status="hnh-disrupted", identity=None,
            note="no intact endolysin ORF (HNH insertion); 141-aa CHAP fragment "
                 "recovered by tBLASTn."),
        "NC_007021": dict(status="vaph", identity=45.0,
            note="1269-aa phage tail lysozyme (Phage_lysozyme2), tail-anchored — "
                 "virion-associated peptidoglycan hydrolase, not a free endolysin."),
        "NC_007056": dict(status="divergent-endolysin", identity=None,
            note="576-aa NAGPA phosphodiester glycosidase, no SH3b CBD — a "
                 "divergent free endolysin (outgroup lineage)."),
    },
    active_lysis_modules=("endolysin", "holin"),  # Phase 2 adds "spanin","lysinB"
    # v3.0: reproduces the exact v2.x infer_domain() display strings so the
    # audit CSV Inferred_Domain column is byte-identical. "LysK-type" and
    # "NADAR/YbiA" — the only Staph-specific names — now live HERE, not in the
    # engine. Keys omitted here fall back to the engine's neutral defaults
    # (which already equal the v2.x strings for CHAP/Amidase/etc.).
    host_reference_acc="NC_007795.1",       # NCTC 8325 (S7 host)
    trna_ground_truth_acc="NC_023009",      # Sb-1 (S6 primary anchor, complete anticodons)
    trna_secondary_anchor_acc="",           # Staph used a single anchor
    trna_canonical_isotypes=("Ile", "Phe", "Asp"),  # Sb-1-derived, CAT-corrected: the CAT tRNA is Ile2 (ATA via lysidine), NOT Met; Trp dropped (not recovered)
    domain_labels={
        "nonlytic": "NADAR/YbiA (non-lytic)",
        "tail_lysozyme": "Phage_lysozyme2 (tail lysozyme)",
        "chap_amidase": "CHAP + Amidase (LysK-type)",
        "chap": "CHAP",
        "amidase": "Amidase",
        "peptidase_m15": "Peptidase_M15",
        "glucosaminidase": "Glucosaminidase",
        "nlpc_p60": "NlpC/P60",
        "muramidase": "Muramidase/Phage_lysozyme",
        "glycosidase": "Glycosidase (phosphodiester/NAGPA)",
        "endolysin_generic": "LysK-type (unspecified)",
        "peptidoglycan_hydrolase": "Peptidoglycan hydrolase",
        "peptidase_generic": "Peptidase (unspecified — verify)",
        "hydrolase_generic": "Hydrolase (unspecified — verify; may be non-PG)",
        "unknown": "unknown",
    },
    # Denylist calibrated from InterPro confirmation of the 59-unique set: these
    # matched the broad "hydrolase"/"peptidase" net but are not PG hydrolases.
    # Checked against the product/gene identity (not free-text notes) to avoid
    # excluding a real endolysin whose note merely mentions a neighbouring gene.
    non_endolysin_markers=(
        "dutpase", "deoxyuridine", "nucleotidohydrolase",
        "pyrophosphohydrolase", "pyrophosphatase", "dctp",      # dUTPase family
        "chaperonin", "groel", "cpn60", "chaperone",            # GroEL + chaperones
        # ("chap" keyword substring-matches "chaperone"/"chaperonin"; the denylist
        #  is checked before classification so these never become endolysins)
        "ribonuclease", "rnase", "hydroxyacylglutathione",      # RNase Z
        "p-loop", "nucleoside triphosphate hydrolase",          # P-loop NTPase
        "tail spike", "tailspike", "tail-spike",                # tail spike / depolymerase
    ),
    prefer_refseq_representative=True,
    biofilm_matrix="PNAG/PIA",
    matrix_depolymerase_terms=(
        "pectin lyase", "pectate lyase", "pectin/pectate", "parallel beta-helix",
        "right-handed beta-helix", "pectin lyase fold", "polysaccharide lyase",
        "sialidase", "neuraminidase", "bnr/asp-box", "sgnh", "gdsl",
        "carbohydrate esterase", "dextranase", "levanase", "hyaluronidase",
        "rhamnosidase", "alginate lyase",
    ),
    ambiguous_matrix_terms=(
        "glycoside hydrolase", "glycosyl hydrolase", "family 73", "glucosaminidase",
        "n-acetylglucosaminidase", "glycoside hydrolase/deacetylase",
    ),
    s2_annotation_gap_accessions=(
        "KY779849", "MN336261", "MN336262", "MN336263",
        "NC_047724", "NC_047725", "NC_047726", "NC_047727",
    ),
    # depolymerase_known_cases (D4): B6 giant-carrier depolymerase DOMAINS confirmed
    # by Dali. Keyword scan cannot see a depolymerase domain inside a 2700-3084 aa
    # tail-fibre carrier, so these are recorded as curated known_cases (source-tagged).
    depolymerase_known_cases=(
        {"accession": "MW349129.1", "protein_id": "QQO92708.1",
         "verdict": "matrix_depolymerase",
         "evidence": "Dali Z=27.4 pectate lyase fold (1ru4); domain in 2706-aa Madawaska carrier",
         "source": "Dali"},
        {"accession": "OR770614.1", "protein_id": "WPH64123.1",
         "verdict": "matrix_depolymerase",
         "evidence": "Dali Z=13.1 hyaluronate lyase fold (4d0q); domain in 2781-aa PB50 carrier",
         "source": "Dali"},
        {"accession": "NC_054982.1", "protein_id": "YP_010080028.1",
         "verdict": "matrix_depolymerase",
         "evidence": "Dali Z=30.3 SGNH esterase fold (8gkd); Sebago",
         "source": "Dali"},
        {"accession": "MW349128.1", "protein_id": "QQO92446.1",
         "verdict": "matrix_depolymerase",
         "evidence": "locked B6 lineage (v2.3.2 Dali); hyaluronate-lyase/xylanase in 3084-aa Machias carrier",
         "source": "Dali"},
        {"accession": "NC_030652.1", "protein_id": "YP_009268692.1",
         "verdict": "matrix_depolymerase",
         "evidence": "SGNH esterase (keyword + B6 lineage); phage 80; substrate pending wet-lab",
         "source": "NCBI"},
    ),

)


# ===========================================================================
# Phase-2 SCAFFOLD profiles (runnable now). active_lysis_modules deliberately
# excludes spanin/lysinB so S1/S2/S4 run on non-aureus genomes for the
# host-AGNOSTIC layers (genome stats, holin/RBP, endolysin). Full Gram-negative
# / Mycobacterium lysis characterisation awaits the spanin / lysinB modules.
# These are intentionally GENERIC starting points; tune per genus via YAML.
# ===========================================================================

_DENYLIST_COMMON = (
    "dutpase", "deoxyuridine", "nucleotidohydrolase", "pyrophosphohydrolase",
    "pyrophosphatase", "dctp", "chaperonin", "groel", "cpn60", "chaperone",
    "ribonuclease", "rnase", "hydroxyacylglutathione", "p-loop",
    "nucleoside triphosphate hydrolase", "tail spike", "tailspike", "tail-spike",
)

GRAM_NEGATIVE_GENERIC = HostProfile(
    name="gram_negative_generic",
    display_name="Gram-negative host (generic)",
    gram="negative",
    default_class="Caudoviricetes",
    taxonomy_overrides={
        # A few high-confidence current placements; everything else is resolved
        # from the lineage or flagged for ICTV verification (never guessed).
        "Tevenvirinae": "Straboviridae",
        "Studiervirinae": "Autographiviridae",
        "Vequintavirinae": "Straboviridae",
    },
    min_cds_genome_size_bp=8_000,
    size_bounds_bp=(30_000, 360_000),     # T7 ~40 kb .. jumbo phiKZ ~280 kb
    gc_bounds_pct=(33.0, 66.0),
    holin_keywords=("holin", "putative holin", "phage holin", "pinholin",
                    "antiholin"),
    rbp_keywords=(
        "tail fiber", "tail fibre", "long tail fiber", "short tail fiber",
        "receptor binding protein", "receptor-binding protein", "tail spike",
        "tailspike", "host specificity protein",
    ),
    lysis_keywords=(
        "endolysin", "lysin", "lysozyme", "amidase", "transglycosylase",
        "muramidase", "peptidase", "hydrolase", "peptidoglycan", "glycoside",
        "spanin",
    ),
    nonlytic_markers=(),
    vaph_markers=("tail", "baseplate", "structural", "virion",
                  "tail-associated"),
    # v3.0: EVIDENCE KEYS (scaffold — tune per genus; not validated).
    lytic_domain_terms=(
        "amidase", "muramidase", "glucosaminidase", "glycosidase",
        "endolysin_generic", "peptidoglycan_hydrolase", "chap", "nlpc_p60",
    ),
    vaph_length_threshold_aa=400,
    endolysin_canonical_window_aa=(140, 220),   # lambda R / T4 e / T7
    endolysin_plausible_window_aa=(120, 400),
    reference_accession="",                       # supply per host via --reference
    intron_split_accessions=frozenset(),
    hnh_fragmented_accessions=frozenset(),
    known_cases={},
    active_lysis_modules=("endolysin", "holin"),  # spanin NOT yet implemented
    non_endolysin_markers=_DENYLIST_COMMON,
    prefer_refseq_representative=True,
)

MYCOBACTERIUM = HostProfile(
    name="mycobacterium",
    display_name="Mycobacterium host (acid-fast)",
    gram="acid-fast",
    default_class="Caudoviricetes",
    taxonomy_overrides={},
    min_cds_genome_size_bp=8_000,
    size_bounds_bp=(40_000, 165_000),     # D29 ~49 kb, jumbo myco up to ~160 kb
    gc_bounds_pct=(56.0, 72.0),           # mycobacteriophages are high-GC
    holin_keywords=("holin", "putative holin", "phage holin"),
    rbp_keywords=("tail fiber", "tail fibre", "receptor binding protein",
                  "minor tail protein", "tail tip"),
    lysis_keywords=(
        "endolysin", "lysin", "lysin a", "lysa", "lysin b", "lysb", "amidase",
        "peptidase", "muramidase", "lysozyme", "hydrolase", "peptidoglycan",
        "esterase", "cutinase",
    ),
    nonlytic_markers=(),
    vaph_markers=("tail", "structural", "virion"),
    # v3.0: EVIDENCE KEYS (scaffold — tune per genus; not validated).
    lytic_domain_terms=(
        "amidase", "muramidase", "peptidoglycan_hydrolase", "endolysin_generic",
        "glucosaminidase", "chap",
    ),
    vaph_length_threshold_aa=600,
    endolysin_canonical_window_aa=(250, 480),   # LysA is larger/modular
    endolysin_plausible_window_aa=(150, 600),
    reference_accession="",
    intron_split_accessions=frozenset(),
    hnh_fragmented_accessions=frozenset(),
    known_cases={},
    active_lysis_modules=("endolysin", "holin"),  # lysinB NOT yet implemented
    non_endolysin_markers=_DENYLIST_COMMON,
    prefer_refseq_representative=True,
)


_BUILTINS = {p.name: p for p in (STAPH_AUREUS, GRAM_NEGATIVE_GENERIC,
                                 MYCOBACTERIUM)}


# ===========================================================================
# Loader
# ===========================================================================

def load_profile(spec: Optional[str]) -> HostProfile:
    """
    Resolve a profile from a name (built-in) or a path to a YAML file.

    spec is None                             -> ValueError (no silent default).
    spec == a built-in name                  -> that built-in profile.
    spec ending in .yaml/.yml                -> external profile.
    """
    if spec is None:
        raise ValueError(
            "No host profile specified. v3.0 removes the silent Staphylococcus "
            "aureus default to prevent wrong-host runs. Pass --profile <name|path>. "
            f"Built-ins: {', '.join(sorted(_BUILTINS))} (only staphylococcus_aureus "
            "is calibrated). Or give a path to a .yaml profile.")
    if spec in _BUILTINS:
        return _BUILTINS[spec]

    path = Path(spec)
    if path.suffix.lower() in (".yaml", ".yml"):
        return _load_yaml_profile(path)

    raise ValueError(
        f"Unknown profile '{spec}'. Use a built-in name "
        f"({', '.join(sorted(_BUILTINS))}) or a path to a .yaml profile."
    )


DRAFT_SENTINEL = "DRAFT_DO_NOT_RUN"


def assert_not_draft(profile) -> None:
    """Refuse a machine-generated draft profile.

    A Bootstrap run emits a draft YAML whose derived values are written as
    COMMENTS and whose active fields are empty. That file is syntactically valid
    and would load and run. Six months later nobody remembers that its
    `rbp_keywords` came from a frequency list rather than curation.

    The concrete danger is already visible in the data: the vocabulary census on
    S. aureus surfaces `tail protein with lysin activity` at 50 occurrences. An
    auto-populated profile would promote it to rbp_keywords -- the same substring
    trap as `lysin a`, which matched 130 CDS that were all tail proteins.
    """
    if getattr(profile, "name", "") == DRAFT_SENTINEL:
        raise ValueError(
            f"profile is a machine-generated DRAFT and will not run. Curate it "
            f"first: uncomment the CANDIDATE lines you accept, delete the rest, "
            f"and change `name:` from {DRAFT_SENTINEL} to the real profile name. "
            f"Derived numbers are proposals, not decisions -- see "
            f"BOOTSTRAP_PROFILE_DESIGN.md.")


def assert_stage_allowed(profile, stage: str) -> None:
    """Enforce Bootstrap stage scope. Called at the top of every stage.

    A Bootstrap profile runs S1/S2/S3/S4/S6 and REFUSES S5 and S7. It refuses
    loudly rather than running degraded, because a degraded run emits a complete
    table that looks like a result: core-only vocabulary recovers 4.2 % of RBP
    candidates on M. smegmatis against the calibrated profile, and 0 of 6
    ambiguous-matrix terms.
    """
    if not getattr(profile, "bootstrap_mode", False):
        return
    allowed = set(getattr(profile, "allowed_stages", ()) or ())
    if stage in allowed:
        return
    why = (getattr(profile, "refused_stages", {}) or {}).get(
        stage, "not in allowed_stages for this Bootstrap profile")
    raise NotImplementedError(
        f"{stage} is REFUSED under profile '{profile.name}': {why}\n"
        f"  Bootstrap is an evidence-gathering pass. Run {sorted(allowed)}, "
        f"author the real profile from the census and derivation CSVs, then "
        f"re-run the full pipeline with it.")


def accession_stem(accession: str) -> str:
    """
    The version-free form of an accession: 'NC_005880.2' -> 'NC_005880'.

    TWO FORMS, ONE CONVENTION (2026-12-01)
        The panel and the §3b declaration gate are VERSIONED: a run is declared
        over 'NC_005880.2', and a version bump is exactly the drift the gate is
        there to catch. The lysis curation registries are matched on the STEM --
        lysis.py builds `acc = record.id.split(".")[0]` and tests membership
        with that -- so a curated status follows the genome across a version
        bump, which is what a curator means by "this genome's endolysin is
        intron-split".

        Both are right, and the forms must not be "tidied" into each other.
        What was wrong is that nothing enforced the convention: AureusPhage
        carried 8 version-free `known_cases` keys (3 of them NC_: NC_019726,
        NC_007021, NC_007056) while all 64 `depolymerase_known_cases` entries
        across 8 profiles carried versions. Rewriting those 3 keys to the
        versioned form -- the obvious way to make the two files "consistent" --
        would have silently stopped select_for_genome() finding them, because
        the lookup strips the version first. So the loader normalises instead:
        a registry key may be written either way and means the same thing, and
        tests/test_profile_accession_form.py pins both conventions.
    """
    return str(accession).strip().split(".")[0]


def _stem_keyed(mapping: dict, *, field: str, profile_name: str) -> dict:
    """
    Re-key a curation registry on the accession stem.

    Refuses a collision rather than picking a winner: two curated entries whose
    stems are equal (say 'NC_005880.1' and 'NC_005880.2') are two different
    claims about one genome, and there is no safe way to choose. That is a
    profile error, not an input-set question, so it is fatal here -- unlike the
    §3b input declaration, which reports and continues.
    """
    out: dict = {}
    origin: dict = {}
    for key, value in (mapping or {}).items():
        stem = accession_stem(key)
        if stem in out:
            raise ValueError(
                f"profile '{profile_name}': {field} declares two entries for the "
                f"same genome - '{origin[stem]}' and '{key}' share the accession "
                f"stem '{stem}'. Keep one; a curated status applies to the genome, "
                f"not to one version of its record.")
        out[stem] = value
        origin[stem] = key
    return out


def _stem_set(values, *, field: str, profile_name: str) -> frozenset:
    """Accession set re-keyed on the stem; see accession_stem()."""
    seen: dict = {}
    for v in (values or ()):
        stem = accession_stem(v)
        if stem in seen and seen[stem] != str(v):
            raise ValueError(
                f"profile '{profile_name}': {field} lists '{seen[stem]}' and "
                f"'{v}', which are the same genome ('{stem}'). Keep one.")
        seen[stem] = str(v)
    return frozenset(seen)


def _load_yaml_profile(path: Path) -> HostProfile:
    """Load an external profile. Requires PyYAML (Phase 2 only)."""
    try:
        import yaml
    except ImportError as exc:                          # pragma: no cover
        raise ImportError(
            "Loading an external profile needs PyYAML: pip install pyyaml. "
            "The built-in 'staphylococcus_aureus' profile needs no extra deps."
        ) from exc
    data = yaml.safe_load(path.read_text(encoding="utf-8"))

    def tup(key, default=()):
        return tuple(data.get(key, default) or default)

    # Named in every registry error below, so a malformed curation entry says
    # which profile it came from rather than only which field.
    _pname = str(data.get("name") or path.name)

    return HostProfile(
        name=data["name"],
        display_name=data.get("display_name", data["name"]),
        gram=data.get("gram", "unknown"),
        default_class=data.get("default_class", "Caudoviricetes"),
        taxonomy_overrides=dict(data.get("taxonomy_overrides", {})),
        min_cds_genome_size_bp=int(data.get("min_cds_genome_size_bp", 10_000)),
        # null means BOUNDS DISABLED (Bootstrap), not "use a default". A default
        # here would emit qc PASS from an envelope nobody derived, which is a
        # false assurance; S1 writes qc_status = uncalibrated instead.
        size_bounds_bp=(tuple(data["size_bounds_bp"])
                        if data.get("size_bounds_bp") else None),        gc_bounds_pct=(tuple(data["gc_bounds_pct"])
                       if data.get("gc_bounds_pct") else None),
        holin_keywords=tup("holin_keywords"),
        rbp_keywords=tup("rbp_keywords"),
        lysis_keywords=tup("lysis_keywords"),
        nonlytic_markers=tup("nonlytic_markers"),
        vaph_markers=tup("vaph_markers"),
        lytic_domain_terms=tup("lytic_domain_terms"),
        vaph_length_threshold_aa=(int(data["vaph_length_threshold_aa"])
                                  if data.get("vaph_length_threshold_aa") else None),
        endolysin_canonical_window_aa=(
            tuple(data["endolysin_canonical_window_aa"])
            if data.get("endolysin_canonical_window_aa") else None),
        endolysin_plausible_window_aa=(
            tuple(data["endolysin_plausible_window_aa"])
            if data.get("endolysin_plausible_window_aa") else None),
        reference_accession=data.get("reference_accession", ""),
        # Stem-keyed on purpose: see accession_stem(). A registry entry may be
        # written with or without the version and means the same genome.
        intron_split_accessions=_stem_set(
            data.get("intron_split_accessions", []),
            field="intron_split_accessions", profile_name=_pname),
        hnh_fragmented_accessions=_stem_set(
            data.get("hnh_fragmented_accessions", []),
            field="hnh_fragmented_accessions", profile_name=_pname),
        known_cases=_stem_keyed(data.get("known_cases", {}),
                                field="known_cases", profile_name=_pname),
        active_lysis_modules=tuple(data.get("active_lysis_modules",
                                            ("endolysin", "holin"))),
        # v3.6 / v3.7 module value blocks. Loaded as plain dicts on purpose: the
        # per-host VALUES live here, while the i/o/u architecture MECHANICS live
        # in phagecore.spanin and must not be reachable from a profile, or they
        # could drift per host.
        spanin=dict(data.get("spanin", {}) or {}),
        lysinB=dict(data.get("lysinB", {}) or {}),
        bootstrap_mode=bool(data.get("bootstrap_mode", False)),
        allowed_stages=tuple(data.get("allowed_stages", ()) or ()),
        refused_stages=dict(data.get("refused_stages", {}) or {}),
        domain_labels=dict(data.get("domain_labels", {})),
        host_reference_acc=data.get("host_reference_acc", ""),
        trna_ground_truth_acc=data.get("trna_ground_truth_acc", ""),
        trna_secondary_anchor_acc=data.get("trna_secondary_anchor_acc", ""),
        trna_canonical_isotypes=tuple(data.get("trna_canonical_isotypes", ())),
        biofilm_matrix=data.get("biofilm_matrix", ""),
        matrix_depolymerase_terms=tuple(data.get("matrix_depolymerase_terms", ())),
        ambiguous_matrix_terms=tuple(data.get("ambiguous_matrix_terms", ())),
        s2_annotation_gap_accessions=tuple(data.get("s2_annotation_gap_accessions", ())),
        depolymerase_known_cases=tuple(data.get("depolymerase_known_cases", ())),
        non_endolysin_markers=tup("non_endolysin_markers"),
        prefer_refseq_representative=bool(
            data.get("prefer_refseq_representative", True)),
    )


def available_builtin_profiles() -> list[str]:
    return sorted(_BUILTINS)
