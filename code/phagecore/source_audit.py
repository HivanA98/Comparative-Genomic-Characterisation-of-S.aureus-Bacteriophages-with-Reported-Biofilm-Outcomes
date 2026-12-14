"""Read-only views of evidence matched by the existing reconciliation.

Two kinds of view, kept separate on purpose:

  * write_summary / write_evidence  -- per-source INPUT audit (Table1A/Table2A),
    computed from the merged CDS set's `source_evidence`.
  * write_sourcewise_table          -- the per-source COMPARISON (Table3...),
    computed by running the detection funnel on EACH source's raw product
    labels SEPARATELY, deliberately NOT from the merged CDS set. Merge applies
    precedence (Phold > Pharokka > deposited), which discards the GB and
    Pharokka calls once Phold wins; deriving the comparison from the merge would
    make the three arms identical. This is the J2 Table III shape and is the one
    place the pipeline reports all three sources side by side instead of the
    single merged answer. ARCHITECTURE sec.12 (derive downstream), sec.8
    (compare only within a source).
"""
import pandas as pd

from . import reasons
from .sources import _informative

SOURCES = ("deposited", "pharokka", "phold", "phynteny")

# The three annotation arms that J2 compares. Phynteny is NOT a fourth arm: it
# returns a PHROG category + confidence (median 0.236), never a product name, so
# it is reported as the residual it resolves, not as a module call. See
# ARCHITECTURE sec.3 and CHANGELOG-1 v3.7.
ARMS = (("GB", "deposited"), ("Phk", "pharokka"), ("Phd", "phold"))


def _inputs(genome):
    row = {"Accession": genome.gs.accession}
    for source in SOURCES:
        path = genome.paths.get(source)
        row[f"{source}_input"] = str(path) if path else ""
        row[f"{source}_status"] = "read" if path else "unavailable"
    return row


def _write(rows, output, prefix):
    stem = output.stem
    suffix = stem.partition("_")[2] or stem
    pd.DataFrame(rows).to_csv(output.with_name(f"{prefix}_{suffix}.csv"), index=False)


def write_summary(loaded, output):
    rows = []
    for genome in sorted((g for g in loaded if g.gs is not None), key=lambda g: g.gs.accession):
        gs = genome.gs
        row = _inputs(genome)
        row.update(gs.summary())
        for source in SOURCES:
            matched = [c for c in gs.cds if source in c.source_evidence]
            row[f"{source}_matched_cds_n"] = len(matched) if genome.paths.get(source) else None
            if source == "phynteny":
                row["phynteny_categorized_cds_n"] = sum(bool(c.phynteny_category) for c in matched) if genome.paths.get(source) else None
                row["phynteny_confidence_present_cds_n"] = sum(c.phynteny_confidence is not None for c in matched) if genome.paths.get(source) else None
            else:
                row[f"{source}_informative_matched_cds_n"] = sum(bool(_informative(c.source_evidence[source])) for c in matched) if genome.paths.get(source) else None
                row[f"final_product_from_{source}_n"] = sum(c.reported and c.product_source == source for c in gs.cds) if genome.paths.get(source) else None
        rows.append(row)
    _write(rows, output, "Table1A")


def write_evidence(loaded, decisions, output):
    selected = ["Accession", "Holin_Present", "Tail_Fiber_RBP_Present", "Holin_Absence_Reason", "RBP_Absence_Reason"]
    # Robust to a duplicated accession in the panel (a data-curation condition,
    # e.g. two Input dirs resolving to NC_014036.1 in the pneumoniae set): the
    # per-CDS evidence map only needs one summary row per accession, so keep the
    # first and do not crash the whole Table2A/Table3 write. The duplicate stays
    # visible in Table2 itself (two rows), where it belongs.
    dec = decisions[selected]
    if dec["Accession"].duplicated().any():
        import logging
        dups = sorted(set(dec["Accession"][dec["Accession"].duplicated(keep=False)]))
        logging.getLogger(__name__).warning(
            "duplicate accession(s) in panel, kept first for evidence map: %s", dups)
        dec = dec.drop_duplicates("Accession", keep="first")
    by_accession = dec.set_index("Accession").to_dict("index")
    rows = []
    for genome in sorted((g for g in loaded if g.gs is not None), key=lambda g: g.gs.accession):
        row = _inputs(genome)
        row.update(by_accession.get(genome.gs.accession, {}))
        for ordinal, cds in enumerate(genome.gs.cds or [None], 1):
            detail = dict(row)
            detail["Union_CDS_Ordinal"] = ordinal if cds else None
            detail["Reported"] = cds.reported if cds else None
            detail["Filter_Reason"] = cds.filter_reason if cds else ""
            evidence = cds.source_evidence if cds else {}
            for source in SOURCES:
                detail[f"{source}_matched"] = source in evidence if genome.paths.get(source) else None
                field = "category" if source == "phynteny" else "product"
                detail[f"{source}_{field}"] = evidence.get(source)
            detail["phynteny_confidence"] = cds.phynteny_confidence if cds else None
            detail["final_product"] = cds.product if cds else ""
            detail["final_product_source"] = cds.product_source if cds else ""
            rows.append(detail)
    _write(rows, output, "Table2A")


# --------------------------------------------------------------------------- #
#  The per-source comparison (Table III). ONE writer, reused by S2/S4/S5.      #
# --------------------------------------------------------------------------- #

def _source_labels(genome):
    """Per-arm list of per-locus product-label lists, read from RAW sources.

    NEVER from genome.gs.cds (the merged set): that would collapse the arms.
    """
    from .sources import read_pharokka, read_phold
    gb = {}
    for f in genome.record.features:
        # NOTE the asymmetry, and it is deliberate: this loop does NOT skip
        # compound locations, while `sources.merge_sources` drops them from the
        # union (it only counts them). The GB arm therefore has a WIDER CDS
        # basis than the merged call. Measured B5 2026-11-30: 225 such CDS
        # corpus-wide, of which 2 match a tabulated module keyword set
        # (`minor tail protein`, SmegmatisPhage NC_022066.1 / NC_026584.1), so
        # `RBP_loci_GB` is 1 higher than the merge can account for in 2 of 943
        # genomes and no Yes/No cell differs. Reporting what the deposited
        # record actually says is this arm's job, so the wider basis is correct
        # here; see sources.read_deposited for the full measurement.
        if f.type == "CDS":
            # Deposited (GB) arm reads /product AND /note. Legacy submitter
            # records annotate holin/RBP in /note (e.g. the NC_0477xx Kayvirus
            # RefSeq set: /note="holin; similar to ..."), not /product. J2's
            # "annotation as deposited in GenBank" arm counted these, so product
            # alone undercounts holin 14 vs 21 and RBP 11 vs 14. Pharokka/Phold
            # carry the call in their own product field and are NOT note-scanned.
            gb.setdefault(str(f.location), []).append(
                " ".join(f.qualifiers.get("product", []) + f.qualifiers.get("note", [])))
    pk = read_pharokka(genome.paths["pharokka"]) if genome.paths.get("pharokka") else {}
    ph = read_phold(genome.paths["phold"]) if genome.paths.get("phold") else {}
    return {
        "GB": list(gb.values()),
        "Phk": [[r.get("annot")] for r in pk.values()],
        "Phd": [[r.get("product")] for r in ph.values()],
    }


def _arm_reason(status, present, union_present, module="", n_cds=None,
                n_labelled=None, naming_arms=()):
    """Reason for ONE per-arm negative. Returns a `reasons.Reason`, or None when
    the arm is positive.

    THIS RETURNS A Reason OBJECT, NOT A STRING, and that is the point.

    DEFECT FOUND BY AUDIT 2026-11-29 (B1). The first version returned the four
    codes as STRING LITERALS. Two consequences, both silent:

      1. `reasons.genuinely_absent()` REFUSES construction without a basis --
         it is the only code that may be read as biology, so it is the only one
         that may never be bare (sec.4). Returning the literal bypassed that
         guard entirely, and 3,754 cells across the 14-host run were written as
         a bare `genuinely_absent` with nothing behind them.
      2. The code itself was wrong, not merely basis-less. See below.

    WHY `genuinely_absent` IS NEVER EMITTED HERE -- do not "restore" it.

    A Table III arm is, by construction, a product-name scan of ONE annotation
    source. That cannot establish biological absence; it establishes that this
    source did not name the thing. The engine had already settled this on the
    merged side: `lysis.detect_holin_rbp_unified` reports a keyword miss over
    named CDS as `below_detection_vocabulary`, never `genuinely_absent`.

    Measured on the 14-host run: **232 genomes** carried
    `below_detection_vocabulary(N named CDS searched, none matched the profile's
    holin_keywords)` in Table2 and `genuinely_absent` in Table3 -- the same
    genome, the same module, the same keyword funnel, with the comparison
    holding MORE evidence than the merged view (three sources, not one). Two
    outputs of one pipeline contradicting each other about whether an absence is
    biology.

    The depolymerase axis made the error plainest: 2,245 of the 3,754 cells sat
    on an axis the code's own comment (`S5_rbp_extractor.py`) describes as a
    DOMAIN inside a giant carrier, keyword-invisible by construction -- the
    textbook `below_detection_vocabulary` case, labelled as checked-and-absent.

    So the three negative states a keyword comparison can honestly report are:

        no CDS in this arm            -> absent_in_annotation_source
        CDS called, no product label  -> below_detection_vocabulary
        labels scanned, no match      -> below_detection_vocabulary

    `genuinely_absent` requires evidence of a different KIND -- the 70 baumannii
    spanin absences are defensible because six-frame tBLASTn against 28
    references returned a bimodal distribution with no intermediate band
    (sec.4). A keyword arm has no such basis to offer, so it does not offer one.

    The arm-negative / union-positive distinction the old codes carried is NOT
    lost: it is already a dedicated column (`<module>_Union`), and it is named
    in the basis.
    """
    if status == "no_cds":
        return reasons.absent_in_source(
            f"this source called no CDS for the genome; nothing to scan for "
            f"{module or 'this module'}",
            module=module, arm_status=status)
    if status == "no_product_labels":
        return reasons.below_vocabulary(
            f"{n_cds} CDS called by this source, none carrying a product label",
            module=module, n_cds=n_cds)
    if present:
        return None
    named = ", ".join(naming_arms)
    if union_present:
        return reasons.below_vocabulary(
            f"{n_labelled} labelled loci scanned, no {module or 'module'} keyword "
            f"matched in this source; named by {named}",
            module=module, n_labelled=n_labelled, named_by=named)
    return reasons.below_vocabulary(
        f"{n_labelled} labelled loci scanned, no {module or 'module'} keyword "
        f"matched in GB, Phk or Phd; absence is annotation-bounded",
        module=module, n_labelled=n_labelled)


def _union_reason(present, module="", n_labelled=None):
    """Reason for a NEGATIVE or NOT-EVALUATED union cell; None when positive.

    DEFECT FOUND BY AUDIT 2026-11-29 (B9). `<module>_Union` was written as a
    bare "Yes"/"No" with no reason column of its own, so the one cell a reader
    is most likely to quote -- the pipeline's across-arm answer -- was the one
    cell that failed sec.4. Measured: 2 `Holin_Union = No` and 18
    `RBP_Union = No` in the aureus table alone.

    The per-arm reasons sit adjacent, so the information was recoverable by a
    human reading the whole row. That is not the standard: sec.4 is that a
    negative without a reason is not a result, and a reader who filters on
    `*_Union` alone gets the bare No.

    THE UNION IS NOT A FOURTH ARM, so it does not get a fourth kind of reason.
    It is the consensus of the arms that were EVALUATED, and it is reported as
    such -- the basis names which arms those were and how many labelled loci
    they carried between them, because "No across three sources" and "No across
    the one source that had labels" are different claims that used to render
    identically.

    Two states, by the same route-determines-the-code rule that governs
    `_arm_reason`:

        no arm evaluated   -> absent_in_annotation_source. Nothing was scanned,
                              so there is no negative to report. The cell
                              itself is left EMPTY rather than "No" (see
                              write_sourcewise_table): a union of zero
                              evaluated arms is not an absence, and writing
                              "No" there would be a false negative manufactured
                              by the pipeline's own missing input -- exactly the
                              failure the four codes exist to prevent.
        all evaluated arms
        negative           -> below_detection_vocabulary. A union of
                              product-name scans is still a product-name scan;
                              it cannot license biology.

    0 genomes in the 14-host run hit the first state (GB `no_cds` always
    coincides with Phk and Phd `evaluated`), so that branch is a guard, not a
    fix for an observed row. It is here because nothing made the condition
    impossible.
    """
    evaluated = [c for c, _ in ARMS if present[c] is not None]
    if any(present[c] for c in evaluated):
        return None
    if not evaluated:
        return reasons.absent_in_source(
            f"no annotation source carried a labelled CDS, so the union was "
            f"never evaluated for {module or 'this module'}",
            module=module)
    scanned = sum((n_labelled or {}).get(c) or 0 for c in evaluated)
    missing = [c for c, _ in ARMS if present[c] is None]
    note = f"; not evaluated in {', '.join(missing)}" if missing else ""
    return reasons.below_vocabulary(
        f"{scanned} labelled loci scanned across {', '.join(evaluated)}, no "
        f"{module or 'module'} keyword matched in any evaluated arm; absence is "
        f"annotation-bounded{note}",
        module=module, n_labelled=scanned, evaluated_arms=",".join(evaluated))


def write_sourcewise_table(loaded, decisions, profile, output, modules, filename):
    """Write one Table-III-style per-source comparison CSV.

    modules : list of (display_name, keyword_iterable).
              The SAME keyword funnel (lysis.any_kw) is run on each arm's labels.
    filename: output filename (written beside `output`).

    Columns per module M: M_GB/M_Phk/M_Phd (Yes/No), M_loci_GB/Phk/Phd (int),
    'M_loci (GB/Phk/Phd)' (display), M_Union (Yes/No, EMPTY when no arm was
    evaluated), M_Union_Reason, M_Reason_GB/Phk/Phd.
    Plus Status_GB/Phk/Phd, Phynteny residual diagnostics, and a final Total row.
    """
    from statistics import median
    from .lysis import any_kw
    from .sources import _clean, read_phynteny

    modules = [(name, tuple(kw or ())) for name, kw in modules]
    if decisions is not None and "Phage" in getattr(decisions, "columns", []):
        names = decisions.set_index("Accession")["Phage"].to_dict()
    else:
        from .genbank_io import resolve_organism
        from pathlib import Path
        names = {}
        for g in loaded:
            if g.gs is not None:
                dep = g.paths.get("deposited")
                try:
                    names[g.gs.accession] = resolve_organism(g.record, Path(dep)) if dep else g.gs.accession
                except Exception:
                    names[g.gs.accession] = g.gs.accession
    rows = []
    for g in sorted((x for x in loaded if x.gs is not None), key=lambda x: x.gs.accession):
        arms = _source_labels(g)
        row = {"Accession": g.gs.accession,
               "Phage": names.get(g.gs.accession, g.gs.accession),
               "Size_kb": round(g.gs.length_bp / 1000, 1)}

        # per-arm cleaned labels + status (computed once, shared by all modules)
        cleaned, status, n_cds, n_labelled = {}, {}, {}, {}
        for code, _src in ARMS:
            lab = [[_clean(v).lower() for v in locus if _clean(v)] for locus in arms[code]]
            cleaned[code] = lab
            # counts feed the reason BASIS, so a negative cell states what was
            # actually searched instead of asserting a bare code
            n_cds[code] = len(lab)
            n_labelled[code] = sum(1 for locus in lab if locus)
            status[code] = ("no_cds" if not lab
                            else "no_product_labels" if not any(lab)
                            else "evaluated")
            row[f"Status_{code}"] = status[code]

        for name, kw in modules:
            present, loci = {}, {}
            for code, _src in ARMS:
                if status[code] == "evaluated":
                    hits = sum(any(any_kw(t, kw) for t in locus) for locus in cleaned[code])
                    loci[code] = hits
                    present[code] = hits > 0
                else:
                    loci[code] = None
                    present[code] = None
            # The union is the consensus of the EVALUATED arms. An arm that was
            # never evaluated must not vote: with no evaluated arm at all the
            # old expression returned False and the cell read "No" for a genome
            # nothing had looked at (audit B9).
            evaluated = [c for c, _ in ARMS if present[c] is not None]
            union = any(present[c] for c in evaluated)
            for code, _src in ARMS:
                row[f"{name}_{code}"] = (None if present[code] is None
                                        else "Yes" if present[code] else "No")
                row[f"{name}_loci_{code}"] = loci[code]
            row[f"{name}_loci (GB/Phk/Phd)"] = " / ".join(
                "-" if loci[c] is None else str(loci[c]) for c, _ in ARMS)
            row[f"{name}_Union"] = (None if not evaluated
                                    else "Yes" if union else "No")
            ur = _union_reason(present, module=name, n_labelled=n_labelled)
            row[f"{name}_Union_Reason"] = ur.as_cell() if ur else ""
            naming = tuple(c for c, _ in ARMS if present[c])
            for code, _src in ARMS:
                r = _arm_reason(status[code], present[code], union, module=name,
                                n_cds=n_cds[code], n_labelled=n_labelled[code],
                                naming_arms=naming)
                row[f"{name}_Reason_{code}"] = r.as_cell() if r else ""

        # Phynteny residual (diagnostic, not an arm)
        ph_unknown = set()
        if g.paths.get("phold"):
            from .sources import read_phold
            ph = read_phold(g.paths["phold"])
            ph_unknown = {k for k, r in ph.items() if not _informative(r.get("product"))}
        path = g.paths.get("phynteny")
        row["Phynteny_status"] = "read" if path else "unavailable"
        py = read_phynteny(path) if path else {}
        categorized = [py[k] for k in ph_unknown & py.keys() if _clean(py[k].get("phynteny_category"))]
        scores = pd.to_numeric(pd.Series([r.get("phynteny_confidence") for r in categorized], dtype="object"),
                               errors="coerce").dropna()
        row["Phynteny_categorized_loci"] = len(categorized) if path else None
        row["Phynteny_coverage_pct"] = (100 * len(categorized) / len(ph_unknown)) if path and ph_unknown else None
        row["Phynteny_confidence_median"] = median(scores) if len(scores) else None
        rows.append(row)

    # ---- Total row: J2 denominator is the genome count (x / n) ----
    n = len(rows)
    total = {"Phage": "Total", "Accession": "", "Size_kb": ""}
    for code, _src in ARMS:
        total[f"Status_{code}"] = ""
    for name, _kw in modules:
        for code, _src in ARMS:
            yes = sum(1 for r in rows if r.get(f"{name}_{code}") == "Yes")
            total[f"{name}_{code}"] = f"{yes}/{n}"
            total[f"{name}_loci_{code}"] = sum((r.get(f"{name}_loci_{code}") or 0) for r in rows)
        total[f"{name}_loci (GB/Phk/Phd)"] = " / ".join(
            str(sum((r.get(f"{name}_loci_{c}") or 0) for r in rows)) for c, _ in ARMS)
        uyes = sum(1 for r in rows if r.get(f"{name}_Union") == "Yes")
        total[f"{name}_Union"] = f"{uyes}/{n}"
        total[f"{name}_Union_Reason"] = ""
        for code, _src in ARMS:
            total[f"{name}_Reason_{code}"] = ""
    rows.append(total)

    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(output.with_name(filename), index=False)
    return rows


def _label_from(output, prefix):
    stem = output.stem
    return stem[len(prefix):] if stem.startswith(prefix) else stem


def write_comparison(loaded, decisions, profile, output):
    """S2 wrapper: holin + RBP across GB/Phk/Phd -- the J2 Table III replica."""
    label = _label_from(output, "Table2_holin_rbp_")
    return write_sourcewise_table(
        loaded, decisions, profile, output,
        modules=[("Holin", profile.holin_keywords), ("RBP", profile.rbp_keywords)],
        filename=f"Table3_annotation_comparison_{label}.csv")
