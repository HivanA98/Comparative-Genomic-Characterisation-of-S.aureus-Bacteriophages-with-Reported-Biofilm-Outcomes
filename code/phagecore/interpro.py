"""
phagecore.interpro
=================
Reconcile S4's keyword-derived endolysin set against InterPro domain calls.

Keyword scanning has high recall but imperfect precision: broad terms like
"hydrolase" admit non-PG enzymes (dUTPase, RNase, NTPase), and proteins whose
endolysin annotation is only a note can pull in tail spikes or chaperonins.
InterPro is the authoritative arbiter. This module reads an InterPro result,
classifies each sequence's domains, and produces a confirmed-endolysin verdict.

Two input formats are auto-detected:
  1. InterProScan TSV (the reproducible EBI download) — tab-separated; column 1
     is the sequence ID (the FASTA header, accession-first), and a later column
     carries the signature/entry description.
  2. The "header = domains" summary a user may paste from the InterPro web
     entries panel (best effort; joined by accession when present, else by
     normalised organism name).

Verdicts (canonical):
  confirmed-endolysin  domains include a PG-hydrolase / CBD signature
  non-endolysin        domains match the profile denylist (dUTPase, GroEL, ...)
  no-data              InterPro returned nothing (hypothetical — needs structure)
  uncertain            domains present but neither allow- nor deny-listed
"""

from __future__ import annotations

import logging
import re
from pathlib import Path

from .unique_index import KeyCollision, put_unique, report_collisions

# This module had no logger: every prior message it needed was returned to the
# caller as data. _drop_ambiguous_org_keys() must SAY something when it removes
# a key, because a silently dropped key is the same defect class as the silently
# resolved one it replaces.
log = logging.getLogger(__name__)

# PG-hydrolase / endolysin domain signatures (allowlist).
_PG_DOMAIN_TERMS = (
    "chap", "amidase", "muramoyl", "sh3", "glucosaminidase", "muramidase",
    "lysozyme", "peptidoglycan binding", "pgbd", "glycosyl hydrolase family 73",
    "mannosyl-glycoprotein", "phage tail lysozyme", "nlpc", "p60",
    "transglycosylase", "peptidase_m15", "cwlq", "lytic transglycosylase",
)

# Non-endolysin domain signatures (denylist) — mirror of the profile denylist
# but expressed as InterPro entry-name fragments.
_NON_ENDO_DOMAIN_TERMS = (
    "dutpase", "nucleotidohydrolase", "pyrophosphat", "chaperonin", "groel",
    "tcp-1", "cpn60", "ribonuclease", "hydroxyacylglutathione", "p-loop",
    "nucleoside triphosphate hydrolase", "tail spike", "tailspike",
    "helicase", "primase", "polymerase", "terminase", "dut-like",
)


def classify_domains(domain_str: str) -> str:
    """Return a verdict for one sequence's InterPro domain string."""
    d = (domain_str or "").lower().strip()
    if not d or "no data available" in d or d in ("-", "none"):
        return "no-data"
    if any(t in d for t in _NON_ENDO_DOMAIN_TERMS):
        return "non-endolysin"
    if any(t in d for t in _PG_DOMAIN_TERMS):
        return "confirmed-endolysin"
    return "uncertain"


def _drop_ambiguous_org_keys(out: dict, claims: dict) -> None:
    """
    Remove any organism-name key that more than one distinct result claims.

    WHY (measured 2026-12-01, latent not live)
        reconcile() falls back to _norm_org(organism) when accession and md5
        both miss. That key is NOT unique. Across the 943-genome panel, 27
        normalised organism keys are claimed by more than one accession,
        covering 74 genomes: `salmonellaphageseszw` by 11, `vibriophageicp1`
        by 9, `escherichiaphaget7` by 4 -- and that last one includes
        NC_001604.1, the T7 calibration anchor, the single genome where a wrong
        attribution would do the most damage.

        With `setdefault` the FIRST record silently won and served all of them.
        One record standing in for 11 genomes is a cross-genome attribution
        error, which is worse than the false absence this file spent the day
        fixing: a false absence understates, a wrong record misstates.

        Measured as NOT live on any run of record: on TSV input the stored key
        is _norm_org(whole FASTA header), a long blob that a bare organism name
        never equals, so the fallback fired for 0 of 920 selected endolysin rows
        (623 matched by accession, 297 by neither -- and those 297 are what the
        md5 join now reaches). It is reachable only through the legacy pasted
        "header = domains" format, where the key really is a phage name.

        So this is preventive, and it can only ever REMOVE a wrong match: an
        ambiguous key becomes an absence, which the md5 join already covers.
        A key that cannot identify one genome is not a key.
    """
    ambiguous = sorted(k for k, v in claims.items() if len(v) > 1)
    for k in ambiguous:
        out.pop(k, None)
    if ambiguous:
        log.warning(
            "%d organism-name key(s) in this InterPro result are claimed by "
            "more than one distinct protein and have been DROPPED rather than "
            "resolved first-wins: %s. Matching falls back to accession and "
            "sequence md5, which are unique. An organism name is not.",
            len(ambiguous), ", ".join(ambiguous[:6])
            + (" ..." if len(ambiguous) > 6 else ""))


def _report_ambiguous_accession_keys(claims: dict, *, site: str,
                                     strict: bool = False) -> None:
    """
    _ACCESSION_AMBIGUITY_NOTE  (measured 2026-12-07, LIVE on every run)

    This key is NOT one-record-per-accession, and that is why `put_unique` is
    deliberately not applied to it.

    `_extract_accession` pulls the GENOME accession out of a protein FASTA
    header, and one genome legitimately contributes several candidate proteins
    to an InterPro submission. Measured across the 43 real result directories at
    the real call scope (one directory per call):

        430  accession keys claimed by more than one distinct protein
        424  of those where the stored records genuinely DIFFER
          0  md5 keys claimed by more than one protein -- the md5 IS unique

    So `out[acc] = rec` attaches an arbitrary one of several different domain
    sets to the genome, 424 times per run, and `reconcile()` tries accession
    BEFORE md5 -- so a representative whose own sequence md5 would answer
    correctly is overruled by another protein of the same genome.

    WHY NOTHING IS RESOLVED HERE. Both available fixes move locked numbers, so
    neither is a parser's decision to make:

      drop the ambiguous key, as _drop_ambiguous_org_keys() does for organism
        names -> 2,652 real audit rows sit on an ambiguous accession; 1,731
        would be correctly re-matched by md5 and 921 would lose their verdict
        to `not-in-interpro` across 13 arms. Honest, and arguably right by this
        module's own hierarchy (a false absence understates, a wrong record
        misstates), but it restates 921 rows.

      keep the FIRST instead of the last -> 416 keys change value and 171
        change VERDICT. Cheaper, and still an arbitrary pick.

    So the behaviour is UNCHANGED and the ambiguity is reported instead. That
    is the whole point: a one-to-many relation hidden behind an arbitrary pick
    is a structural question, and this function is where it stops being silent.
    """
    ambiguous = {k: v for k, v in claims.items()
                 if len(v) > 1 and len({(r["domains"], r["verdict"]) for r in v}) > 1}
    if not ambiguous:
        return
    worst = sorted(ambiguous.items(), key=lambda kv: -len(kv[1]))[:5]
    msg = (f"{site}: {len(ambiguous)} accession key(s) are claimed by more than "
           f"one protein with DIFFERENT domains. The accession key cannot "
           f"identify one record here (one genome contributes several candidate "
           f"proteins), so the stored record is an ARBITRARY pick and "
           f"reconcile() consults it BEFORE the unique sequence md5. Behaviour "
           f"is unchanged on purpose -- see _ACCESSION_AMBIGUITY_NOTE for the "
           f"two measured alternatives and what each would move. Worst: "
           + ", ".join(f"{k} x{len(v)}" for k, v in worst))
    if strict:
        raise KeyCollision(msg)
    log.warning("%s", msg)


def _norm_org(name: str) -> str:
    """Normalise an organism / phage name to a join key."""
    n = name.lower()
    n = re.sub(r"staphylococcus[_ ]phage[_ ]", "", n)
    n = re.sub(r"[^a-z0-9]", "", n)
    return n


_ACC_RE = re.compile(r"\b([A-Z]{1,2}_?\d{5,8}\.\d+|[A-Z]{2}\d{6}\.\d+)\b")


def _extract_accession(text: str) -> str:
    m = _ACC_RE.search(text)
    return m.group(1) if m else ""


def parse_interpro(path: Path, strict: bool = False) -> dict:
    """
    Parse an InterPro result file into {key: {"domains", "verdict", "raw"}}.

    Keys are accession (preferred) and normalised organism (fallback); both are
    registered when available so reconciliation can match on either.

    `path` may be a single file, a DIRECTORY (every *.tsv/*.txt inside is merged),
    or a comma-separated list of files — InterPro splits a submission of >100
    sequences into several result batches, and all of them must be reconciled in
    one pass. Matches the behaviour of the S5 reconciler.
    """
    if isinstance(path, Path) and path.is_dir():
        files = sorted(f for f in path.iterdir()
                       if f.suffix.lower() in (".tsv", ".txt"))
        if not files:
            raise FileNotFoundError(f"no *.tsv / *.txt inside {path}")
    elif "," in str(path):
        files = [Path(p.strip()) for p in str(path).split(",") if p.strip()]
    else:
        files = [Path(path)]

    text = "\n".join(f.read_text(encoding="utf-8", errors="ignore") for f in files)
    lines = [l.rstrip("\n") for l in text.splitlines() if l.strip()]
    out: dict = {}

    # Detect TSV (InterProScan standard) vs the pasted "header = domains" format.
    is_tsv = any("\t" in l and " = " not in l for l in lines[:5])

    if is_tsv:
        # InterProScan TSV: col0 = seq id, col1 = sequence md5; collect
        # signature/entry descriptions.
        agg: dict = {}
        md5_of: dict = {}
        org_claims: dict = {}   # see _drop_ambiguous_org_keys()
        acc_claims: dict = {}   # see _ACCESSION_AMBIGUITY_NOTE
        md5_coll: list = []
        for l in lines:
            cols = l.split("\t")
            if len(cols) < 6:
                continue
            seqid = cols[0]
            _m = cols[1].strip().lower() if len(cols) > 1 else ""
            if len(_m) == 32 and all(ch in "0123456789abcdef" for ch in _m):
                md5_of.setdefault(seqid, set()).add(_m)
            # entry description is typically the last informative column;
            # gather columns 5 and 12 (signature desc / InterPro entry name).
            desc_bits = [c for i, c in enumerate(cols)
                         if i in (5, 11, 12) and c and c != "-"]
            agg.setdefault(seqid, []).extend(desc_bits)
        for seqid, bits in agg.items():
            domains = ", ".join(dict.fromkeys(bits))   # dedup, keep order
            rec = {"domains": domains, "verdict": classify_domains(domains),
                   "raw": seqid}
            acc = _extract_accession(seqid)
            if acc:
                # NOT put_unique -- see _ACCESSION_AMBIGUITY_NOTE. This key is
                # genuinely one-to-many and the resolution is left unchanged;
                # the ambiguity is reported below instead.
                acc_claims.setdefault(acc, []).append(rec)
                out[acc] = rec
                out[acc.split(".")[0]] = rec
            for m in md5_of.get(seqid, ()):            # see _MD5_NOTE
                # The md5 IS unique: 0 collisions over all 43 real result
                # directories at this call scope. So the invariant holds and a
                # future collision is a real conflict about one sequence.
                put_unique(out, m, rec, site=str(path), keyname="sequence md5",
                           strict=strict, logger=log, collisions=md5_coll)
                put_unique(out, m[:12], rec, site=str(path),
                           keyname="sequence md5 (12)", strict=strict,
                           logger=log, collisions=md5_coll)
            _ok = _norm_org(seqid)
            org_claims.setdefault(_ok, set()).add(domains)
            out.setdefault(_ok, rec)
        _drop_ambiguous_org_keys(out, org_claims)
        report_collisions(md5_coll, site=str(path), keyname="sequence md5",
                          logger=log)
        _report_ambiguous_accession_keys(acc_claims, site=str(path), strict=strict)
        return out

    # Pasted "header = domains" format.
    org_claims = {}             # see _drop_ambiguous_org_keys()
    acc_claims = {}             # see _ACCESSION_AMBIGUITY_NOTE
    for l in lines:
        if " = " not in l or l.startswith("Ada "):
            continue
        head, _, domains = l.partition(" = ")
        verdict = classify_domains(domains)
        rec = {"domains": domains.strip(), "verdict": verdict, "raw": head.strip()}
        acc = _extract_accession(head)
        if acc:
            acc_claims.setdefault(acc, []).append(rec)   # see the note above
            out[acc] = rec
            out[acc.split(".")[0]] = rec
        m = re.search(r"phage[_ ](.+?)\|status=", head)
        if m:
            _ok = _norm_org("phage_" + m.group(1))
            org_claims.setdefault(_ok, set()).add(rec["domains"])
            out.setdefault(_ok, rec)
    _drop_ambiguous_org_keys(out, org_claims)
    _report_ambiguous_accession_keys(acc_claims, site=str(path), strict=strict)
    return out


def reconcile(selected: list[dict], interpro_map: dict) -> tuple[list[dict], dict]:
    """
    Attach an InterPro verdict + domains to each selected representative.

    `selected` is a list of dicts with at least 'accession' and 'organism'; a
    'sequence' is used when present. Returns (annotated_selected, summary).
    Matching tries accession (full then base), then the protein's sequence md5,
    then normalised organism. Unmatched reps get verdict 'not-in-interpro'.

    _MD5_NOTE — the md5 step is not a convenience, it closes a false absence.
    The submission FASTA is deduplicated by sequence, so an identical protein is
    submitted once under one accession; looking the result up by accession alone
    left every other copy with no domains, which classify_domains() then read as
    'no-data'. Measured 2026-12-01 across the 28 shipped audit files: 671 of
    3,071 `no_domain`/`no-data` rows had the same Sequence_MD5 as a row that DID
    carry a verdict. A verdict belongs to the sequence, not to whichever
    accession was submitted. Column 1 of the InterProScan TSV is that md5, so no
    new submission is needed — only the join.
    """
    import hashlib as _hl
    summary = {"confirmed-endolysin": 0, "non-endolysin": 0, "no-data": 0,
               "uncertain": 0, "not-in-interpro": 0}
    annotated = []
    for p in selected:
        acc = p.get("accession", "")
        seq = p.get("sequence", "") or ""
        md5 = _hl.md5(seq.encode()).hexdigest() if seq else ""
        rec = (interpro_map.get(acc)
               or interpro_map.get(acc.split(".")[0])
               or (interpro_map.get(md5) if md5 else None)
               or (interpro_map.get(md5[:12]) if md5 else None)
               or interpro_map.get(_norm_org(p.get("organism", ""))))
        if rec is None:
            verdict, domains = "not-in-interpro", ""
        else:
            verdict, domains = rec["verdict"], rec["domains"]
        q = dict(p)
        q["interpro_verdict"] = verdict
        q["interpro_domains"] = domains
        annotated.append(q)
        summary[verdict] = summary.get(verdict, 0) + 1
    return annotated, summary
