#!/usr/bin/env python3
"""
S4_endolysin_extractor.py  (v2, phagecore engine)
================================================
TABLE 2 (lysis enzymes) — endolysin classifier + extractor for InterPro.

Thin entry point over `phagecore`. Improvements versus v1:
  * canonical lowercase classification vocabulary (no more VAPH/vaph split);
  * PROTEIN-LEVEL deduplication for the InterPro FASTA: identical endolysins are
    collapsed to one representative sequence (the 105-set's 92 sequences are only
    59 unique), with a unique-only FASTA produced alongside the per-genome FASTA —
    so InterPro processes the unique set, while prevalence is still per genome;
  * curation registry + length priors come from the profile (Phase-2 ready);
  * audit CSV gains a `shared_by` column listing genomes that carry an identical
    endolysin (the conservation signal made explicit);
  * --profile / --jobs / --recursive / --manifest as in S1/S2.

Outputs
-------
  --output FASTA          : one representative per genome (per-genome view)
  --output-unique FASTA   : deduplicated unique sequences (submit THIS to InterPro)
  --csv audit CSV         : one row per candidate CDS, fully auditable

Usage:
  python S4_endolysin_extractor.py -i GenBank -o results\\endolysin_candidates.faa ^
      --output-unique results\\endolysin_unique.faa --csv results\\endolysin_audit.csv
  # add --run-tblastn (with BLAST+ on PATH) to recover keyword-missed endolysins
"""

from __future__ import annotations

import argparse
import types
import csv
import logging
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from Bio import SeqIO

from phagecore import __version__
from phagecore.genbank_io import (discover_genbank_files, census_features,
                                   FileOutcome, write_manifest)
from phagecore.lysis import (collect_candidates, select_for_genome, rank_score,
                             find_tblastn, assert_modules_available, Candidate)
from phagecore.interpro import parse_interpro, reconcile
from phagecore.profiles import load_profile
from phagecore.triage import run_triage
from phagecore.genbank_io import resolve_organism

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s  [%(levelname)-8s]  %(message)s",
                    datefmt="%Y-%m-%d %H:%M:%S")
log = logging.getLogger("S4")

INTERPRO_MAX = 100


def build_reference(input_dir: Path, override: Path | None, profile,
                    recursive: bool) -> Path | None:
    """Resolve the tBLASTn LysK reference FASTA from --reference or the profile."""
    if override is not None and override.is_file():
        log.info("  tBLASTn reference: %s (user-provided)", override)
        return override
    ref_acc = profile.reference_accession
    if not ref_acc:
        return None
    for gb in discover_genbank_files(input_dir, recursive=recursive):
        if ref_acc not in gb.stem:
            continue
        try:
            record = next(SeqIO.parse(str(gb), "genbank"), None)
        except Exception:                                 # noqa: BLE001
            continue
        if record is None:
            continue
        cands = [c for c in collect_candidates(record, profile)
                 if c.classification == "free-endolysin"] or \
                collect_candidates(record, profile)
        if not cands:
            return None
        ref = max(cands, key=lambda c: rank_score(c, profile))
        tmp = Path(tempfile.gettempdir()) / "phagecore_lysK_reference.faa"
        tmp.write_text(f">LysK_reference|{ref.accession}\n{ref.sequence}\n",
                       encoding="utf-8")
        log.info("  tBLASTn reference: auto-extracted %s (%d aa) from %s",
                 ref_acc, ref.length, gb.name)
        return tmp
    log.info("  tBLASTn reference: not found (no %s in input, no --reference).",
             ref_acc)
    return None


def process_one(path_str: str, profile_spec: str, reference_str: str | None,
                run_tblastn_flag: bool, identity_threshold: float) -> dict:
    """Worker: collect candidates + select representative for one genome."""
    profile = load_profile(profile_spec)
    reference = Path(reference_str) if reference_str else None
    path = Path(path_str)
    try:
        record = next(SeqIO.parse(str(path), "genbank"), None)
        if record is None:
            return {"_status": "empty", "_file": path_str}
        census = census_features(record)
        cands = collect_candidates(record, profile)
        pick, msgs = select_for_genome(cands, record, profile, reference,
                                       run_tblastn_flag, identity_threshold)
        # serialise candidates (small: protein sequences only)
        cser = [dict(protein_id=c.protein_id, accession=c.accession,
                     organism=c.organism, product=c.product, length=c.length,
                     inferred_domain=c.inferred_domain,
                     classification=c.classification,
                     selected=c.selected, tblastn_identity=c.tblastn_identity,
                     tblastn_note=c.tblastn_note, runtime_flag=c.runtime_flag,
                     evidence=c.evidence, sequence=c.sequence) for c in cands]
        pser = None
        if pick is not None:
            pser = dict(protein_id=pick.protein_id, accession=pick.accession,
                        organism=pick.organism, product=pick.product,
                        classification=pick.classification,
                        sequence=pick.sequence, fasta_header=pick.fasta_header,
                        length=pick.length)
        return {"_status": "ok", "_file": path_str, "accession": record.id,
                "organism": resolve_organism(record, locals().get("path") or locals().get("gb")),
                "seq_len": len(record.seq), "n_cds": census.get("CDS", 0),
                "candidates": cser, "pick": pser, "msgs": msgs}
    except Exception as exc:                              # noqa: BLE001
        return {"_status": "parse_error", "_file": path_str, "_msg": str(exc)}


def run_four_source(args) -> None:
    """v3.5 four-source path for S4 — and the stage where the spanin and lysinB
    modules finally execute.

    Both modules were implemented in v3.6/v3.7 and could not be driven, because
    the lysis registry contract passes a SeqRecord and neither module can work
    from one: the spanin primary route is Phold's product call (absent from the
    deposited record entirely) and the lysinB route-1 is the deposited /product
    and /note text (absent from a tool TSV). S4 is the first stage that holds the
    unified CDS set, so it is the correct caller for both.
    """
    from phagecore import pipeline as pcpipeline
    from phagecore import spanin as pcspanin
    from phagecore import lysinb as pclysinb
    from phagecore.lysis import collect_candidates_unified

    profile = load_profile(args.profile)
    assert_modules_available(profile)

    loaded = list(pcpipeline.load_host(
        args.sources, args.deposited, profile,
        strict=not args.allow_missing_sources,
        enforce_declaration=args.enforce_declaration))
    stats = pcpipeline.summarise_load(loaded)
    log.info("four-source load: %d/%d genomes parsed, %d scope-excluded",
             stats["genomes_parsed"], stats["genomes_in"], stats["scope_excluded"])
    ok = [g for g in loaded if g.gs is not None]
    if not ok:
        log.error("No records extracted."); sys.exit(1)

    reference = None
    ref_str = None

    outcomes, all_candidates, selected, no_pick = [], [], [], []
    spanin_rows, lysinb_rows = [], []

    active = set(getattr(profile, "active_lysis_modules", []) or [])
    prof_spanin = getattr(profile, "spanin", {}) or {}
    prof_lysinb = getattr(profile, "lysinB", {}) or {}

    for g in ok:
        gs = g.gs
        cands = collect_candidates_unified(gs, profile)
        pick, msgs = select_for_genome(cands, g.record, profile, reference,
                                       False, args.identity_threshold)
        for m in msgs:
            log.info("  %s", m)
        outcomes.append(g.outcome)
        for c in cands:
            all_candidates.append(dict(
                protein_id=c.protein_id, accession=c.accession,
                organism=c.organism, product=c.product, length=c.length,
                inferred_domain=c.inferred_domain,
                classification=c.classification, selected=c.selected,
                tblastn_identity=c.tblastn_identity, tblastn_note=c.tblastn_note,
                runtime_flag=c.runtime_flag, evidence=c.evidence,
                sequence=c.sequence))
        if pick is not None:
            selected.append(dict(protein_id=pick.protein_id,
                                 accession=pick.accession, organism=pick.organism,
                                 product=pick.product,
                                 classification=pick.classification,
                                 sequence=pick.sequence,
                                 fasta_header=pick.fasta_header,
                                 length=pick.length))
        else:
            no_pick.append(gs.accession)

        # ---- SPANIN (v3.6) -------------------------------------------------
        if "spanin" in active or prof_spanin:
            tb = None
            if args.spanin_tblastn:
                cand = Path(args.spanin_tblastn) / f"{gs.accession_base}_spanin_tblastn.tsv"
                tb = cand if cand.exists() else None
            try:
                sp = pcspanin.call_spanin(gs.reported_cds, gs.length_bp,
                                          prof_spanin, tblastn_path=tb,
                                          scope=gs.scope)
            except ValueError as exc:
                # HARD GATE: tBLASTn homology evidence on a host that must have
                # none. This is the PV685965 signal and it stops the run.
                log.error("SPANIN CONTROL BREACH on %s: %s", gs.accession, exc)
                raise
            if sp.get("control_breach"):
                # Product-name-only call on a spanin-negative host. Loud, recorded
                # in the output, but not fatal — see phagecore/spanin.py for why
                # the two evidence classes are treated differently.
                log.warning("SPANIN CONTROL FLAG on %s: %s", gs.accession,
                            sp["reason"].as_cell())
            best = sp.get("hits") or {}
            spanin_rows.append({
                "Accession": gs.accession, "Phage": gs.organism,
                "Spanin_Architecture": sp.get("architecture", ""),
                "Spanin_Verdict": sp.get("verdict") or "",
                "Spanin_Absence_Reason": sp["reason"].as_cell() if sp.get("reason") else "",
                "i_spanin": f"{best['i-spanin'].lo}-{best['i-spanin'].hi}" if "i-spanin" in best else "",
                "o_spanin": f"{best['o-spanin'].lo}-{best['o-spanin'].hi}" if "o-spanin" in best else "",
                "u_spanin": f"{best['u-spanin'].lo}-{best['u-spanin'].hi}" if "u-spanin" in best else "",
                "Basis": sp.get("basis", ""),
                "Control_Breach": "YES" if sp.get("control_breach") else "",
            })

        # ---- LYSINB (v3.7) -------------------------------------------------
        if "lysinB" in active or prof_lysinb:
            shim = []
            for c in gs.reported_cds:
                o = types.SimpleNamespace(
                    cds_id=c.cds_id or c.protein_id, protein_id=c.protein_id,
                    lo=c.lo, hi=c.hi, strand=c.strand, length_aa=c.length_aa,
                    product=c.product,
                    deposited_text=(c.product if c.product_source.startswith("deposited") else ""))
                shim.append(o)
            lb = pclysinb.disambiguate(shim, prof_lysinb)
            for call in lb["calls"]:
                lysinb_rows.append({
                    "Accession": gs.accession, "Phage": gs.organism,
                    "Role": call.role, "CDS_ID": call.cds_id,
                    "Protein_ID": call.protein_id, "Length_aa": call.length_aa,
                    "Locus": f"{call.lo}-{call.hi}", "Evidence": call.evidence,
                    "Source": call.source, "Product": call.product,
                })
            if lb.get("reason") is not None:
                lysinb_rows.append({
                    "Accession": gs.accession, "Phage": gs.organism,
                    "Role": "", "CDS_ID": "", "Protein_ID": "", "Length_aa": "",
                    "Locus": "", "Evidence": lb["reason"].as_cell(),
                    "Source": "", "Product": "",
                })

    # Lysis-axis triage over the SAME records the stage just analysed. The legacy
    # path walks a directory; four-source has no directory, so the flag used to be
    # accepted and silently produce nothing.
    if getattr(args, "pharokka_triage", None):
        from phagecore.triage import run_triage_records
        run_triage_records([(g.paths.get("deposited"), g.record) for g in ok],
                           profile, args.pharokka_triage)

    # --- per-source comparison (Table III shape) for product-name modules ---
    # Only the SPANIN keyword (secondary) route is a product-name match. The
    # PRIMARY spanin route is Phold structural; endolysin selection and LysinB
    # gene-order disambiguation are NOT product-name keyword calls (endolysin is
    # invariant across sources per J2), so they are deliberately NOT tabulated
    # here. Emitted only for hosts whose profile activates spanin with keywords.
    try:
        from phagecore.source_audit import write_sourcewise_table
        sp_kw = prof_spanin.get("keywords") if isinstance(prof_spanin, dict) else None
        if ("spanin" in active) and sp_kw:
            anchor = args.csv or args.output
            label = Path(anchor).stem
            for pre in ("endolysin_audit_", "endolysin_unique_", "endolysin_candidates_"):
                if label.startswith(pre):
                    label = label[len(pre):]
                    break
            write_sourcewise_table(loaded, None, profile, Path(anchor),
                                   modules=[("Spanin_kw", sp_kw)],
                                   filename=f"Table3_source_spanin_{label}.csv")
            log.info("per-source spanin(keyword) comparison written for %d genomes", len(ok))
    except Exception as e:
        log.warning("per-source spanin comparison skipped: %s", e)

    _finish_s4(args, profile, outcomes, all_candidates, selected, no_pick,
               spanin_rows, lysinb_rows)


def run(args) -> None:
    profile = load_profile(args.profile)
    assert_modules_available(profile)
    files = discover_genbank_files(args.input_dir, recursive=args.recursive)
    if not files:
        log.error("No GenBank files in '%s'.", args.input_dir)
        sys.exit(1)
    log.info("Found %d GenBank file(s); profile='%s'", len(files), profile.name)

    reference = None
    if args.run_tblastn:
        reference = build_reference(args.input_dir, args.reference, profile,
                                    args.recursive)
        if find_tblastn() is None:
            log.warning("  --run-tblastn set but BLAST+ (tblastn) not on PATH; "
                        "commands will be printed instead of executed.")
    ref_str = str(reference) if reference else None

    if args.jobs and args.jobs > 1:
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            raw = list(ex.map(process_one, [str(f) for f in files],
                              [args.profile] * len(files),
                              [ref_str] * len(files),
                              [args.run_tblastn] * len(files),
                              [args.identity_threshold] * len(files),
                              chunksize=8))
    else:
        raw = []
        for i, f in enumerate(files, 1):
            if i % 200 == 0:
                log.info("  ...processed %d/%d", i, len(files))
            raw.append(process_one(str(f), args.profile, ref_str,
                                   args.run_tblastn, args.identity_threshold))

    outcomes, all_candidates, selected, no_pick = [], [], [], []
    for d in raw:
        if d.get("_status") != "ok":
            outcomes.append(FileOutcome(d.get("_file", "?"),
                                        d.get("_status", "parse_error"),
                                        message=d.get("_msg", "")))
            continue
        outcomes.append(FileOutcome(d["_file"], "ok", d["accession"],
                                    d["organism"], d["seq_len"], d["n_cds"]))
        for m in d["msgs"]:
            log.info("  %s", m)
        all_candidates.extend(d["candidates"])
        if d["pick"] is not None:
            selected.append(d["pick"])
        else:
            no_pick.append(d["accession"])

    # --- QUARANTINE: internal stop codons never reach a submission file --------
    # A `*` inside a DERIVED protein means the ORF call ran through a stop codon.
    # InterProScan and ColabFold both reject `*` as a residue, and deleting it
    # would splice two frames into a protein that never existed -- any domain
    # found at that junction is an artefact.
    #
    # The candidate stays in the AUDIT with its reason. Only the submission FASTA
    # loses it, so a format failure can never masquerade as a biological
    # negative: a sequence absent from the InterPro TSV is read downstream as
    # "no domain found", which is a biological claim.
    quarantined = [p for p in selected if "*" in p.get("sequence", "")]
    if quarantined:
        selected = [p for p in selected if "*" not in p.get("sequence", "")]
        log.warning("QUARANTINED %d candidate(s) with an internal stop codon "
                    "from the submission FASTA:", len(quarantined))
        for p in quarantined[:10]:
            log.warning("    %s %s  %d stop(s)", p["accession"], p["protein_id"],
                        p["sequence"].count("*"))
        if len(quarantined) > 10:
            log.warning("    ... and %d more", len(quarantined) - 10)
        log.warning("  They remain in the audit CSV. Re-annotate these genomes "
                    "with Pharokka; see pharokka_triage output.")

    # --- protein-level dedup (the 92 -> 59 fix) ---
    by_seq: dict[str, list[dict]] = defaultdict(list)
    for p in selected:
        by_seq[p["sequence"]].append(p)
    # representative per unique sequence = lexicographically first accession (stable)
    unique_reps = {}
    shared_by = {}
    for seq, members in by_seq.items():
        members_sorted = sorted(members, key=lambda x: x["accession"])
        rep = members_sorted[0]
        unique_reps[seq] = rep
        shared_by[seq] = [m["accession"] for m in members_sorted]

    # --- optional InterPro reconciliation (authoritative precision filter) ---
    # interpro_by_seq: see the _by_seq note on the other reconcile site. A
    # verdict is a property of the protein sequence; keying it only by the
    # representative's accession left the other members of each dedup group
    # with an empty domain string that reads as a genuine negative.
    interpro_by_acc: dict = {}
    interpro_by_seq: dict = {}
    interpro_summary: dict = {}
    if args.interpro:
        ipath = Path(args.interpro)
        if not ipath.exists():
            log.error("--interpro file not found: %s", ipath)
            sys.exit(1)
        imap = parse_interpro(ipath)
        annotated, interpro_summary = reconcile(list(unique_reps.values()), imap)
        for a in annotated:
            interpro_by_acc[a["accession"]] = (a["interpro_verdict"],
                                               a["interpro_domains"])
            if a.get("sequence"):
                interpro_by_seq[a["sequence"]] = (a["interpro_verdict"],
                                                  a["interpro_domains"])
        log.info("InterPro reconciliation: %s",
                 ", ".join(f"{k}={v}" for k, v in interpro_summary.items()))

    # --- per-genome FASTA (all selected, one per genome) ---
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as fh:
        for p in sorted(selected, key=lambda x: x["accession"]):
            fh.write(f">{p['fasta_header']}\n{p['sequence']}\n")
    log.info("Per-genome FASTA written: '%s' (%d sequences)",
             args.output, len(selected))

    # --- unique FASTA (submit to InterPro) ---
    if args.output_unique:
        args.output_unique.parent.mkdir(parents=True, exist_ok=True)
        ordered_uni = sorted(unique_reps.items(), key=lambda kv: kv[1]["accession"])
        with open(args.output_unique, "w", encoding="utf-8") as fh:
            for seq, rep in ordered_uni:
                n = len(shared_by[seq])
                fh.write(f">{rep['fasta_header']}|shared_by={n}\n{seq}\n")
        nuni = len(unique_reps)
        log.info("Unique FASTA written:     '%s' (%d unique of %d)",
                 args.output_unique, nuni, len(selected))
        if nuni <= INTERPRO_MAX:
            log.info("  OK %d <= %d: paste the unique file into InterPro at once.",
                     nuni, INTERPRO_MAX)
        else:
            # auto-chunk into <=100-seq files (InterPro limit), like S5 rbp_submit
            n_chunks = (nuni + INTERPRO_MAX - 1) // INTERPRO_MAX
            stem = args.output_unique.with_suffix("")
            suf  = args.output_unique.suffix or ".faa"
            for i in range(n_chunks):
                chunk = ordered_uni[i * INTERPRO_MAX:(i + 1) * INTERPRO_MAX]
                part  = Path(f"{stem}_{i + 1}{suf}")
                with open(part, "w", encoding="utf-8") as fh:
                    for seq, rep in chunk:
                        n = len(shared_by[seq])
                        fh.write(f">{rep['fasta_header']}|shared_by={n}\n{seq}\n")
                log.info("  InterPro chunk %d/%d: '%s' (%d seqs)",
                         i + 1, n_chunks, part.name, len(chunk))
            log.warning("  %d > %d: split into %d files of <=%d. Submit each, "
                        "concatenate the TSVs, then run --interpro on the merged TSV.",
                        nuni, INTERPRO_MAX, n_chunks, INTERPRO_MAX)

        # confirmed-only FASTA (InterPro-verified PG hydrolases)
        if args.interpro:
            confirmed_path = args.output_unique.with_name(
                args.output_unique.stem + "_confirmed" + args.output_unique.suffix)
            n_conf = 0
            with open(confirmed_path, "w", encoding="utf-8") as fh:
                for seq, rep in sorted(unique_reps.items(),
                                       key=lambda kv: kv[1]["accession"]):
                    verdict = interpro_by_acc.get(rep["accession"],
                                                  ("not-in-interpro", ""))[0]
                    if verdict == "confirmed-endolysin":
                        fh.write(f">{rep['fasta_header']}|shared_by="
                                 f"{len(shared_by[seq])}\n{seq}\n")
                        n_conf += 1
            log.info("Confirmed FASTA written:  '%s' (%d InterPro-verified "
                     "endolysins)", confirmed_path, n_conf)

    # --- audit CSV ---
    if args.csv:
        seq_to_shared = {s: v for s, v in shared_by.items()}
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        cols = ["Phage", "Accession", "Protein_ID", "Product", "Length_aa",
                "Inferred_Domain", "InterPro_Domain", "InterPro_Verdict",
                "Classification", "Selected", "tBLASTn_Identity_pct",
                "tBLASTn_Note", "Runtime_Flag", "shared_by", "Evidence"]
        with open(args.csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(cols)
            for c in sorted(all_candidates,
                            key=lambda x: (x["accession"], not x["selected"])):
                shared = ""
                if c["selected"] and c["sequence"] in seq_to_shared:
                    others = [a for a in seq_to_shared[c["sequence"]]
                              if a != c["accession"]]
                    shared = ";".join(others)
                ip_dom, ip_verd = "", ""
                if c["selected"]:
                    ip_verd, ip_dom = interpro_by_seq.get(
                        c["sequence"],
                        interpro_by_acc.get(c["accession"], ("", "")))
                w.writerow([
                    c["organism"], c["accession"], c["protein_id"], c["product"],
                    c["length"], c["inferred_domain"], ip_dom, ip_verd,
                    c["classification"], "Yes" if c["selected"] else "No",
                    "" if c["tblastn_identity"] is None
                    else f"{c['tblastn_identity']:.1f}",
                    c["tblastn_note"], c["runtime_flag"], shared, c["evidence"],
                ])
        log.info("Audit CSV written:        '%s' (%d candidate rows)",
                 args.csv, len(all_candidates))

    if getattr(args, "pharokka_triage", None):
        run_triage(args.input_dir, profile, args.pharokka_triage)

    if args.manifest:
        write_manifest(args.manifest, outcomes, profile.name,
                       f"S4_endolysin_extractor.py v{__version__}",
                       extra={"selected": len(selected),
                              "unique_sequences": len(unique_reps),
                              "genomes_without_endolysin": len(no_pick)})

    # --- summary ---
    sep = "=" * 90
    print(f"\n{sep}\nTABLE 2 - ENDOLYSIN EXTRACTION (representative per genome)\n{sep}")
    print(f"  Selected (per genome)   : {len(selected)}")
    print(f"  Unique sequences        : {len(unique_reps)}   <-- submit to InterPro")
    print(f"  Redundant (conserved)   : {len(selected) - len(unique_reps)}")
    print(f"  Genomes without endolysin: {len(no_pick)}")
    if no_pick:
        for a in no_pick:
            print(f"    * {a}  (curation/tBLASTn case or genuinely unannotated)")
    if interpro_summary:
        print(sep)
        print("  InterPro reconciliation (precision filter):")
        for k in ("confirmed-endolysin", "non-endolysin", "no-data",
                  "uncertain", "not-in-interpro"):
            if interpro_summary.get(k):
                print(f"    {k:20s}: {interpro_summary[k]}")
        print(f"  -> Final endolysin set = {interpro_summary.get('confirmed-endolysin', 0)} "
              f"InterPro-confirmed (see *_confirmed.faa)")
    print(sep)


def _sidecar_path(csv_path, kind: str):
    """
    The sibling audit path for `kind` ("spanin_audit" / "lysinB_audit").

    Both sidecars used to be derived as
        args.csv.stem.replace("endolysin_audit", kind)
    which silently returns the stem UNCHANGED when it does not contain
    "endolysin_audit" -- so the sidecar was written to args.csv itself and
    OVERWROTE the endolysin audit. Found 2026-12-01 the hard way: a run with
    --csv endo_SalmonellaPhage.csv produced a file with spanin columns and no
    endolysin rows, and the endolysin audit was simply gone.

    The shipped runners all pass endolysin_audit_<Arm>.csv, so no run of record
    is affected. But a stage that destroys its own primary output when handed an
    unexpected filename is a trap, and the silence is what made it one.
    """
    if csv_path is None:
        return Path(f"{kind}.csv")
    stem = csv_path.stem
    renamed = stem.replace("endolysin_audit", kind)
    if renamed == stem:                      # nothing was substituted
        renamed = f"{stem}_{kind}"
        log.warning(
            "--csv name %r has no 'endolysin_audit' to substitute, so the %s "
            "sidecar cannot be named from it; writing %r instead. It would "
            "otherwise have overwritten the endolysin audit.",
            csv_path.name, kind, renamed + ".csv")
    out = csv_path.with_name(renamed + ".csv")
    if out == csv_path:                      # belt and braces
        out = csv_path.with_name(f"{stem}_{kind}.csv")
    return out


def _finish_s4(args, profile, outcomes, all_candidates, selected, no_pick,
               spanin_rows=None, lysinb_rows=None) -> None:
    """Shared output writer for both the legacy and four-source paths.

    Identical to the legacy tail so the two modes produce comparable files, plus
    the two new module tables. Keeping ONE writer is deliberate: the cross-stage
    divergence this project has already paid for came from each path growing its
    own output logic.
    """
    by_seq: dict[str, list[dict]] = defaultdict(list)
    for p_ in selected:
        by_seq[p_["sequence"]].append(p_)
    unique_reps, shared_by = {}, {}
    for seq, members in by_seq.items():
        ms = sorted(members, key=lambda x: x["accession"])
        unique_reps[seq] = ms[0]; shared_by[seq] = [m["accession"] for m in ms]

    # _by_seq note (defect: 671 false `no_domain`/`no-data` rows, 2026-12-01)
    #   unique_reps collapses identical proteins and submits ONE representative
    #   accession per sequence. That dedup is right. Keying the RESULT by
    #   accession was not: every other member of the group then found nothing
    #   and was written with an empty domain string, which reads in the audit CSV
    #   as "InterPro examined this and found no domain". Measured across the 28
    #   shipped audit files: 671 of 3,071 such rows share a Sequence_MD5 with a
    #   row that DOES carry a verdict. So the map is now also keyed by sequence,
    #   and the writers prefer that key — shared_by[] already knew the members;
    #   only the verdict was not reaching them.
    interpro_by_acc, interpro_by_seq, interpro_summary = {}, {}, {}
    if getattr(args, "interpro", None):
        ipath = Path(args.interpro)
        if not ipath.exists():
            log.error("--interpro not found: %s", ipath); sys.exit(1)
        # --interpro accepts a FILE, a DIRECTORY, or a comma-separated list.
        # A directory merges every *.tsv / *.txt inside, which is the v3.2 CLI
        # behaviour and the reason it exists: InterPro splits any submission over
        # 100 sequences into several result batches, and reconciling only one of
        # them silently under-confirms -- every sequence absent from the file is
        # scored "not-in-interpro", which in the audit CSV is indistinguishable
        # from a sequence InterPro examined and rejected.
        if ipath.is_dir():
            merged = sorted(f.name for f in ipath.iterdir()
                            if f.suffix.lower() in (".tsv", ".txt"))
            log.info("--interpro is a directory: merging %d file(s) from '%s': %s",
                     len(merged), ipath, ", ".join(merged) if merged else "(none)")
        imap = parse_interpro(ipath)
        annotated, interpro_summary = reconcile(list(unique_reps.values()), imap)
        for a in annotated:
            interpro_by_acc[a["accession"]] = (a["interpro_verdict"],
                                               a["interpro_domains"])
            # The verdict belongs to the SEQUENCE, not to the one accession that
            # represented it in the submission; see _by_seq note above.
            if a.get("sequence"):
                interpro_by_seq[a["sequence"]] = (a["interpro_verdict"],
                                                  a["interpro_domains"])
        log.info("InterPro reconciliation: %s",
                 ", ".join(f"{k}={v}" for k, v in interpro_summary.items()))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as fh:
        for p_ in sorted(selected, key=lambda x: x["accession"]):
            fh.write(f">{p_['fasta_header']}\n{p_['sequence']}\n")
    log.info("Per-genome FASTA written: '%s' (%d sequences)", args.output, len(selected))

    if getattr(args, "output_unique", None):
        args.output_unique.parent.mkdir(parents=True, exist_ok=True)
        ordered = sorted(unique_reps.items(), key=lambda kv: kv[1]["accession"])
        with open(args.output_unique, "w", encoding="utf-8") as fh:
            for seq, rep in ordered:
                fh.write(f">{rep['fasta_header']}|shared_by={len(shared_by[seq])}\n{seq}\n")
        nuni = len(unique_reps)
        log.info("Unique FASTA written:     '%s' (%d unique of %d)",
                 args.output_unique, nuni, len(selected))
        if nuni > INTERPRO_MAX:
            n_chunks = (nuni + INTERPRO_MAX - 1) // INTERPRO_MAX
            stem = args.output_unique.with_suffix(""); suf = args.output_unique.suffix or ".faa"
            for i in range(n_chunks):
                chunk = ordered[i*INTERPRO_MAX:(i+1)*INTERPRO_MAX]
                part = Path(f"{stem}_{i+1}{suf}")
                with open(part, "w", encoding="utf-8") as fh:
                    for seq, rep in chunk:
                        fh.write(f">{rep['fasta_header']}|shared_by={len(shared_by[seq])}\n{seq}\n")
                log.info("  InterPro chunk %d/%d: '%s' (%d seqs)", i+1, n_chunks,
                         part.name, len(chunk))
            log.warning("  %d > %d: submit each chunk, concatenate the TSVs, then "
                        "re-run with --interpro on the merged TSV.", nuni, INTERPRO_MAX)
        else:
            log.info("  OK %d <= %d: submit the unique file in one go.", nuni, INTERPRO_MAX)

        if getattr(args, "interpro", None):
            cpath = args.output_unique.with_name(
                args.output_unique.stem + "_confirmed" + args.output_unique.suffix)
            n_conf = 0
            with open(cpath, "w", encoding="utf-8") as fh:
                for seq, rep in sorted(unique_reps.items(), key=lambda kv: kv[1]["accession"]):
                    if interpro_by_acc.get(rep["accession"], ("not-in-interpro", ""))[0] == "confirmed-endolysin":
                        fh.write(f">{rep['fasta_header']}|shared_by={len(shared_by[seq])}\n{seq}\n")
                        n_conf += 1
            log.info("Confirmed FASTA written:  '%s' (%d InterPro-verified)", cpath, n_conf)

    if getattr(args, "csv", None):
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        cols = ["Phage", "Accession", "Protein_ID", "Product", "Length_aa",
                "Inferred_Domain", "InterPro_Domain", "InterPro_Verdict",
                "Classification", "Selected", "tBLASTn_Identity_pct",
                "tBLASTn_Note", "Runtime_Flag", "shared_by", "Evidence"]
        with open(args.csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh); w.writerow(cols)
            for c in sorted(all_candidates, key=lambda x: (x["accession"], not x["selected"])):
                shared = ""
                if c["selected"] and c["sequence"] in shared_by:
                    shared = ";".join(a for a in shared_by[c["sequence"]] if a != c["accession"])
                ip_verd, ip_dom = ("", "")
                if c["selected"]:
                    ip_verd, ip_dom = interpro_by_seq.get(
                        c["sequence"],
                        interpro_by_acc.get(c["accession"], ("", "")))
                w.writerow([c["organism"], c["accession"], c["protein_id"], c["product"],
                            c["length"], c["inferred_domain"], ip_dom, ip_verd,
                            c["classification"], "Yes" if c["selected"] else "No",
                            "" if c["tblastn_identity"] is None else f"{c['tblastn_identity']:.1f}",
                            c["tblastn_note"], c["runtime_flag"], shared, c["evidence"]])
        log.info("Audit CSV written:        '%s' (%d rows)", args.csv, len(all_candidates))

    if spanin_rows:
        sp_path = _sidecar_path(getattr(args, "csv", None), "spanin_audit")
        with open(sp_path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(spanin_rows[0].keys())); w.writeheader()
            w.writerows(spanin_rows)
        n_called = sum(1 for r in spanin_rows if r["Spanin_Verdict"])
        log.info("Spanin audit written:     '%s' (%d genomes, %d with a call)",
                 sp_path, len(spanin_rows), n_called)

    if lysinb_rows:
        lb_path = _sidecar_path(getattr(args, "csv", None), "lysinB_audit")
        with open(lb_path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(lysinb_rows[0].keys())); w.writeheader()
            w.writerows(lysinb_rows)
        n_b = sum(1 for r in lysinb_rows if r["Role"] == "lysinB")
        log.info("LysinB audit written:     '%s' (%d rows, %d LysinB calls)",
                 lb_path, len(lysinb_rows), n_b)

    if getattr(args, "manifest", None):
        write_manifest(args.manifest, outcomes, profile.name,
                       f"S4_endolysin_extractor.py v{__version__} [four-source]",
                       extra={"selected": len(selected),
                              "unique_sequences": len(unique_reps),
                              "genomes_without_endolysin": len(no_pick)})

    sep = "=" * 90
    print(f"\n{sep}\nS4 - ENDOLYSIN EXTRACTION (representative per genome)\n{sep}")
    print(f"  Selected (per genome)    : {len(selected)}")
    print(f"  Unique sequences         : {len(unique_reps)}   <-- submit to InterPro")
    print(f"  Redundant (conserved)    : {len(selected) - len(unique_reps)}")
    print(f"  Genomes without endolysin: {len(no_pick)}")
    if spanin_rows:
        n_called = sum(1 for r in spanin_rows if r["Spanin_Verdict"])
        print(f"  Spanin calls             : {n_called} of {len(spanin_rows)} genomes")
    if lysinb_rows:
        print(f"  LysinB calls             : {sum(1 for r in lysinb_rows if r['Role']=='lysinB')}")
    if interpro_summary:
        print(sep); print("  InterPro reconciliation:")
        for k in ("confirmed-endolysin", "non-endolysin", "no-data", "uncertain",
                  "not-in-interpro"):
            if interpro_summary.get(k):
                print(f"    {k:20s}: {interpro_summary[k]}")
    print(sep)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="S4_endolysin_extractor.py",
        description="Endolysin classifier/extractor with protein-level dedup "
                    "for InterPro (phagecore engine).")
    p.add_argument("-i", "--input_dir", type=Path, metavar="DIR",
                   help="LEGACY one-file-per-genome mode.")
    p.add_argument("--sources", type=Path, metavar="DIR",
                   help="v3.5 FOUR-SOURCE mode. Root folder, one sub-directory "
                        "per genome with deposited/, pharokka/, phold/, phynteny/.")
    p.add_argument("--deposited", type=Path, default=None, metavar="DIR",
                   help="OPTIONAL with --sources. Flat .gb directory by accession.")
    p.add_argument("--allow-missing-sources", action="store_true",
                   help="Do not abort on a missing required source. OFF by default.")
    p.add_argument("--enforce-declaration", action="store_true",
                   help="Make a mismatch against phage_characterization/panels/"
                        "<arm>.accessions FATAL. OFF by default: reported, not "
                        "enforced; a partial input set is analysed. Canonical "
                        "runs only. Independent of --allow-missing-sources.")
    p.add_argument("--spanin-tblastn", type=Path, default=None, metavar="DIR",
                   help="Directory of <accession>_spanin_tblastn.tsv from the v3.6 "
                        "six-frame run. Enables the spanin TERTIARY route; the "
                        "Phold primary route works without it.")
    p.add_argument("-o", "--output", type=Path,
                   default=Path("endolysin_candidates.faa"), metavar="FILE")
    p.add_argument("--output-unique", type=Path, default=None, metavar="FILE",
                   help="Deduplicated unique-sequence FASTA (submit to InterPro).")
    p.add_argument("--csv", type=Path, default=None, metavar="FILE")
    p.add_argument("--profile", required=True,
                   help="REQUIRED. Built-in name (staphylococcus_aureus | gram_negative_generic | mycobacterium) or path to a .yaml profile. No default (v3.0): prevents silent wrong-host runs.")
    p.add_argument("--reference", type=Path, default=None,
                   help="LysK reference FASTA for tBLASTn (else from profile).")
    p.add_argument("--run-tblastn", action="store_true")
    p.add_argument("--interpro", type=Path, default=None, metavar="FILE_OR_DIR",
                   help="InterPro result (TSV or pasted summary) to reconcile "
                        "against; fills InterPro_Domain, writes *_confirmed.faa.")
    p.add_argument("--identity-threshold", type=float, default=90.0)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--recursive", action="store_true")
    p.add_argument("--manifest", type=Path, default=None)
    p.add_argument("--pharokka-triage", type=Path, default=None, metavar="FILE",
                   help="Write a Pharokka re-annotation triage report (flags genomes whose annotation is a GAP, not biology: 0-CDS large genomes, no lysis gene, "
                        "accessory-only, or unannotated).")
    return p


if __name__ == "__main__":
    args = build_parser().parse_args()
    if args.sources:
        if args.input_dir:
            build_parser().error("-i/--input_dir is the legacy mode and cannot be "
                                 "combined with --sources. Pick one.")
        run_four_source(args)
    elif args.deposited:
        build_parser().error("--deposited alone is not a mode; pair it with --sources.")
    else:
        if not args.input_dir:
            build_parser().error("either -i/--input_dir (legacy) or --sources (v3.5) "
                                 "is required")
        run(args)
