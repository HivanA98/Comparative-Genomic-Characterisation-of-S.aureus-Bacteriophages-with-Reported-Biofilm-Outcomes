#!/usr/bin/env python3
"""
S1_genome_statistics.py  (v2, phagecore engine)
===============================================
TABLE 1 — General characteristics of phage genomes, with QC and provenance.

This is a THIN entry point over the shared `phagecore` engine. It adds, versus
the v1 script:
  * a QC column set: qc_status, qc_flags, annotation_present, duplicate_group,
    is_representative, taxonomy_flag  — so a 40 kb genome with 0 CDS is FLAGGED
    (FAIL_NO_CDS) instead of silently written as CDS=0;
  * sequence-level deduplication with a documented representative rule;
  * a run manifest (tool versions + per-file status + checksums);
  * optional multiprocessing (--jobs) and recursive discovery (--recursive) for
    massive batches;
  * a --profile switch (REQUIRED in v3.0; no default — prevents wrong-host runs).

Output columns (Table 1 core, unchanged + QC appended):
  Phage Accession Class Family SubFamily Genome_Size_bp GC_Percent
  CDS_Count tRNA_Count NCBI_Status
  | qc_status qc_flags annotation_present duplicate_group is_representative
    taxonomy_flag seq_md5 source_file

Usage (Windows Command Prompt)
------------------------------
  python S1_genome_statistics.py -i GenBank -o results\\Table1.csv
  python S1_genome_statistics.py -i GenBank -o results\\Table1.csv --jobs 8 --recursive
"""

from __future__ import annotations

import argparse
import logging
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # find phagecore from any cwd

import pandas as pd
from Bio import SeqIO

from phagecore import __version__
from phagecore.genbank_io import (discover_genbank_files, sequence_md5,
                                   is_refseq_accession, census_features,
                                   FileOutcome, write_manifest)
from phagecore.qc import (QCResult, evaluate_qc, assign_duplicates,
                          merge_dup_into_qc)
from phagecore.taxonomy import resolve_taxonomy, infer_ncbi_status
from phagecore.profiles import load_profile
from phagecore.genbank_io import resolve_organism
from phagecore import pipeline as pcpipeline
from phagecore import sources as pcsources

logging.basicConfig(level=logging.INFO,
                    format="%(asctime)s  [%(levelname)-8s]  %(message)s",
                    datefmt="%Y-%m-%d %H:%M:%S")
log = logging.getLogger("S1")


def gc_percent(seq: str) -> float:
    s = seq.upper()
    if not s:
        return 0.00
    return round((s.count("G") + s.count("C")) / len(s) * 100, 2)


# A lightweight, picklable per-genome record (no SeqRecord retained).
def extract_one(path_str: str, profile_spec: str) -> dict:
    profile = load_profile(profile_spec)
    path = Path(path_str)
    try:
        record = next(SeqIO.parse(str(path), "genbank"), None)
        if record is None:
            return {"_status": "empty", "_file": path_str}
        seq = str(record.seq)
        census = census_features(record)
        n_cds = census.get("CDS", 0)
        gc = gc_percent(seq)
        klass, family, subfam, tax_flag = resolve_taxonomy(record, profile)
        return {
            "_status": "ok", "_file": path_str,
            "Phage": resolve_organism(record, locals().get("path") or locals().get("gb")),
            "Accession": record.id,
            "_acc_base": record.id.split(".")[0],
            "Class": klass, "Family": family, "SubFamily": subfam,
            "Genome_Size_bp": len(seq), "GC_Percent": gc,
            "CDS_Count": n_cds,
            "tRNA_Count": census.get("tRNA", 0),
            "NCBI_Status": infer_ncbi_status(record),
            "taxonomy_flag": tax_flag,
            "seq_md5": sequence_md5(seq),
            "_is_refseq": is_refseq_accession(record.id),
            "_census": census, "_seq_len": len(seq), "_gc": gc, "_n_cds": n_cds,
        }
    except Exception as exc:                              # noqa: BLE001
        return {"_status": "parse_error", "_file": path_str, "_msg": str(exc)}


class _ShimGenome:
    """Minimal stand-in so qc.evaluate_qc/assign_duplicates can run post-parse."""
    def __init__(self, d):
        self.accession = d["Accession"]
        self.feature_census = d["_census"]
        self.seq_md5 = d["seq_md5"]
        self.is_refseq = d["_is_refseq"]
        # B2: a per-genome handle that stays unique when two genomes share an
        # accession (same record deposited twice). assign_duplicates ties-breaks
        # on it and the row loops look dedup results up positionally, not by
        # accession, so the collision no longer collapses two genomes into one.
        self.source_file = str(d.get("source_file") or d.get("_file") or "")


def run_four_source(sources_root: Path, deposited_dir: Path, output_path: Path,
                    profile_spec: str, manifest_path: Path | None,
                    strict: bool = True, input_root: Path | None = None,
                    enforce_declaration: bool = False
                    ) -> pd.DataFrame:
    """v3.5 four-source path.

    Every Table 1 column keeps its old meaning so the byte-identical regression
    gate stays evaluable. What changes is WHERE each value comes from, and that
    is now recorded per column rather than implied by which file the operator
    happened to point at:

        Genome_Size_bp, GC_Percent, Class, Family, SubFamily, NCBI_Status,
        seq_md5, tRNA_Count            deposited record, as before
        CDS_Count                      the UNION of both callers after the merge
                                       rule, NOT the deposited count alone

    CDS_Count therefore MOVES for genomes where the two callers disagree, and it
    is supposed to. The deposited count is preserved alongside it as
    CDS_deposited so the change is auditable rather than silent, and the eight
    ECel genomes stop reporting 0 CDS on a fully sequenced 39 kb genome while S2
    reports a holin.
    """
    profile = load_profile(profile_spec)
    if input_root is not None:
        loaded = list(pcpipeline.load_host_input(input_root, profile, strict=strict))
    else:
        loaded = list(pcpipeline.load_host(sources_root, deposited_dir, profile,
                                           strict=strict,
                                           enforce_declaration=enforce_declaration))
    stats = pcpipeline.summarise_load(loaded)
    log.info("four-source load: %d/%d genomes parsed, %d scope-excluded, "
             "%d lineage unresolved", stats["genomes_parsed"], stats["genomes_in"],
             stats["scope_excluded"], stats["lineage_unresolved"])
    log.info("  CDS union %d = both %d + phanotate_only %d + deposited_only %d; "
             "reported %d, filtered %d, start-shifted %d, compound %d",
             stats["cds_union"], stats["cds_both"], stats["cds_phanotate_only"],
             stats["cds_deposited_only"], stats["cds_reported"],
             stats["cds_filtered"], stats["start_shifted"], stats["compound_cds"])

    ok = [g for g in loaded if g.gs is not None]
    if not ok:
        log.error("No records extracted.")
        sys.exit(1)

    shims, meta = [], {}
    for g in ok:
        census = census_features(g.record)
        klass, family, subfam, tax_flag = resolve_taxonomy(g.record, profile)
        meta[g.gs.accession] = (census, klass, family, subfam, tax_flag)
        shims.append(_ShimGenome({"Accession": g.gs.accession, "_census": census,
                                  "seq_md5": g.gs.seq_md5,
                                  "source_file": str(g.paths["deposited"]),
                                  "_is_refseq": is_refseq_accession(g.gs.accession)}))
    dup = assign_duplicates(shims,
                            prefer_refseq=profile.prefer_refseq_representative)

    rows = []
    for i, g in enumerate(ok):
        gs = g.gs
        census, klass, family, subfam, tax_flag = meta[gs.accession]
        n_cds = len(gs.reported_cds)
        qc = evaluate_qc(_ShimGenome({"Accession": gs.accession, "_census": census,
                                      "seq_md5": gs.seq_md5,
                                      "_is_refseq": is_refseq_accession(gs.accession)}),
                         gs.length_bp, n_cds, round(gs.gc_percent, 2), profile)
        # B2: dedup results are positional (one per input genome), so index by i
        # rather than accession — two genomes sharing an accession each get theirs.
        qc = merge_dup_into_qc(qc, dup[i])
        rows.append({
            "Phage": resolve_organism(g.record, Path(g.paths["deposited"])),
            "Accession": gs.accession,
            "Class": klass, "Family": family, "SubFamily": subfam,
            "Genome_Size_bp": gs.length_bp,
            "GC_Percent": round(gs.gc_percent, 2),
            "CDS_Count": n_cds,
            "tRNA_Count": census.get("tRNA", 0),
            "NCBI_Status": infer_ncbi_status(g.record),
            "qc_status": qc.qc_status,
            "qc_flags": ";".join(qc.qc_flags),
            "annotation_present": qc.annotation_present,
            "duplicate_group": qc.duplicate_group,
            "is_representative": qc.is_representative,
            "taxonomy_flag": tax_flag,
            "seq_md5": gs.seq_md5,
            "source_file": str(g.paths["deposited"]),
            # --- v3.5 provenance columns ---
            "CDS_deposited": census.get("CDS", 0),
            "CDS_union": len(gs.cds),
            "CDS_both": gs.counts.get(pcsources.CALL_BOTH, 0),
            "CDS_phanotate_only": gs.counts.get(pcsources.CALL_PHANOTATE_ONLY, 0),
            "CDS_deposited_only": gs.counts.get(pcsources.CALL_DEPOSITED_ONLY, 0),
            "CDS_filtered": gs.counts.get("filtered", 0),
            "CDS_start_shifted": sum(1 for c in gs.cds if c.start_shifted),
            "CDS_compound_deposited": gs.counts.get("deposited_compound_cds", 0),
            "scope": gs.scope.as_cell() if gs.scope else "in_scope",
            "lineage_note": gs.lineage_note,
        })

    df = pd.DataFrame(rows).sort_values("Accession").reset_index(drop=True)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_path, index=False, encoding="utf-8")
    log.info("Table 1 written: '%s' (%d records)", output_path, len(df))
    from phagecore.source_audit import write_summary
    write_summary(loaded, output_path)
    if manifest_path:
        write_manifest(manifest_path, [g.outcome for g in loaded], profile.name,
                       f"S1_genome_statistics.py v{__version__} [four-source]")
    return df


def run(input_dir: Path, output_path: Path, profile_spec: str,
        jobs: int, recursive: bool, manifest_path: Path | None) -> pd.DataFrame:
    profile = load_profile(profile_spec)
    files = discover_genbank_files(input_dir, recursive=recursive)
    if not files:
        log.error("No GenBank files in '%s'.", input_dir)
        sys.exit(1)
    log.info("Found %d GenBank file(s); profile='%s'", len(files), profile.name)

    raw: list[dict] = []
    if jobs and jobs > 1:
        with ProcessPoolExecutor(max_workers=jobs) as ex:
            raw = list(ex.map(extract_one, [str(f) for f in files],
                              [profile_spec] * len(files), chunksize=8))
    else:
        for i, f in enumerate(files, 1):
            if i % 200 == 0:
                log.info("  ...processed %d/%d", i, len(files))
            raw.append(extract_one(str(f), profile_spec))

    outcomes: list[FileOutcome] = []
    ok = [d for d in raw if d.get("_status") == "ok"]
    for d in raw:
        if d.get("_status") == "ok":
            outcomes.append(FileOutcome(d["_file"], "ok", d["Accession"],
                                        d["Phage"], d["_seq_len"], d["_n_cds"],
                                        d["seq_md5"]))
        else:
            outcomes.append(FileOutcome(d.get("_file", "?"),
                                        d.get("_status", "parse_error"),
                                        message=d.get("_msg", "")))
    if not ok:
        log.error("No records extracted.")
        sys.exit(1)

    # --- QC + dedup (engine) ---
    shims = [_ShimGenome(d) for d in ok]
    dup = assign_duplicates(shims, prefer_refseq=profile.prefer_refseq_representative)
    rows = []
    for i, d in enumerate(ok):
        g = _ShimGenome(d)
        qc = evaluate_qc(g, d["_seq_len"], d["_n_cds"], d["_gc"], profile)
        # B2: positional dedup lookup (see run_four_source) — index by i so two
        # genomes sharing an accession each get their own verdict.
        qc = merge_dup_into_qc(qc, dup[i])
        rows.append({
            "Phage": d["Phage"], "Accession": d["Accession"],
            "Class": d["Class"], "Family": d["Family"], "SubFamily": d["SubFamily"],
            "Genome_Size_bp": d["Genome_Size_bp"], "GC_Percent": d["GC_Percent"],
            "CDS_Count": d["CDS_Count"], "tRNA_Count": d["tRNA_Count"],
            "NCBI_Status": d["NCBI_Status"],
            "qc_status": qc.qc_status,
            "qc_flags": ";".join(qc.qc_flags),
            "annotation_present": qc.annotation_present,
            "duplicate_group": qc.duplicate_group,
            "is_representative": qc.is_representative,
            "taxonomy_flag": d["taxonomy_flag"],
            "seq_md5": d["seq_md5"], "source_file": d["_file"],
        })

    df = pd.DataFrame(rows).sort_values("Accession").reset_index(drop=True)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_path, index=False, encoding="utf-8")
    log.info("Table 1 written: '%s' (%d records)", output_path, len(df))

    if manifest_path:
        write_manifest(manifest_path, outcomes, profile.name,
                       f"S1_genome_statistics.py v{__version__}")
    return df


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="S1_genome_statistics.py",
        description="Table 1 genome statistics with QC, dedup and provenance "
                    "(phagecore engine).")
    p.add_argument("-i", "--input_dir", type=Path, metavar="DIR",
                   help="LEGACY one-file-per-genome mode. Preserved so the two "
                        "modes can be diffed on identical data; scheduled for "
                        "removal once four-source has run green on all 11 hosts.")
    p.add_argument("--input", type=Path, metavar="DIR", dest="input_root",
                   help="v3.5 FOUR-SOURCE mode, tool-major layout. One directory "
                        "holding Deposit/, Pharokka/, Phold/ and Phynteny/ "
                        "(matched case-insensitively). This is the normal way to "
                        "run v3.5; --sources/--deposited is the genome-major "
                        "alternative.")
    p.add_argument("--sources", type=Path, metavar="DIR",
                   help="v3.5 FOUR-SOURCE mode: directory holding one sub-directory "
                        "per genome, each with pharokka/, phold/ and phynteny/. "
                        "Requires --deposited.")
    p.add_argument("--deposited", type=Path, metavar="DIR", default=None,
                   help="OPTIONAL with --sources. Flat directory of deposited "
                        "GenBank .gb records, matched to each genome by accession. "
                        "Use this ONLY when a genome's own directory does not "
                        "carry a nested deposited/ sibling folder. When every "
                        "genome under --sources has its own deposited/ "
                        "sub-directory (the confirmed V.4 layout), omit this flag "
                        "entirely.")
    p.add_argument("--allow-missing-sources", action="store_true",
                   help="Do not abort when a genome is missing a required source. "
                        "OFF by default: nothing is ever substituted, because "
                        "substituting is what produced four failed re-baselines.")
    p.add_argument("--enforce-declaration", action="store_true",
                   help="Make a mismatch against phage_characterization/panels/"
                        "<arm>.accessions FATAL. OFF by default: the set is "
                        "always REPORTED, a partial input set is analysed rather "
                        "than refused, and an undeclared genome is warned about "
                        "and processed. Turn it on only for a canonical run, "
                        "where the declaration is the reproducibility key. "
                        "Independent of --allow-missing-sources, which is about "
                        "one genome's sources, not the set.")
    p.add_argument("-o", "--output", type=Path, default=Path("Table1.csv"),
                   metavar="FILE")
    p.add_argument("--profile", required=True,
                   help="REQUIRED. Built-in name (staphylococcus_aureus | gram_negative_generic | mycobacterium) or path to a .yaml profile. No default (v3.0): prevents silent wrong-host runs.")
    p.add_argument("--jobs", type=int, default=1,
                   help="Parallel workers for massive batches (default 1).")
    p.add_argument("--recursive", action="store_true",
                   help="Recurse into sub-directories of the input.")
    p.add_argument("--manifest", type=Path, default=None,
                   help="Optional run-manifest CSV (versions + per-file status).")
    return p


if __name__ == "__main__":
    args = build_parser().parse_args()
    if args.input_root:
        if args.input_dir or args.sources or args.deposited:
            build_parser().error(
                "--input is the tool-major four-source mode and cannot be combined "
                "with -i/--input_dir or --sources/--deposited. Pick one; running "
                "two input modes at once is the ambiguity this mode exists to fix.")
        df = run_four_source(None, None, args.output, args.profile, args.manifest,
                             strict=not args.allow_missing_sources,
                             input_root=args.input_root)
    elif args.sources:
        # v3.5 genome-major mode. --deposited is now OPTIONAL: the confirmed V.4
        # physical layout nests a `deposited/` folder inside each genome's own
        # directory (sibling to pharokka/phold/phynteny), so nothing separate is
        # needed. --deposited remains available as a flat fallback for genomes
        # that do NOT carry a nested deposited/ folder, or for a shared archive
        # reused across hosts.
        if args.input_dir:
            build_parser().error(
                "-i/--input_dir is the legacy single-file mode and cannot be "
                "combined with --sources. Pick one; running both would make the "
                "input ambiguous, which is the defect this mode exists to fix.")
        df = run_four_source(args.sources, args.deposited, args.output,
                             args.profile, args.manifest,
                             strict=not args.allow_missing_sources,
                             enforce_declaration=args.enforce_declaration)
    elif args.deposited and not args.sources:
        build_parser().error("--deposited alone is not a mode; pair it with "
                             "--sources (or omit it if every genome has its own "
                             "nested deposited/ folder).")
    else:
        if not args.input_dir:
            build_parser().error("either -i/--input_dir (legacy) or "
                                 "--sources + --deposited (v3.5) is required")
        df = run(args.input_dir, args.output, args.profile, args.jobs,
                 args.recursive, args.manifest)

    sep = "=" * 80
    print(f"\n{sep}\nTABLE 1 - GENERAL CHARACTERISTICS (with QC)\n{sep}")
    n_fail = int((df.qc_status == "FAIL_NO_CDS").sum())
    n_warn = int((df.qc_status == "WARN").sum())
    n_dup_nonrep = int((~df.is_representative).sum())
    n_taxflag = int((df.taxonomy_flag != "").sum())
    print(f"  Total genomes           : {len(df)}")
    print(f"  QC PASS                 : {int((df.qc_status=='PASS').sum())}")
    print(f"  QC WARN                 : {n_warn}")
    print(f"  QC FAIL_NO_CDS          : {n_fail}   <-- inspect/re-download these")
    print(f"  Non-representative dups  : {n_dup_nonrep}   "
          f"(unique genomes: {int(df.is_representative.sum())})")
    print(f"  Family needs ICTV check : {n_taxflag}")
    print(f"  Genome size range       : {df.Genome_Size_bp.min():,} - "
          f"{df.Genome_Size_bp.max():,} bp")
    print(sep)
    if n_fail:
        print("  FAIL_NO_CDS accessions:")
        for _, r in df[df.qc_status == "FAIL_NO_CDS"].iterrows():
            print(f"    * {r.Accession}  ({r.Genome_Size_bp:,} bp)  {r.qc_flags}")
        print(sep)
