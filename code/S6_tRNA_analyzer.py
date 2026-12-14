#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
S6_tRNA_analyzer.py  (v3.0 — thin CLI over phagecore.trna)
==========================================================
De-novo tRNA analysis orchestrator (tRNAscan-SE). Two modes:

Mode 1 — PREPARE (default): write ONE nucleotide multi-FASTA of all genomes to
  submit to the tRNAscan-SE web server (https://trna.ucsc.edu/tRNAscan-SE/,
  Sequence source: Bacterial). Save the TABULAR output for Mode 2.

Mode 2 — PARSE + ANALYSE: parse the tRNAscan-SE table, join per phage, write a
  per-tRNA detail CSV (with REAL anticodons) and a per-phage summary. GenBank is
  read only for metadata + the ground-truth check.

v3.0 change (S5-S7 refactor):
  * Detection/parsing engine moved VERBATIM into phagecore.trna (universal: CAT
    ambiguity, pseudo/Undet handling live there ONCE and cannot drift per host).
  * Host anchors + signature come from the PROFILE, not hardcoded constants:
      profile.trna_ground_truth_acc      primary calibration anchor
      profile.trna_secondary_anchor_acc  secondary anchor (concordance)
      profile.trna_canonical_isotypes    DERIVED signature (pattern + Has_<iso>)
  * --profile is REQUIRED (no silent host default; consistent with S1-S4/S7 so
    S8/S9 inherit no backdoor).

Ground-truth gate is anticodon-level when GenBank supplies anticodons (Staph
Sb-1) and ISOTYPE-level when it does not (B. subtilis phages lack GenBank
anticodons) — reported honestly with a PASS/REVIEW verdict; ARAGORN anticodon
concordance is the pending strengthening for the isotype-level hosts.

Usage (Windows Command Prompt)
------------------------------
  REM Mode 1 (prepare FASTA):
  python S6_tRNA_analyzer.py -i "GenBank_Bsub" -o results\trnascan_input.fasta ^
      --profile phage_characterization\profiles\bacillus_subtilis.yaml

  REM Mode 2 (parse tRNAscan-SE results):
  python S6_tRNA_analyzer.py -i "GenBank_Bsub" --results results\trnascan_results.txt ^
      -d results\tRNA_detailed.csv -s results\tRNA_summary.csv ^
      --profile phage_characterization\profiles\bacillus_subtilis.yaml
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Optional

from phagecore import trna
from phagecore.profiles import load_profile, available_builtin_profiles

LOG = logging.getLogger("S6")


def _results_tree_of(path) -> "Path | None":
    """
    The results-tree root a path belongs to: the directory ABOVE its
    `result_<host>` component. Returns None when the path has no such
    component, in which case the caller cannot judge the tree and does not try.
    """
    if path is None:
        return None
    rp = Path(path).expanduser().resolve()
    parts = rp.parts
    for i in range(len(parts) - 1, -1, -1):
        if parts[i].lower().startswith("result_"):
            return Path(*parts[:i])
    return None


def _assert_one_results_tree(results, detail, summary) -> None:
    """
    Refuse to parse one results tree while writing into another.

    WHY (the S6 two-tree coupling, measured 2026-12-01/02)
        S6 is the one stage whose halves can read and write different trees.
        `S6_tRNAscan_Runner.bat` invokes `docker compose -f
        docker\docker-compose.yml`, and that compose file exists only in the
        sibling Docker checkout, where it mounts `../results:/workspace/results`.
        So the tRNAscan container writes `trnascan_results_<Arm>.txt` into the
        SIBLING tree, while this stage parses it from whichever tree the caller
        happens to stand in. It only ever worked because the two were kept
        0-diff.

        What that costs is not abstract. VpaE1's 25 tRNAscan lines were
        relocated from SalmonellaPhage to ColiPhage in one tree only. Parsing
        the other tree gives KM657822.1 = 0 tRNAs beside its identical twin at
        25 -- a false absence on the A4 axis, landing on the row the
        915-distinct basis reads, while the arm total does not move and nothing
        looks wrong.

        So this is fatal rather than a warning. A wrong tree here produces a
        confidently wrong number, which is the one outcome worth stopping a run
        for.
    """
    read_tree = _results_tree_of(results)
    writes = [("--detail", detail), ("--summary", summary)]
    for flag, out in writes:
        write_tree = _results_tree_of(out)
        if read_tree is None or write_tree is None:
            continue                      # cannot judge; do not invent a verdict
        if str(read_tree).lower() != str(write_tree).lower():
            LOG.error(
                "REFUSING to run: S6 would parse one results tree and write "
                "another.")
            LOG.error("  --results reads : %s", read_tree)
            LOG.error("  %-15s writes: %s", flag, write_tree)
            LOG.error(
                "  The tRNAscan container writes into the tree its compose file "
                "mounts, and this stage parses whichever tree you point it at. "
                "Crossing them yields a tRNA count for one tree and a summary "
                "for the other - silently, with no total moving. Point both at "
                "the same tree, or fix the mount so one tree owns result_*.")
            sys.exit(2)
    if read_tree is not None:
        LOG.info("results tree for this run: %s", read_tree)

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="S6_tRNA_analyzer.py",
        description="S6 — de-novo tRNA analysis via tRNAscan-SE (thin CLI over "
                    "phagecore.trna; host anchors/signature from --profile).",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sources", type=Path, metavar="DIR",
                   help="v3.5 FOUR-SOURCE mode. Root folder with one sub-directory "
                        "per genome. S6 uses ONLY the deposited nucleotide sequence, "
                        "which is identical in both modes -- the gain is that S6 now "
                        "runs on exactly the same genome set as S1-S5, with the same "
                        "scope gate, instead of whatever happens to be in a folder.")
    p.add_argument("--deposited", type=Path, default=None, metavar="DIR",
                   help="OPTIONAL with --sources. Flat .gb directory by accession.")
    p.add_argument("--allow-missing-sources", action="store_true",
                   help="Do not abort on a genome missing a required source.")
    p.add_argument("--enforce-declaration", action="store_true",
                   help="Make a mismatch against phage_characterization/panels/"
                        "<arm>.accessions FATAL. OFF by default: reported, not "
                        "enforced; a partial input set is analysed. Canonical "
                        "runs only. Independent of --allow-missing-sources.")
    p.add_argument("--aragorn", type=Path, default=None, metavar="DIR",
                   help="OPTIONAL. Directory of ARAGORN text output "
                        "(*_aragorn.txt, as pharokka emits per genome). Used "
                        "ONLY to settle the anchor shortfall the Pattern_Status "
                        "string names: if a second caller also misses the "
                        "anticodons tRNAscan-SE missed, the Pattern is "
                        "VALIDATED; if it recovers them, the shortfall is a "
                        "confirmed tool artefact. An EMPTY ARAGORN result never "
                        "validates - it cannot be told apart from a failed run."),
    p.add_argument("-i", "--input", type=Path,
                   help="Folder of GenBank genomes.")
    p.add_argument("-o", "--output", type=Path,
                   help="Mode 1: nucleotide FASTA to submit to tRNAscan-SE.")
    p.add_argument("--chunk-mbp", type=float, default=None,
                   help="Mode 1: split the FASTA into <=N-Mbp parts (e.g. 5).")
    p.add_argument("--results", type=Path,
                   help="Mode 2: tRNAscan-SE tabular result file to parse.")
    p.add_argument("-d", "--detail", type=Path,
                   default=Path("results/tRNA_detailed.csv"),
                   help="Mode 2: per-tRNA detail CSV out.")
    p.add_argument("-s", "--summary", type=Path,
                   default=Path("results/tRNA_summary.csv"),
                   help="Mode 2: per-phage summary CSV out.")
    p.add_argument("--profile", required=True, metavar="NAME|FILE",
                   help="REQUIRED. Built-in name (%s) or path to a .yaml profile. "
                        "No default (v3.0): prevents silent wrong-host runs."
                        % " | ".join(available_builtin_profiles()))
    return p


def main(argv: Optional[list[str]] = None) -> None:
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s  [%(levelname)-7s]  %(message)s",
                        datefmt="%Y-%m-%d %H:%M:%S")
    args = build_parser().parse_args(argv)
    profile = load_profile(args.profile)
    LOG.info("Profile: %s | tRNA anchor=%s secondary=%s canonical=%s",
             profile.name, profile.trna_ground_truth_acc or "(none)",
             profile.trna_secondary_anchor_acc or "(none)",
             ",".join(profile.trna_canonical_isotypes) or "(none)")
    if args.sources and args.input:
        build_parser().error("-i/--input is the legacy mode and cannot be combined "
                             "with --sources. Pick one.")
    if not args.sources and not args.input:
        build_parser().error("either --sources (v3.5) or -i/--input (legacy) is required")

    src = args.sources or args.input
    if args.sources:
        # Materialise the deposited .gb of every in-scope genome into one staging
        # folder, then hand that to the existing engine. The engine is untouched:
        # it still walks a directory of GenBank files, so tRNA detection cannot
        # drift between the two modes. What the four-source path adds is the
        # GENOME SET -- the same one S1-S5 used, scope-gated the same way.
        import tempfile, shutil
        from phagecore import pipeline as pcpipeline
        loaded = list(pcpipeline.load_host(
            args.sources, args.deposited, profile,
            strict=not args.allow_missing_sources,
            enforce_declaration=args.enforce_declaration))
        stats = pcpipeline.summarise_load(loaded)
        LOG.info("four-source load: %d/%d genomes parsed, %d scope-excluded",
                 stats["genomes_parsed"], stats["genomes_in"], stats["scope_excluded"])
        stage = Path(tempfile.mkdtemp(prefix="s6_deposited_"))
        n = 0
        # A4 NOT-EXAMINED, recorded per genome (added 2026-12-01)
        #   These two `continue`s were silent. The aggregate count was logged and
        #   the A4 output had no row for the dropped genomes, so downstream they
        #   were indistinguishable from "examined, no tRNA found" -- and the A4
        #   denominator silently became 933 of 943. Measured: 10 genomes are
        #   absent from the shipped trna_summary files (Anthracis 2, Cholerae 7,
        #   Coli 1), all is_representative=True with NO sequence twin, so not one
        #   of them is a dedup exclusion. They are scope exclusions, which is
        #   CORRECT; what was wrong is that the output never said so.
        #   summarise_load() already computes scope_reasons per accession, so the
        #   fact only had to be carried down, not derived. This changes no
        #   analysis: the same genomes are staged as before.
        not_examined: list[tuple[str, str, str]] = []
        for g in loaded:
            if g.gs is None:
                not_examined.append((getattr(g, "accession", "") or "(unparsed)",
                                     "not_examined", "record did not parse"))
                continue
            if g.gs.scope is not None:
                not_examined.append((g.gs.accession, "not_examined",
                                     f"out of scope: {g.gs.scope.as_cell()}"))
                continue
            dep = g.paths.get("deposited")
            if dep:
                shutil.copy2(dep, stage / Path(dep).name); n += 1
        LOG.info("staged %d in-scope deposited record(s) for tRNAscan", n)
        if not_examined:
            LOG.warning(
                "A4 NOT EXAMINED for %d of %d genome(s) - they are absent from "
                "the tRNA output entirely, so do NOT read their absence as "
                "'no tRNA found'. The A4 denominator for this arm is %d, not %d.",
                len(not_examined), len(loaded), n, len(loaded))
            for acc, _state, why in not_examined:
                LOG.warning("  not examined: %s - %s", acc, why)
            # a sidecar, so the gap is recoverable from the outputs and not only
            # from a console log nobody kept. Wrapped: a label must never take
            # the analysis down.
            try:
                side = args.output.with_name(
                    args.output.stem.replace("trna_input", "trna_not_examined")
                    + ".csv") if args.output else None
                if side is not None:
                    side.parent.mkdir(parents=True, exist_ok=True)
                    import csv as _csv
                    with open(side, "w", newline="", encoding="utf-8") as fh:
                        w = _csv.writer(fh)
                        w.writerow(["Accession", "A4_State", "Reason"])
                        w.writerows(not_examined)
                    LOG.info("A4 not-examined list written: '%s' (%d genome(s))",
                             side, len(not_examined))
            except OSError as exc:
                LOG.warning("could not write the A4 not-examined list: %s", exc)
        src = stage

    if args.results:                      # Mode 2
        _assert_one_results_tree(args.results, args.detail, args.summary)
        trna.analyse(src, args.results, args.detail, args.summary, profile,
                     aragorn_dir=args.aragorn)
    elif args.output:                     # Mode 1
        trna.write_nucleotide_fasta(src, args.output, args.chunk_mbp)
    else:
        LOG.error("Choose a mode: -o FASTA (prepare) OR --results FILE (analyse).")
        sys.exit(2)


if __name__ == "__main__":
    main()
