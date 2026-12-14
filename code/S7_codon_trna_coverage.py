#!/usr/bin/env python3
r"""
S7_codon_trna_coverage.py  (v3.0 — thin CLI over phagecore.codon)
=================================================================
Codon usage (RSCU) + phage-tRNA coverage analysis.

Research question (host-agnostic form):
  "Do phage-encoded tRNAs decode codons that are RARE in the bacterial host?"
  A phage tRNA whose de-novo isotype/anticodon decodes a host-rare codon (low
  host RSCU) is a candidate translational supplement / anti-defense element.

v3.0 change (S5-S7 refactor):
  * The engine moved VERBATIM into phagecore.codon (universal; the Ile2-CAT->ATA
    lysidine rule and the RSCU family-sum invariant live there ONCE and cannot
    drift per host). This file is now a thin CLI.
  * --profile is REQUIRED (no silent host default; consistent with S1-S4 and so
    S8/S9 inherit no backdoor). The host GENOME is still supplied by --host; the
    profile carries host_reference_acc only to GUARD against a host/profile
    mismatch (e.g. running B. subtilis phages against the S. aureus host genome).

Host is fully externalised:
  * S. aureus  : --host <NC_007795.gb>  --profile staphylococcus_aureus
  * B. subtilis: --host <NC_000964.gb>  --profile phage_characterization\profiles\bacillus_subtilis.yaml
                 (NC_000964.3 = B. subtilis subsp. subtilis str. 168, the standard
                  reference; download from NCBI, save as host\NC_000964.gb)

Outputs (in --output_dir)
-------
  host_codon_usage.csv    - 61 sense codons: count, freq/1000, RSCU, Rare
  rare_codons.csv         - codons with RSCU < threshold
  phage_trna_coverage.csv - per (phage tRNA x decoded codon): host RSCU, rare flag
  coverage_summary.csv    - one row per phage with interpretation

Usage (Windows Command Prompt)
------------------------------
  python S7_codon_trna_coverage.py --host host\NC_000964.gb ^
      --trna results\tRNA_detailed.csv -o results\codon_analysis ^
      --profile phage_characterization\profiles\bacillus_subtilis.yaml
"""

import argparse
import logging
import sys
from pathlib import Path

from Bio import SeqIO

from phagecore import codon, trna
from phagecore.profiles import load_profile, available_builtin_profiles

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  [%(levelname)-8s]  %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)

DEFAULT_RARE_THRESHOLD: float = 0.5


def a4_summary_path(trna_detail: Path, explicit: Path | None = None) -> Path:
    """Where `Pattern_Status` lives, given S7's `--trna`.

    S6 writes the pair `trna_detail_<Arm>.csv` / `trna_summary_<Arm>.csv` into
    one directory, and all 14 shipped S7 invocations pass the detail file. The
    sibling is derived from that one naming rule and nothing else; `--trna-summary`
    overrides it when a tree does not follow the convention.

    Deriving the summary is the only option that works on the path actually
    used. Reading the state out of the detail file instead would mean inferring
    calibration from whether the anchor accession appears there, and the detail
    file holds only genomes that HAVE a tRNA — so an anchor with zero recovered
    tRNA and an anchor absent from the input look identical. Those are different
    states (`provisional` vs `uncalibrated`) and must not be conflated.
    """
    if explicit is not None:
        return explicit
    name = trna_detail.name
    return trna_detail.with_name(name.replace("detail", "summary", 1)
                                 if "detail" in name else f"summary_{name}")


#: ONE implementation, in phagecore, so S6 and S7 cannot disagree about what
#: the input set is called.
a4_arm_name = trna.a4_arm_name


def read_a4_status(trna_detail: Path, explicit: Path | None = None) -> dict:
    """{status, source, n_rows, arm}. `status=""` when it cannot be read.

    An empty status maps to `unknown` in the banner, which instructs the reader
    to treat the axis as uncalibrated. It never guesses `validated`.
    """
    import csv
    p = a4_summary_path(trna_detail, explicit)
    base = {"status": "", "source": str(p), "n_rows": None, "arm": a4_arm_name(p)}
    if not p.is_file():
        return {**base, "source": f"{p} (ABSENT - calibration state could not "
                                  f"be read)"}
    try:
        with open(p, encoding="utf-8-sig", newline="") as fh:
            # Leading `#` lines are skipped so a provenance preamble can be
            # added to these files later without silently renaming every
            # column. A bare DictReader takes the first line as the header, so
            # one comment line would make Pattern_Status "absent" and this
            # function would report the axis as `unknown` -- the least-trusting
            # value, so it would not crash, it would just quietly stop knowing.
            # Measured 2026-12-01: of the 5 CSV readers in this engine, this is
            # the only one that reads an S1-S7 OUTPUT; the others read DepoScope
            # and pharokka/phold, which are external formats, and
            # s10b_scaffold_rank already skipped comments.
            rows = list(csv.DictReader(
                r for r in fh if not r.lstrip().startswith("#")))
    except OSError as exc:
        return {**base, "source": f"{p} (unreadable: {exc})"}
    base["n_rows"] = len(rows)
    if not rows or "Pattern_Status" not in (rows[0] or {}):
        return {**base, "source": f"{p} (no Pattern_Status column)"}
    seen = sorted({(r.get("Pattern_Status") or "").strip() for r in rows} - {""})
    if not seen:
        return {**base, "source": f"{p} ({len(rows)} rows, Pattern_Status empty)"}
    if len(seen) == 1:
        return {**base, "status": seen[0],
                "source": f"{p} ({len(rows)} rows, one status)"}
    # S6 writes ONE status for the whole run, so more than one means the file
    # was concatenated or hand-edited. Report the least trusting of them rather
    # than picking the first.
    order = {"uncalibrated": 0, "unknown": 1, "provisional": 2, "validated": 3}
    worst = min(seen, key=lambda s: order.get(trna.a4_status_level(s), 1))
    return {**base, "status": worst,
            "source": f"{p} ({len(rows)} rows, {len(seen)} DIFFERENT statuses "
                      f"- reporting the least trusting)"}


def _host_accession(host_path: Path) -> str:
    """Read the accession/id of the --host genome (best-effort)."""
    try:
        return SeqIO.read(str(host_path), "genbank").id
    except Exception:
        return ""


def guard_host_matches_profile(host_path: Path, profile,
                               allow_mismatch: bool = False) -> None:
    """Refuse to run the wrong host genome against a phage set.

    v3.5: THIS NOW RAISES. It previously warned and continued, which produced a
    complete, plausible-looking output that was scientifically meaningless — the
    whole point of S7 is to score phage tRNAs against THIS host's codon usage, so
    a mismatched host genome does not degrade the answer, it inverts it. Measured:
    running the B. subtilis phage set against the S. aureus reference produced a
    full coverage table with a PASS on the RSCU family-sum invariant, because that
    invariant checks the arithmetic, not the provenance.

    This follows the standing engine rule that two things may be compared only if
    their provenance matches, and that the engine RAISES rather than warns. The
    same rule already governs product-source comparison in the four-source
    contract.

    `--allow-host-mismatch` exists for the one legitimate case the old comment
    named: deliberately using an updated assembly of the SAME organism. It must
    be passed knowingly, and it is recorded in the log.
    """
    expected = (profile.host_reference_acc or "").split(".")[0]
    if not expected:
        log.info(f"  profile '{profile.name}' declares no host_reference_acc - "
                 f"host guard skipped.")
        return
    got = _host_accession(host_path).split(".")[0]
    if got and got != expected:
        msg = (f"HOST/PROFILE MISMATCH: --host is {got} but profile "
               f"'{profile.name}' expects {expected} ({profile.host_reference_acc}). "
               f"S7 scores phage tRNAs against THIS host's codon usage, so the "
               f"wrong host genome does not weaken the result — it makes it wrong "
               f"while still looking complete.")
        if not allow_mismatch:
            log.error("  " + msg)
            log.error("  If this is a deliberate updated assembly of the SAME "
                      "organism, re-run with --allow-host-mismatch.")
            sys.exit(2)
        log.warning("  " + msg)
        log.warning("  --allow-host-mismatch was passed; continuing under protest. "
                    "Record this in the run notes.")
    else:
        log.info(f"  host guard OK: {got or '(unread)'} matches profile "
                 f"'{profile.name}' ({profile.host_reference_acc}).")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="S7_codon_trna_coverage.py",
        description="Codon usage (RSCU) + phage tRNA coverage. Host-agnostic engine "
                    "(phagecore.codon); host supplied by --host, guarded by --profile.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=r"""
Host genome (download as GenBank, then pass with --host):
  S. aureus  : NC_007795.1 (NCTC 8325)      -> host\NC_007795.gb
  B. subtilis: NC_000964.3 (str. 168)       -> host\NC_000964.gb

Example (Windows CMD):
  python S7_codon_trna_coverage.py --host host\NC_000964.gb ^
      --trna results\tRNA_detailed.csv -o results\codon_analysis ^
      --profile phage_characterization\profiles\bacillus_subtilis.yaml
""",
    )
    p.add_argument("--host", type=Path, required=True, metavar="FILE|DIR",
                   help="Reference host genome (GenBank). A DIRECTORY aggregates codon counts across all strains inside it (--host-dir mode) — codon usage is a species-level property, so summing a few RefSeq-complete strains is fine.")
    p.add_argument("--trna", "-i", type=Path, required=True, metavar="FILE",
                   help="S6 tRNA_detailed.csv (de-novo tRNAscan-SE output).")
    p.add_argument("--output_dir", "-o", type=Path,
                   default=Path("codon_analysis"), metavar="DIR",
                   help="Output directory. Default: codon_analysis")
    p.add_argument("--rare-threshold", type=float, default=DEFAULT_RARE_THRESHOLD,
                   metavar="RSCU",
                   help=f"RSCU below which a codon is 'rare'. Default {DEFAULT_RARE_THRESHOLD}.")
    p.add_argument("--allow-host-mismatch", action="store_true",
                   help="Continue when the --host genome does not match the "
                        "profile's host_reference_acc. Use ONLY for a deliberate "
                        "updated assembly of the SAME organism. Without it a "
                        "mismatch is a hard error, because S7 scores phage tRNAs "
                        "against THIS host's codon usage and the wrong genome "
                        "produces a complete but inverted result.")
    p.add_argument("--trna-summary", type=Path, default=None, metavar="FILE",
                   help="S6's trna_summary_<Arm>.csv, which carries "
                        "Pattern_Status. Default: the sibling of --trna with "
                        "'detail' replaced by 'summary'. Used only to STATE the "
                        "A4 calibration level in this stage's output; it never "
                        "changes a number here.")
    p.add_argument("--profile", required=True, metavar="NAME|FILE",
                   help="REQUIRED. Host profile: built-in name "
                        f"({' | '.join(available_builtin_profiles())}) or path to a "
                        ".yaml. No default (v3.0): prevents silent wrong-host runs.")
    return p


if __name__ == "__main__":
    args = build_parser().parse_args()

    try:
        profile = load_profile(args.profile)
    except (ValueError, FileNotFoundError) as exc:
        log.error(str(exc))
        sys.exit(2)

    log.info(f"Host profile: '{profile.name}'")
    # The guard must run for a DIRECTORY too. It previously ran only when --host
    # was a file, so the operator's own runner -- which passes host\<Organism>\ --
    # skipped it entirely, and the fatal mismatch check added in v3.5 never fired
    # on the path actually used. A guard that is bypassed by the normal invocation
    # is not a guard.
    _host_for_guard = args.host
    if args.host.is_dir():
        _gb = sorted(f for f in args.host.iterdir()
                     if f.suffix.lower() in (".gb", ".gbk", ".gbff", ".genbank"))
        if not _gb:
            log.error("  --host directory '%s' contains no GenBank file "
                      "(.gb/.gbk/.gbff).", args.host)
            sys.exit(2)
        if len(_gb) > 1:
            log.info("  --host directory holds %d records; guarding on '%s'.",
                     len(_gb), _gb[0].name)
        _host_for_guard = _gb[0]
    guard_host_matches_profile(_host_for_guard, profile,
                               allow_mismatch=args.allow_host_mismatch)

    codon.run(args.host, args.trna, args.output_dir, args.rare_threshold)

    # --- A4 calibration state, STATED here and not only in S6 ---------------
    #
    # A4 has two sub-measures and two producing stages (S10_DESIGN: "A4
    # Translation | codon compatibility with host, tRNA complement | S6/S7").
    # The anchor control runs in S6 and its verdict was written per row into
    # `Pattern_Status` — honestly, and invisibly to anyone reading S7. S7 is the
    # stage that produces the codon-coverage tables a manuscript quotes, and it
    # reads only `trna_detail_*.csv`, which carries no status column. So a
    # partial run whose anchor was never in the input could present codon
    # coverage with nothing anywhere in S7's output saying the axis was
    # uncalibrated.
    #
    # This reads the state, it does not re-derive it: S6 owns the control. A
    # missing or unreadable summary yields `unknown`, which the banner tells the
    # reader to treat as uncalibrated — the §16 pattern, never silence.
    a4 = read_a4_status(args.trna, args.trna_summary)
    lines = trna.a4_calibration_banner(
        a4["status"], arm=a4["arm"], n_genomes=a4["n_rows"],
        anchor_acc=profile.trna_ground_truth_acc or "",
        stage="S7 codon coverage")
    emit = (log.info if trna.a4_status_level(a4["status"]) == "validated"
            else log.warning)
    for line in lines:
        emit("%s", line)

    try:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        out = args.output_dir / "A4_calibration_status.txt"
        with open(out, "w", encoding="utf-8", newline="") as fh:
            fh.write("\n".join(lines) + "\n")
            fh.write(f"\nread from : {a4['source']}\n")
            fh.write(f"host      : {args.host}\n")
            fh.write(f"profile   : {profile.name}  (HOST profile, not the arm)\n")
        log.info("A4 calibration status written: '%s'", out)
    except OSError as exc:
        # A label that cannot be written must not take the analysis with it.
        log.warning("could not write A4_calibration_status.txt: %s", exc)
