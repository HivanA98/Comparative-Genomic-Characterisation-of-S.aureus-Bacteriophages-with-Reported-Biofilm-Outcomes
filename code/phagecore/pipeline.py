"""
phagecore.pipeline — the one place every stage gets its genomes from.

WHY A SHARED LOADER
-------------------
Before v3.5 each stage discovered and parsed its own input. That is how S1 came
to read `GenBank\\<Host>_Pharokka` while S2-S7 read `GenBank\\<Host>Phage`, how
the two CLI files diverged, and how a single run reported baumannii as
S1=100 / S2=46 / S4=42 / S5=45. Those are not four bugs; they are one missing
abstraction.

Every stage now calls `load_host()` and gets the same view: one GenomeSources per
genome, assembled from the four-source contract, scope-checked, with a
FileOutcome per input for the manifest.

BACKWARD COMPATIBILITY IS DELIBERATE
------------------------------------
`load_host_legacy()` reproduces the old one-file-per-genome behaviour exactly.
Both modes exist so the operator can run them on the same data and diff the
result, which is the only honest way to validate a change of this size. The
legacy path is scheduled for removal once the four-source path has run green on
all 11 hosts, and NOT before.
"""
from __future__ import annotations

import logging
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, Optional

from Bio import SeqIO

from . import reasons, sources
from .genbank_io import FileOutcome, discover_genbank_files

log = logging.getLogger("phagecore.pipeline")


@dataclass
class LoadedGenome:
    """One genome, ready for any stage."""
    record: object                     # Bio.SeqRecord — sequence, taxonomy, deposited CDS
    gs: sources.GenomeSources          # unified CDS set with per-field provenance
    outcome: FileOutcome
    paths: dict


def _accession_base(name: str) -> str:
    """Leading accession token. NC_/NZ_/NR_ accessions carry an underscore, so a
    naive split('_')[0] returns 'NC' and silently loses 36 of 100 genomes — a bug
    this project has already hit once in a reconciliation script."""
    import re
    m = re.match(r"^((?:NC|NZ|NR|AC|NG|NT|NW)_\d+|[A-Za-z]+\d+)", os.path.basename(name))
    return m.group(1) if m else os.path.basename(name).split("_")[0]


def report_discovery_integrity(pairs: list[tuple[str, str]]) -> dict:
    """Surface what a DECLARED input set would have caught in a discovered one.

    ARCHITECTURE sec.3b: "a stage's input set is declared, never discovered."
    That rule was derived for the V.4.0 host/phage panels -- `read_panel()`
    makes a duplicate accession FATAL and `make_manifest.py` was retired -- and
    it was NEVER extended to S1-S7, which still discovers its genomes by
    `iterdir()` over the sources root. This function does not make S1-S7
    declared; sec.3b stays open. It makes the discovery's two silent failure
    modes visible, both of which have now cost real time:

      duplicate record accession
          Input/PneumoniaePhage held NC_014036.1 under two folder names. Every
          pneumoniae denominator read 58 where 57 genomes existed, and the only
          thing that noticed was the sequence-level dedup in qc.py -- which had
          its own defect (B2) for exactly this case.

      folder name that disagrees with the record accession
          Input/PneumoniaePhage/HZJ31_Klebsiella_phage_HZJ31 carries accession
          OR050820.1. Nothing reported it. A set difference taken on folder
          names shows HZJ31 "added" and OR050820 "orphaned" when it is one
          genome, and an audit (mine, 2026-11-30) drew a wrong conclusion about
          a panel from exactly that. One case in 943 genomes, and it was enough.

    Returns the findings so a caller can put them in a manifest; logs at
    WARNING because the operator decides what to do about curation. It is not
    fatal: sec.5's lesson is that a surprising record is surfaced, not deleted.
    """
    import collections
    by_acc = collections.defaultdict(list)
    mismatch = []
    for folder, accession in pairs:
        by_acc[accession].append(folder)
        base = _accession_base(folder)
        if base and not str(accession).startswith(base):
            mismatch.append((folder, accession))
    dups = {a: f for a, f in by_acc.items() if len(f) > 1}
    if dups:
        log.warning(
            "%d accession(s) discovered under more than one directory -- a "
            "declared input set would refuse this (ARCHITECTURE sec.3b): %s",
            len(dups), "; ".join(f"{a} <- {f}" for a, f in sorted(dups.items())))
    if mismatch:
        log.warning(
            "%d directory name(s) disagree with the accession inside the "
            "record; any join on folder names will mis-pair them: %s",
            len(mismatch), "; ".join(f"{f} -> {a}" for f, a in mismatch))
    return {"duplicate_accessions": dups, "folder_accession_mismatch": mismatch,
            "n_discovered": len(pairs)}


#: Where a declared input set lives. IN THE REPOSITORY, not beside the data:
#: `Input/` is gitignored and lives in the data repo, so a declaration stored
#: there could not be reviewed, diffed or rolled back — which is most of what
#: makes it a declaration rather than a second copy of the directory listing.
DECLARATION_DIR = "phage_characterization/panels"


def declaration_path(sources_root) -> Path:
    """`<repo>/phage_characterization/panels/<ArmName>.accessions`."""
    root = Path(sources_root)
    return (Path(__file__).resolve().parents[1] / DECLARATION_DIR
            / f"{root.name}.accessions")


def read_declaration(path) -> Optional[set]:
    """Accessions one arm is declared to contain, or None when undeclared.

    Format: one accession per line, `#` comments and blank lines ignored. A
    FROZEN SNAPSHOT with a date in its header, and its purpose is CHANGE
    DETECTION, not validation — see `assert_declared_set`.
    """
    path = Path(path)
    if not path.is_file():
        return None
    out = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            out.add(line)
    return out


def assert_declared_set(sources_root, discovered: set,
                        enforce: bool = False) -> dict:
    """§3b for S1-S7: compare the discovered accessions against the declaration.

    ARCHITECTURE §3b: "a stage's input set is declared, never discovered." The
    rule was derived for the V.4.0 host/phage panels and never extended to
    S1-S7, which discovers genomes with `iterdir()`. What that cost, measured
    on this corpus:

      * NC_014036.1 sat under two directory names, so every pneumoniae
        denominator read 58 where 57 genomes existed. The only thing that
        noticed was the sequence dedup in qc.py, which had its own defect for
        exactly that case (B2).
      * `HZJ31_Klebsiella_phage_HZJ31` carries accession OR050820.1 — and that
        genome is declared in NO panel on either side of the pipeline. A
        discovered set cannot tell you a member is undeclared; only a
        declaration can.
      * The S1-S7 and Docker input trees diverge: AureusPhage 117 directories
        against 105, PneumoniaePhage 57 against 58, while the Docker aureus
        Table1 reports 117. Each tree is internally consistent, so nothing
        inside either one can see the drift.

    WHAT THIS DOES AND DOES NOT CLAIM. A declaration catches set MEMBERSHIP:
    missing, extra, duplicated, undeclared. It does NOT catch content faults —
    the OR730450 pharokka swap had the right folder and the right accession and
    the wrong tool tables, and no declaration would have flagged it. Membership
    and content are separate axes and this closes one.

    IT IS A FROZEN SNAPSHOT, NOT A VALIDATION. The declarations are generated
    from an input tree that has been verified once, then frozen with the date,
    and every later run is tested against them. Deriving a declaration from the
    set it will be applied to and calling the agreement a confirmation is the
    B3 circularity, and it is explicitly NOT what this is for: nothing here
    asserts the declared set is biologically right, only that it has not
    drifted since someone looked.

    Undeclared is a reported state, never silence — the §16 `uncalibrated`
    pattern. A missing declaration yields `declared: None` in the returned
    dict and a log line, so a reader can tell "this arm is not declared" from
    "this arm matches its declaration".

    AMENDED 2026-12-01 — INFORMATIONAL BY DEFAULT, AND DECOUPLED FROM `strict`.
    ---------------------------------------------------------------------------
    The paragraphs above are what this check is FOR and they still stand. What
    is withdrawn is the enforcement level, not the rationale.

    As first written the gate raised `ValueError` on any mismatch whenever
    `strict` was true, and `strict` is `not --allow-missing-sources`, i.e. on
    by default in every runner. Two consequences, both wrong:

      1. A SUBSET ABORTED. `C:\\Bacteriophage\\J3` holds 15 of the 117 declared
         AureusPhage genomes — a deliberate smaller working set, not drift. The
         gate refused to analyse any of them. "Analyse whatever input you are
         given" is the older and stronger rule; a membership check that stops
         the analysis has substituted itself for the analysis.
      2. IT RODE ON THE WRONG FLAG. `strict` governs PER-GENOME source
         COMPLETENESS (a genome missing its deposited/pharokka/phold table) and
         that stays fatal — nothing is substituted. Set MEMBERSHIP is a
         different axis, and hanging it off the same switch meant an operator
         could not relax one without relaxing the other.

    So:

      * declared but not found (discovered ⊆ declared) -> INFO, run continues.
        This is a partial run, which is a legitimate state.
      * found but not declared                         -> WARNING, run
        continues, and the genome is still processed. The warning IS the drift
        signal; the HZJ31 / NC_014036 catch is preserved in full, because what
        caught those was the REPORT, never the abort.
      * `enforce=True`                                 -> the original fatal
        behaviour, for a canonical run where the declaration is the
        reproducibility key. Opt-in via `--enforce-declaration`, default OFF.

    A line stating `n of N declared accessions present` is now emitted on every
    gated run whether or not the sets agree, so a partial run is visible in the
    log rather than inferred from the absence of a complaint.
    """
    path = declaration_path(sources_root)
    declared = read_declaration(path)
    if declared is None:
        log.warning(
            "input set for %s is UNDECLARED (no %s). Discovered %d genomes by "
            "directory scan; ARCHITECTURE sec.3b asks for a declared set, so "
            "membership drift here is undetectable.",
            Path(sources_root).name, path.name, len(discovered))
        return {"declared": None, "n_discovered": len(discovered),
                "missing": [], "extra": [], "present": 0, "enforced": False}
    arm = Path(sources_root).name
    missing = sorted(declared - discovered)
    extra = sorted(discovered - declared)
    result = {"declared": len(declared), "n_discovered": len(discovered),
              "missing": missing, "extra": extra,
              "present": len(declared & discovered), "enforced": bool(enforce)}

    # Always stated, match or not, so a partial run is visible in the log
    # rather than inferred from the absence of a complaint.
    log.info("input set for %s: %d of %d declared accessions present (%s)",
             arm, result["present"], len(declared), path.name)

    if missing or extra:
        msg = (f"input set for {arm} does not match its declaration "
               f"({path.name}): {len(missing)} declared but not found "
               f"{missing[:6]}, {len(extra)} found but not declared "
               f"{extra[:6]}")
        if enforce:
            raise ValueError(
                msg + ". --enforce-declaration is on, so this run is held to "
                "the declaration exactly: nothing is substituted and nothing "
                "is guessed. Either fix the input tree, update the declaration "
                "deliberately, or drop --enforce-declaration for a partial run.")
        if extra:
            # Genuine drift: something is in the tree that no declaration
            # knows about (the OR050820.1 / NC_014036.1 shape). Warn loudly —
            # and still process it. The report is the catch, not the abort.
            log.warning(
                "%s. These are being PROCESSED; the undeclared accessions are "
                "membership drift and should be declared or removed "
                "deliberately.", msg)
        else:
            # Subset only: a partial run, which is a legitimate state.
            log.info(
                # ASCII only: the operator console is cp1252 and a non-ASCII
                # dash arrives as a replacement glyph in the run log.
                "%d declared accession(s) are not present in %s %s - partial "
                "run over the %d that are; this is not an error.",
                len(missing), arm, missing[:6], result["present"])
    else:
        log.info("input set for %s matches its declaration exactly: %d genomes",
                 arm, len(declared))
    return result



# --------------------------------------------------------------------------- #
# Physical arm vs declared arm (the VpaE1 class)
# --------------------------------------------------------------------------- #
# `vB_EcoM-VpaE1` ("Escherichia phage") was declared in ColiPhage, correctly,
# AND in SalmonellaPhage, wrongly, both with rep=True. Nothing compared the arm a
# genome is declared under against the arm whose directory it is read from, so a
# run could assign it either way and neither answer announced itself. The panel
# is the single authority on which arm a genome belongs to; these functions make
# a disagreement between the panel and the directory layout SAYABLE.
#
# Matching is by accession STEM. The panels are versioned (`KM657822.1`) and a
# genome directory is not (`KM657822_Escherichia_phage_...`), which is the
# accession-form convention recorded in ARCHITECTURE: panels and `.accessions`
# versioned, directory and registry lookups stem-matched.


def declared_arm_index(panels_dir=None) -> dict:
    """accession stem -> tuple of arm names declaring it, over EVERY panel.

    Reading one panel cannot detect this class: a genome declared in two arms is
    correct from inside either one. The index has to be global.
    """
    from phagecore.profiles import accession_stem
    root = (Path(panels_dir) if panels_dir is not None
            else Path(__file__).resolve().parents[1] / DECLARATION_DIR)
    index: dict = {}
    if not root.is_dir():
        return index
    for panel in sorted(root.glob("*.accessions")):
        arm = panel.stem
        for line in panel.read_text(encoding="utf-8").splitlines():
            acc = line.split("#", 1)[0].strip()
            if not acc:
                continue
            index.setdefault(accession_stem(acc), set()).add(arm)
    return {k: tuple(sorted(v)) for k, v in index.items()}


def check_physical_arm(sources_root, genome_names=None, panels_dir=None) -> dict:
    """Compare the arm of `sources_root` against what the panels declare.

    Returns a report rather than raising, so a caller can log it, fail on it, or
    both. Keys:
      arm         the physical arm, i.e. the directory being read
      foreign     {stem: arms} declared ONLY under other arms -- a genome
                  physically filed where the panel does not put it
      multi       {stem: arms} declared under MORE THAN ONE arm, which is the
                  exact VpaE1 state and is a panel defect wherever it is read
      unresolved  directory names whose accession stem no panel declares.
                  ADVISORY ONLY, and the name says so because two measured
                  cases are not defects:
                    * `Input/NewSet/` holds ARM directories, not genomes, so
                      every child of it resolves to nothing. `unresolved` is
                      meaningful only when `sources_root` IS an arm.
                    * `Input/PneumoniaePhage/HZJ31_Klebsiella_phage_HZJ31` is
                      named for the PHAGE, not its accession `OR050820.1`,
                      which the panel declares and whose own header already
                      records the naming mismatch as OPEN.
                  Set membership is `assert_declared_set`'s job and it reads
                  the parsed records, not the directory names. This key exists
                  so the guard can say what it could not resolve instead of
                  returning a silent zero -- it is not a second declaration
                  gate.
    """
    from phagecore.profiles import accession_stem
    sources_root = Path(sources_root)
    arm = sources_root.name
    if genome_names is None:
        genome_names = [p.name for p in sorted(sources_root.iterdir()) if p.is_dir()]             if sources_root.is_dir() else []
    index = declared_arm_index(panels_dir)
    foreign, multi, unresolved = {}, {}, []
    for name in genome_names:
        stem = accession_stem(_accession_base(name))
        arms = index.get(stem)
        if not arms:
            unresolved.append(stem)
            continue
        if len(arms) > 1:
            multi[stem] = arms
        if arm not in arms:
            foreign[stem] = arms
    return {"arm": arm, "foreign": foreign, "multi": multi,
            "unresolved": sorted(unresolved)}


def report_physical_arm(sources_root, genome_names=None, panels_dir=None,
                        strict: bool = False) -> dict:
    """Log `check_physical_arm`, and raise only when asked to.

    Default is WARN, deliberately. ARCHITECTURE's amendment to 3b records what
    happened when the declaration gate defaulted to blocking: it refused correct
    runs on a legitimate subset tree, and the fix was to make it informational.
    A genome filed under the wrong arm is a real defect, but refusing by default
    would repeat that mistake on a tree the operator may be deliberately running
    as a subset.
    """
    rep = check_physical_arm(sources_root, genome_names, panels_dir)
    lines = []
    for stem, arms in sorted(rep["multi"].items()):
        lines.append(f"{stem} is declared in MORE THAN ONE arm {list(arms)}; "
                     "the panel must name exactly one")
    for stem, arms in sorted(rep["foreign"].items()):
        lines.append(f"{stem} is read from {rep['arm']}/ but declared in "
                     f"{list(arms)}; the panel is the authority on the arm")
    if lines:
        head = (f"ARM MISMATCH in {sources_root}: {len(lines)} finding(s). "
                "The panel decides the arm; the directory does not.")
        if strict:
            raise ValueError(head + " " + " | ".join(lines))
        log.warning(head)
        for line in lines:
            log.warning("  %s", line)
    return rep


def load_host_input(input_root: Path, profile, strict: bool = True
                    ) -> Iterator[LoadedGenome]:
    """TOOL-MAJOR layout — the operator's `input/` convention.

        input/Deposit/<accession>*.gb
        input/Pharokka/<genome>/*_cds_final_merged_output.tsv
        input/Phold/<genome>/*_per_cds_predictions.tsv
        input/Phynteny/<genome>/phynteny.tsv

    The genome list is driven by PHAROKKA, not by the deposited folder, because
    Pharokka calls the CDS for every genome including the eight ECel records that
    are deposited with zero CDS features.

    CORRECTED 2026-12-07. This docstring claimed that driving from Pharokka means
    "both are reported instead of one being invisible". Measured, it is half
    true, and the half that is false is the one that matters:

      tool output with no deposited record  -> yielded as `missing_source`, and
                                               `strict=True` raises. LOUD.
      deposited record with no tool output  -> never enters the loop at all.
                                               INVISIBLE, which is exactly the
                                               "silent gap" named above.

    Verified by adding an extra `.gb` to Deposit/ with no matching Pharokka
    directory: the loaded count did not change and nothing was logged. So the
    Pharokka-driven list buys a loud failure for the hard-stop case and buys
    NOTHING for the silent-gap case. An operator reconciling a deposited set
    against this path must count Deposit/ themselves; see
    tests/test_host_loaders_real_output.py, which pins both halves.
    """
    input_root = Path(input_root)
    if not input_root.is_dir():
        raise FileNotFoundError(f"--input directory not found: {input_root}")

    layout = sources.detect_layout(input_root)
    if layout != sources.LAYOUT_TOOL_MAJOR:
        raise FileNotFoundError(
            f"{input_root} does not look like the tool-major `input/` layout. "
            f"Expected sub-directories Deposit/, Pharokka/, Phold/, Phynteny/ "
            f"(matched case-insensitively). Found: "
            f"{[p.name for p in input_root.iterdir() if p.is_dir()][:8]}")

    pharokka_dir = sources._find_subdir(input_root, "pharokka")
    dep_dir = sources._find_subdir(input_root, "deposited")
    if dep_dir is None:
        raise FileNotFoundError(
            f"no Deposit/ sub-directory under {input_root}. The deposited record "
            f"is REQUIRED: it is the only source of the nucleotide sequence, the "
            f"taxonomy and the NCBI status, and translations are derived from it.")

    genome_dirs = sorted(p for p in pharokka_dir.iterdir() if p.is_dir())
    if not genome_dirs:
        raise FileNotFoundError(f"no genome sub-directories under {pharokka_dir}")

    expected_genus = getattr(profile, "host_genus", "") or ""
    missing_report = []
    discovered = []            # (directory name, record accession) for sec.3b

    for gdir in genome_dirs:
        base = _accession_base(gdir.name)
        found = sources.locate_sources_tool_major(input_root, base, gdir.name)
        if found["_missing_required"]:
            missing_report.append((gdir.name, found["_missing_required"]))
            yield LoadedGenome(
                None, None,
                FileOutcome(str(gdir), "missing_source", base, gdir.name,
                            message="missing " + ",".join(found["_missing_required"])),
                found)
            continue
        try:
            record = next(SeqIO.parse(found["deposited"], "genbank"))
        except StopIteration:
            yield LoadedGenome(None, None,
                               FileOutcome(str(found["deposited"]), "parse_error",
                                           base, gdir.name,
                                           message="no record in deposited file"),
                               found)
            continue
        gs = sources.merge_sources(
            record,
            sources.read_pharokka(found["pharokka"]),
            sources.read_phold(found["phold"]),
            sources.read_phynteny(found["phynteny"]) if "phynteny" in found else {},
            expected_host_genus=expected_genus)
        discovered.append((gdir.name, gs.accession))
        yield LoadedGenome(record, gs,
                           FileOutcome(str(found["deposited"]), "ok", gs.accession,
                                       gs.organism, gs.length_bp,
                                       len(gs.reported_cds), gs.seq_md5),
                           found)

    report_discovery_integrity(discovered)
    # The §3b declaration gate is NOT applied on this path, and that is said
    # out loud rather than left as a silent bypass. The tool-major root is an
    # `input/` directory holding Deposit/ Pharokka/ Phold/ Phynteny/, so its
    # directory name does not identify a host arm and `declaration_path()`
    # cannot resolve a declaration from it. Every shipped runner passes
    # --sources (verified across all 11 .bat runners: 0 use --input), so this
    # path is not the production one — but an operator who reaches for it
    # should know the membership check is absent, not assume it ran.
    log.warning(
        "tool-major layout: the ARCHITECTURE sec.3b declaration gate does NOT "
        "apply here (it keys on the host-arm directory name, which this layout "
        "does not have). Membership drift in %s is unchecked; use --sources for "
        "the gated path.", Path(input_root).name)

    if missing_report:
        msg = ("; ".join(f"{n}: missing {','.join(m)}" for n, m in missing_report[:8])
               + (f" (+{len(missing_report)-8} more)" if len(missing_report) > 8 else ""))
        if strict:
            raise FileNotFoundError(
                f"{len(missing_report)} genome(s) are missing a REQUIRED source. "
                f"Nothing is substituted; fix the input. {msg}")
        log.warning("%d genome(s) missing a required source: %s",
                    len(missing_report), msg)


def load_host(sources_root: Path, deposited_dir: Optional[Path], profile,
              strict: bool = True,
              enforce_declaration: bool = False,
              strict_arm: bool = False) -> Iterator[LoadedGenome]:
    """Four-source contract. One directory per genome under `sources_root`.

    The deposited record is found either NESTED inside each genome's own
    directory (the confirmed V.4 layout) or in a separate FLAT directory matched
    by accession — see `sources.locate_sources` for the exact precedence. Because
    of the nested route, `deposited_dir` is OPTIONAL here: pass None when every
    genome carries its own `deposited/` sibling folder.

        <sources_root>/<genome>/deposited/<accession>*.gb      (nested, preferred)
        <sources_root>/<genome>/pharokka/*_cds_final_merged_output.tsv
        <sources_root>/<genome>/phold/*_per_cds_predictions.tsv
        <sources_root>/<genome>/phynteny/phynteny.tsv          (optional)
        <deposited_dir>/<accession>*.gb                        (flat fallback)

    `strict=True` raises on a missing REQUIRED source rather than substituting.
    The substitution habit is what produced four failed re-baseline attempts on a
    single host: dropping the Pharokka table lost 10 accessions, and supplying
    both a .gb and a .gbk double-counted two genomes into 412 rows where 387 were
    correct.

    `enforce_declaration` is a SEPARATE axis and defaults OFF. `strict` is about
    one genome's sources being complete; `enforce_declaration` is about the SET
    matching `phage_characterization/panels/<arm>.accessions`. A set mismatch is
    reported either way (see `assert_declared_set`); only with
    `enforce_declaration=True` is it fatal, which is for a canonical run where
    the declaration is the reproducibility key.
    """
    sources_root = Path(sources_root)
    if deposited_dir is not None:
        deposited_dir = Path(deposited_dir)
        if not deposited_dir.is_dir():
            raise FileNotFoundError(f"--deposited directory not found: {deposited_dir}")
    if not sources_root.is_dir():
        raise FileNotFoundError(f"--sources directory not found: {sources_root}")

    genome_dirs = sorted(p for p in sources_root.iterdir() if p.is_dir())
    report_physical_arm(sources_root, [p.name for p in genome_dirs],
                        strict=strict_arm)
    if not genome_dirs:
        raise FileNotFoundError(
            f"no genome sub-directories under {sources_root}. The four-source "
            f"layout is one directory PER GENOME, each holding pharokka/, phold/ "
            f"and phynteny/.")

    expected_genus = getattr(profile, "host_genus", "") or ""
    missing_report = []
    discovered = []            # (directory name, record accession) for sec.3b

    for gdir in genome_dirs:
        base = _accession_base(gdir.name)
        found = sources.locate_sources(gdir, deposited_dir, base)
        if found["_missing_required"]:
            missing_report.append((gdir.name, found["_missing_required"]))
            yield LoadedGenome(
                None, None,
                FileOutcome(str(gdir), "missing_source", base, gdir.name,
                            message="missing " + ",".join(found["_missing_required"])),
                found)
            continue
        try:
            record = next(SeqIO.parse(found["deposited"], "genbank"))
        except StopIteration:
            yield LoadedGenome(None, None,
                               FileOutcome(str(found["deposited"]), "parse_error",
                                           base, gdir.name,
                                           message="no record in deposited file"),
                               found)
            continue

        gs = sources.merge_sources(
            record,
            sources.read_pharokka(found["pharokka"]),
            sources.read_phold(found["phold"]),
            sources.read_phynteny(found["phynteny"]) if "phynteny" in found else {},
            expected_host_genus=expected_genus,
        )
        discovered.append((gdir.name, gs.accession))
        outcome = FileOutcome(str(found["deposited"]), "ok", gs.accession,
                              gs.organism, gs.length_bp,
                              len(gs.reported_cds), gs.seq_md5)
        yield LoadedGenome(record, gs, outcome, found)

    report_discovery_integrity(discovered)
    assert_declared_set(sources_root, {a for _, a in discovered},
                        enforce=enforce_declaration)

    if missing_report:
        msg = ("; ".join(f"{n}: missing {','.join(m)}" for n, m in missing_report[:8])
               + (f" (+{len(missing_report)-8} more)" if len(missing_report) > 8 else ""))
        if strict:
            raise FileNotFoundError(
                f"{len(missing_report)} genome(s) are missing a REQUIRED source. "
                f"Nothing is substituted; fix the input. {msg}")
        log.warning("%d genome(s) missing a required source: %s",
                    len(missing_report), msg)


def load_host_legacy(input_dir: Path, profile, recursive: bool = False
                     ) -> Iterator[LoadedGenome]:
    """One GenBank file per genome, the pre-v3.5 behaviour. Preserved so the two
    modes can be diffed on identical data; not the target state."""
    files = discover_genbank_files(Path(input_dir), recursive=recursive)
    if not files:
        raise FileNotFoundError(f"no GenBank files in {input_dir}")
    for f in files:
        try:
            record = next(SeqIO.parse(f, "genbank"))
        except StopIteration:
            yield LoadedGenome(None, None,
                               FileOutcome(str(f), "parse_error",
                                           message="empty record"), {})
            continue
        gs = sources.merge_sources(record, {}, {}, {})
        yield LoadedGenome(record, gs, FileOutcome(
            str(f), "ok", gs.accession, gs.organism, gs.length_bp,
            len(gs.reported_cds), gs.seq_md5), {"deposited": f})


def summarise_load(loaded: list) -> dict:
    """Counts a stage can log and a manifest can record. The cross-stage
    disagreement that motivated this module is only visible if every stage
    reports the same numbers from the same place."""
    ok = [g for g in loaded if g.gs is not None]
    scoped_out = [g for g in ok if g.gs.scope is not None]
    return {
        "genomes_in": len(loaded),
        "genomes_parsed": len(ok),
        "genomes_failed": len(loaded) - len(ok),
        "scope_excluded": len(scoped_out),
        "scope_reasons": {g.gs.accession: g.gs.scope.as_cell() for g in scoped_out},
        "lineage_unresolved": sum(1 for g in ok if g.gs.lineage_note),
        "cds_union": sum(len(g.gs.cds) for g in ok),
        "cds_reported": sum(len(g.gs.reported_cds) for g in ok),
        "cds_both": sum(g.gs.counts.get(sources.CALL_BOTH, 0) for g in ok),
        "cds_phanotate_only": sum(g.gs.counts.get(sources.CALL_PHANOTATE_ONLY, 0) for g in ok),
        "cds_deposited_only": sum(g.gs.counts.get(sources.CALL_DEPOSITED_ONLY, 0) for g in ok),
        "cds_filtered": sum(g.gs.counts.get("filtered", 0) for g in ok),
        "compound_cds": sum(g.gs.counts.get("deposited_compound_cds", 0) for g in ok),
        "start_shifted": sum(1 for g in ok for c in g.gs.cds if c.start_shifted),
    }
