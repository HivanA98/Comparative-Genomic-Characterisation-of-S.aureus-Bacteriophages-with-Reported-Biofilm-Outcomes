#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
gb_to_fna.py — convert a GenBank phage set into ONE nucleotide FASTA per genome.

WHY THIS EXISTS
    DepoScope takes a NUCLEOTIDE genome FASTA (.fna) and calls its own ORFs with
    PHANOTATE. The pipeline's own FASTA outputs are PROTEIN (.faa: rbp_candidates,
    endolysin_candidates, rbp_submit), and S6's nucleotide FASTA is a single
    CONCATENATED multi-record file. DepoScope rejects multi-record input
    ("Input fasta file must contain a single sequence"), so neither is usable.
    This writes exactly what DepoScope needs: one single-record .fna per genome.

USAGE
    DepoScope (wants .fna, matched by run_deposcope.sh):
        python gb_to_fna.py -i GenBank\\AeruginosaPhage -o data\\phages\\AeruginosaPhage

    Pharokka (wants .fasta -> use --ext fasta so any Pharokka glob script sees them;
    the FASTA CONTENT is identical either way, Pharokka reads by format not extension):
        python gb_to_fna.py -i GenBank\\AnthracisPhage -o pharokka_input\\AnthracisPhage --ext fasta

    Then, from the docker folder:
    docker compose run --rm deposcope bash /workspace/scripts/run_deposcope.sh AeruginosaPhage aeruginosa

NOTES
    * One record per output file. A GenBank file holding several records (rare for
      phages, normal for hosts) is split into <stem>__<accession>.fna.
    * The FASTA header is the accession only — clean, no spaces/pipes — so the
      DepoScope output filename and the S5 --deposcope match stay unambiguous.
    * Existing files are skipped unless --force, so a re-run is cheap.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from Bio import SeqIO

GENBANK_SUFFIXES = (".gb", ".gbk", ".gbff", ".genbank", ".gbf")
LINE = 70


def convert(in_dir: Path, out_dir: Path, force: bool = False, ext: str = "fna") -> tuple[int, int, int]:
    files = sorted(f for f in in_dir.iterdir()
                   if f.is_file() and f.suffix.lower() in GENBANK_SUFFIXES)
    if not files:
        print(f"ERROR: no GenBank files in {in_dir}", file=sys.stderr)
        sys.exit(1)
    out_dir.mkdir(parents=True, exist_ok=True)

    written = skipped = failed = 0
    for f in files:
        try:
            records = list(SeqIO.parse(str(f), "genbank"))
        except Exception as exc:
            print(f"  [FAIL] {f.name}: {exc}", file=sys.stderr)
            failed += 1
            continue
        if not records:
            print(f"  [FAIL] {f.name}: no records", file=sys.stderr)
            failed += 1
            continue

        multi = len(records) > 1
        for rec in records:
            seq = str(rec.seq).upper()
            if not seq or set(seq) <= {"N"}:
                print(f"  [FAIL] {f.name} ({rec.id}): empty sequence", file=sys.stderr)
                failed += 1
                continue
            stem = f"{f.stem}__{rec.id}" if multi else f.stem
            out = out_dir / f"{stem}.{ext}"
            if out.exists() and not force:
                skipped += 1
                continue
            with open(out, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(f">{rec.id}\n")
                for i in range(0, len(seq), LINE):
                    fh.write(seq[i:i + LINE] + "\n")
            written += 1

    return written, skipped, failed


def main() -> None:
    p = argparse.ArgumentParser(
        description="GenBank -> one single-record nucleotide FASTA per genome (DepoScope input).")
    p.add_argument("-i", "--input-dir", type=Path, required=True,
                   help="folder of GenBank files, e.g. GenBank\\AeruginosaPhage")
    p.add_argument("-o", "--output-dir", type=Path, required=True,
                   help="destination for the .fna files, e.g. data\\phages\\AeruginosaPhage")
    p.add_argument("--force", action="store_true", help="overwrite existing files")
    p.add_argument("--ext", default="fna", choices=["fna", "fasta", "fa"],
                   help="output extension (default fna, for DepoScope). Use "
                        "'fasta' for Pharokka or any tool/script that globs input "
                        "by that extension — the FASTA content written is IDENTICAL, "
                        "only the file name changes.")
    a = p.parse_args()

    if not a.input_dir.is_dir():
        print(f"ERROR: not a directory: {a.input_dir}", file=sys.stderr)
        sys.exit(1)

    w, s, f = convert(a.input_dir, a.output_dir, a.force, a.ext)
    print(f"gb_to_fna: {w} written, {s} skipped (already present), {f} failed -> {a.output_dir}")
    if w == 0 and s == 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
