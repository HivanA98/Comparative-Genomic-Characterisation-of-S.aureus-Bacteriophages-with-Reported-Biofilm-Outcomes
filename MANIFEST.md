# MANIFEST — J3 supplementary repository

*Comparative Genomic Characterisation of* Staphylococcus aureus *Bacteriophages with Reported Biofilm
Outcomes.* This repository is the supplementary code and data the article's Data Availability section
names. The article text is not deposited here; it is readable as the bioRxiv posting
doi:10.64898/2026.12.07.771902 (version 1, 8 December 2026) while it is prepared for submission to
*Memorias do Instituto Oswaldo Cruz*.

This file maps every table, figure and printed number of the article to the files in this repository
that produce or reproduce it, and states what is deliberately left out.

The repository was assembled by **copying** files from the authors' working folder. No data file and no
stage script was edited. Two kinds of change exist and are listed here so that nothing is silent:

1. `code/data_prep/merge_fna_viridic.py` lost two argparse defaults that pointed at folders on the
   authors' own machine; `-i` and `-o` are now required, as in `gb_to_fna.py` beside it. No other
   script was edited at all;
2. `README.md`, `ARCHITECTURE.md`, this file, `CITATION.cff`, `requirements.txt`,
   `Supplementary_Code_Documentation.docx` and the two `README.md` files under `analysis/` were written
   for the deposit.

File counts and sizes: section 5.

---

## 1. Article object → files

Paths are relative to the repository root. Every output file named below belongs to the run of
**7 December 2026**, which is the run the article reports.

| Article object | Produced by | Input | Output file(s) in this repository |
|---|---|---|---|
| **Table I** — published biofilm outcomes of the 15 phages | Literature extraction by the authors; not computed | the primary articles named in the table's own study column | `analysis/Tables/J3_TableI_biofilm_outcomes.csv` |
| **Table II** — genome characteristics (size, GC, CDS, tRNA, taxonomy, QC) | S1 | `Sources_Files/Input/AureusPhage/*/deposited/*.gb`; `results/result_aureus/Table1_AureusPhage.csv`, `trna_summary_AureusPhage.csv` | `analysis/Tables/J3_TableII_genome_characteristics.csv` |
| **Table III** — lysis and host-recognition modules (holin, RBP, endolysin, InterPro domains) | S2 + S4 + S5 + InterProScan 6 | `results/result_aureus/Table2_holin_rbp_AureusPhage.csv`, `endolysin_audit_AureusPhage.csv`, `rbp_audit_AureusPhage.csv`, `interpro_endolysin/*.tsv`, `interpro_rbp/*.tsv` | `analysis/Tables/J3_TableIII_lysis_and_host_recognition.csv` |
| **Table IV** — the same funnel on three annotation sources (deposited, Pharokka, Phold) | S2, run once per source inside one stage | `Sources_Files/Input/AureusPhage/*/{deposited,pharokka,phold}/` | `results/result_aureus/Table3_annotation_comparison_AureusPhage.csv`, `Table3_source_rbp_AureusPhage.csv` → `analysis/Tables/J3_TableIV_source_comparison.csv` |
| **Figure 1** — domain architecture of endolysin and RBP candidates | S4, S5, InterProScan 6; drawn in IBS 2.0 | `endolysin_audit_AureusPhage.csv`, `rbp_audit_AureusPhage.csv`, the two InterProScan 6 TSVs | `analysis/Figures_input/Fig1_domain_coordinates_curated.csv` (the 58 profile-match assignments drawn), `Fig1_domain_coordinates.csv` (all 253 assignments, every evidence class), `Fig1_J3_IBS2.json` (IBS 2.0 project); figure as printed: `analysis/Figures/Figure_1.tif` |
| **Figure 2** — VIRIDIC heatmap | VIRIDIC 1.1 (external, reads GenBank only) | `Sources_Files/Viridic_Fna/AureusPhage.fna` | `results/viridic_results/AureusPhage/04_VIRIDIC_out/Heatmap.PDF`, `sim_MA_genCol.csv`, `clusters.csv`; figure as printed: `analysis/Figures/Figure_2.tif` |
| **Figure 3** — TerL phylogeny, 13 records | S3 → MAFFT L-INS-i → IQ-TREE 3.1.4 → iTOL | `results/result_aureus/TerL_combined_AureusPhage.faa` | alignment `results/result_aureus/TerL_aligned_L-INS-i.fasta`; tree `results/iqtree_results/TerL_aureus.treefile` (= `analysis/Figures_input/Fig3_TerL.nwk`); support `analysis/Figures_input/Fig3_TerL_node_support.csv`; layers `analysis/Figures_input/iTOL/` (six files); figure as printed: `analysis/Figures/Figure_3.tif` |
| de novo tRNA counts quoted in the text and in Table II | S6 (tRNAscan-SE 2.0, external) | `results/result_aureus/trna_input_AureusPhage.fasta` | `results/result_aureus/trnascan_results_AureusPhage.txt`, `trna_detail_AureusPhage.csv`, `trna_summary_AureusPhage.csv` |
| the statement that no calibration level is claimed for the codon-usage and tRNA axis | S7 | `code/phage_characterization/profiles/AureusPhage.yaml`; a host genome folder (`Sources_Files/host_genomes/`, section 3) | `results/result_aureus/s7/A4_calibration_status.txt` (`UNCALIBRATED`; the anchor NC_023009 is not in the panel) |

### 1a. Which run the numbers come from

* **The data of this study are the run of 7 December 2026**, in `results/`. Manifest `run_utc` of S1:
  2026-12-07T06:05:11Z; InterProScan 6 jobs of 7 December; IQ-TREE under seed 949779
  (`results/iqtree_results/TerL_aureus.log`). This run has no provenance file, no stage log and no
  recorded engine fingerprint.
* **S1–S7 had been run once before, on 6 December 2026**, at engine commit `5635ec0` with code
  fingerprint `b57b96194b43`. That run is **not deposited**. Its outputs were compared file by file with
  the deposited ones: identical except the manifests' `run_utc` line, one reordered cell in
  `endolysin_audit_AureusPhage.csv` (row 97, OP940114.1), and `aragorn_trna_AureusPhage.txt`, which
  exists only in the earlier set and from which no reported number is taken. Because the outputs are
  identical, the engine of the reported run is taken to be the one of 6 December; that is an inference,
  not a record.
* **VIRIDIC was run on 25 November 2026 and repeated on 2 December 2026.** The deposited run is the
  repeat. `clusters.csv` and `sim_MA_genCol.csv` are byte-identical between the two.
* **InterProScan 6 was submitted on 2 December 2026 and again on 7 December 2026.** The deposited TSVs
  are those of 7 December. The two submissions returned the same rows (171 endolysin, 86 RBP) apart from
  the run-date column.
* **IQ-TREE was run on 2 December 2026 and on 7 December 2026.** The deposited search, and the one
  Figure 3 shows, is that of 7 December. The two searches share the alignment, the model, the topology
  and the branch lengths, and differ in the support values of the unresolved branches.

### 1b. Notes on individual objects

* **Table I is the one table that cannot be recomputed.** It was read out of the primary articles by
  the authors; no stage of the pipeline produces it. Its provenance is inside the table itself: the
  study column of `analysis/Tables/J3_TableI_biofilm_outcomes.csv` names the article every row came
  from, and those articles are cited in the reference list of the published text.
* **Figure 3's support labels.** `Fig3_TerL_node_support.csv` lists the five internal node labels as the
  treefile writes them: `0/40`, `100/100`, `81.1/67`, `0/49`, `0/53` (SH-aLRT / ultrafast bootstrap).
  These are the labels drawn in the figure and quoted in the article. Re-running IQ-TREE reproduces the
  topology and the branch lengths but not the support values of the unresolved branches, even with the
  seed; use the deposited files, not a re-run.
* **`colabfold_targets_AureusPhage.faa` is 0 bytes.** S5 selected no candidate for structure prediction.
  It is deposited as written, not truncated.
* **The 15 GenBank records appear twice**, in `Sources_Files/Genbank/` and in the `deposited/` folders of
  `Sources_Files/Input/AureusPhage/`. They were verified byte-identical. Both layouts are kept because
  `code/data_prep/` reads the first and the engine reads the second.
* **`merge_fna_viridic.py` now requires `-i` and `-o`.** As written it defaulted to two folders on the
  authors' own machine. The defaults were removed rather than repointed, because its input is the
  per-genome FASTA that `gb_to_fna.py` writes and that folder is an intermediate, not deposited. Both
  arguments are given explicitly in the command line in `README.md`, section 4, so the call a reader
  makes is unchanged. `gb_to_fna.py` already required both.
* **`code/phagecore/pipeline.py` quotes the authors' working folder** in the design note that records
  why the set-membership gate was made informational on 1 December 2026. It is a decision record, left
  as written; nothing reads that path.

---

## 2. Reading order for a referee

1. `README.md`, section 1 — what is in the release and which stage produced which object.
2. This file, section 1 — the object-to-file map.
3. `ARCHITECTURE.md`, sections 3 to 5 — the four-source input contract, what a negative result is allowed
   to mean, and why an InterPro verdict is joined by sequence digest rather than by accession.
4. `analysis/Tables/` and `analysis/Figures/` with their own `README.md` — the printed objects and how
   each was checked against the article.
5. `README.md`, section 5 — what was re-run and what it reproduced, and section 7, the limitations the
   authors state.

---

## 3. Deliberately left out

| Not deposited | Why |
|---|---|
| the article `.docx` and its figures as embedded | the article text is public as the bioRxiv posting; `analysis/Figures/` holds the three figures as printed, pixel-identical to the embedded images |
| the S1–S7 run of 6 December 2026 and its provenance file | superseded by the reported run, whose outputs are identical to it (section 1a); the engine commit and fingerprint it recorded are quoted in `README.md`, section 4 |
| the IQ-TREE searches of 25 November and 2 December 2026 | superseded; the article reports the 7 December search |
| the working files of the reported IQ-TREE search (`.bionj`, `.ckp.gz`, `.contree`, `.mldist`, `.model.gz`, `.splits.nex`, `.uniqueseq.phy`) | run scratch, not results: the checkpoint, the starting tree, the fitted model, the distance matrix, the split frequencies, the consensus tree and the collapsed alignment. The figure is drawn from `TerL_aureus.treefile`; `TerL_aureus.iqtree` and `TerL_aureus.log` carry the model selection, the command line and the seed, and are deposited |
| the VIRIDIC run of 25 November 2026 | superseded by the 2 December repeat, which is byte-identical in the files that matter |
| the InterProScan 6 submission of 2 December 2026 | superseded by the 7 December submission, which returned the same rows |
| supplementary tables as files | the article prints none and cites no Table S-number |
| the raw tool exports of the figures (IBS 2.0 SVG and 600 dpi TIFF, the VIRIDIC heatmap page, the iTOL export) | `analysis/Figures/` holds the published form of each and `analysis/Figures_input/` everything needed to redraw it |
| `phagecore/s10b_scaffold_rank.py` | belongs to stage S10, which was not used; no stage deposited here imports it (checked by re-importing the package without it) |
| the profiles of the other host species, and stages S8–S10 | not used in this study; they belong to the parent pipeline |
| the BLASTN intermediate of both VIRIDIC runs (`02_BlastN_out/`, 45 MB) | an intermediate, not a result: `00_viridic_master.R` regenerates it from `Sources_Files/Viridic_Fna/AureusPhage.fna`, and the files the article uses (`03_calculations_out/`, `04_VIRIDIC_out/`) are deposited |
| the scripts that edited the manuscript `.docx` (11 files) | manuscript production, not analysis: they alter a document that is not deposited and no number in the article depends on them |
| the check of the numbered reference list against the author-date list it was converted from, and that list itself | a manuscript-formatting check, not a data check; its result is stated in `README.md`, section 7 |
| the comparison of the reported run against the superseded runs | the runs it compares against are not deposited, so the script cannot run here; its result is stated in `README.md`, section 7 |
| the project change log and its notes | development records, not data; the decisions that bear on the results are stated in `README.md` and `ARCHITECTURE.md` |

---

## 4. Open points

* **The engine commit and fingerprint of the reported run were not recorded.** They are inferred from
  byte-identical outputs with the preceding run (section 1a).
* **No output records the MAFFT command line or build.** The article states a local run of v7.526;
  `README.md`, section 4, sets out what is evidence and what is a hint.
* **The InterPro point release is not recorded.** The TSVs carry member-database names and the analysis
  date, no release number.
* **No output records which host assembly files S7 read.** Six are deposited in
  `Sources_Files/host_genomes/`; the calibration status file names the folder only. No number in the
  article comes from S7.
* **Two of the six host assemblies are the same genome** under its GenBank and RefSeq accessions
  (`GCA_002310435.gbff`, `GCF_002310435.gbff`).
* **`[Zenodo DOI]` in the article's Data Availability** is filled once this record is published.
* **Phynteny's version is not recorded.**

---

## 5. File counts

| Folder | Files | Size |
|---|---|---|
| `Sources_Files/Genbank/` | 15 | 3.9 MB |
| `Sources_Files/Input/AureusPhage/` | 60 (15 genomes × 4 sources) | 6.1 MB |
| `Sources_Files/Viridic_Fna/` | 1 | 1.9 MB |
| `Sources_Files/host_genomes/` | 6 | 42 MB |
| `results/result_aureus/` | 26 + 2 InterPro TSVs + 5 in `s7/` | 4.3 MB |
| `results/iqtree_results/` | 3 | 60 KB |
| `results/viridic_results/AureusPhage/` | 20 | 587 KB |
| `analysis/Figures/` | 3 TIFF + README | 2.6 MB |
| `analysis/Figures_input/` | 5 + 6 in `iTOL/` | 201 KB |
| `analysis/Tables/` | 4 CSV + README | 32 KB |
| `code/` | 7 stage scripts (S1–S7) | 160 KB |
| `code/phagecore/` | 18 | 432 KB |
| `code/phage_characterization/` | 2 (profile, panel) | 20 KB |
| `code/data_prep/` | 2 | 20 KB |

| repository root | 6 documents + `requirements.txt`, `.gitattributes`, `.gitignore` | 162 KB |

One folder accounts for most of the size: `Sources_Files/host_genomes/` (42 MB, two thirds of the
archive). No number in the article comes from it; it is deposited because it is the only surviving copy
of the S7 host reference, with the caveat in section 4 that the output files do not record which of the
six assemblies the run actually read.

The 45 MB BLASTN intermediate of the VIRIDIC run (`02_BlastN_out/`) was removed before this archive was
cut. It is an intermediate of the alignment step, not a result; `00_viridic_master.R` writes it again
from the deposited FASTA, and the two files the article reports from (`clusters.csv` and
`sim_MA_genCol.csv` in `04_VIRIDIC_out/`) are deposited.
