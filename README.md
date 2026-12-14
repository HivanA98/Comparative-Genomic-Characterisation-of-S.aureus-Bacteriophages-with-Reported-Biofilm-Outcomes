# Supplementary Code and Data — *Comparative Genomic Characterisation of* Staphylococcus aureus *Bacteriophages with Reported Biofilm Outcomes*

**Phage Characterization Toolkit v5.2 — *Staphylococcus aureus* release**

**Associated article:**
> Febrianti IA, Hasugian IA. Comparative genomic characterisation of *Staphylococcus aureus* bacteriophages with reported biofilm outcomes. bioRxiv 2026.12.07.771902 [Preprint]. 8 December 2026. doi: [10.64898/2026.12.07.771902](https://doi.org/10.64898/2026.12.07.771902)
>
> Intania Araminta Febrianti (Biology Study Program, Faculty of Science and Technology, Universitas
> Terbuka, Tangerang Selatan, Indonesia); Ivan Armadi Hasugian (Master’s Program in Biotechnology,
> Graduate Faculty, Universitas Jember, Jember, Indonesia; corresponding author,
> https://orcid.org/0009-0006-7501-891X).
>
> The article is under preparation for submission to *Memorias do Instituto Oswaldo Cruz*. Until it
> appears there, the version of record for the text is the bioRxiv posting cited above.

**Source repository:** https://github.com/HivanA98/Comparative-Genomic-Characterisation-of-S.-aureus-Bacteriophages-with-Reported-Biofilm-Outcomes
— the repository this archive was cut from, named together with the Zenodo DOI in the article's Data
Availability section.

This archive holds the code, the input genome records with the annotation output of each source, the
InterProScan 6 results, the S1–S7 stage outputs, the phylogeny and VIRIDIC outputs, and the figure and
table inputs behind the printed tables and figures. The previous study's archive (release v3.2.3,
DOI 10.5281/zenodo.21988477) is a separate record; nothing in it is repeated here.

This archive exists to satisfy the article's Data Availability requirement: it is the record the
article points a reader to for every number it prints. The article text is not deposited here, and the
previous archive was deposited on the same basis — code and data only. Everything in this archive is
released under the GNU GPL v3 or later; see `LICENSE`.

---

## 1. Scope of this release

The toolkit is **one shared engine (`phagecore`) plus a host profile**. The analysis code is
host-neutral; everything specific to a bacterial host lives in a YAML profile. Every stage that depends
on host biology requires `--profile` and stops with an error if it is not given.

**This deposit contains the *Staphylococcus aureus* profile only** (`AureusPhage.yaml`). The profiles
of the other host species belong to the parent pipeline, are not used in this study and are not part of
this release. Stages S8–S10 of the development pipeline were not used and are not deposited. The 15
records analysed here are a declared subset of a larger *S. aureus* arm of the same pipeline
(`code/phage_characterization/panels/AureusPhage.accessions` declares 117 accessions, of which 15 are
present); they were not processed as an independent dataset.

| Stage | Script | Manuscript output |
|---|---|---|
| S1 | `S1_genome_statistics.py` | **Table II** — size, GC, CDS, tRNA, taxonomy, QC |
| S2 | `S2_holin_rbp_annotation.py` | **Table III** (holin and RBP columns), **Table IV** |
| S3 | `S3_terl_extractor.py` | **Figure 3** — TerL multi-FASTA for alignment |
| S4 | `S4_endolysin_extractor.py` | **Table III** (endolysin columns) |
| S5 | `S5_rbp_extractor.py` | **Figure 1** (RBP candidates and their domains), Table III (RBP domain column) |
| S6 | `S6_tRNA_analyzer.py` | de novo tRNA counts reported next to the deposited counts (Table II) |
| S7 | `S7_codon_trna_coverage.py` | calibration label only: `results/result_aureus/s7/A4_calibration_status.txt` supports the statement that no calibration level is claimed |

Table I (published biofilm outcomes) is extracted from the literature by the authors, not computed.
Figure 2 comes from VIRIDIC. Phynteny output is deposited as the fourth input source and is read as the
residual resolver; it is not a fourth annotation arm.

**The article has no supplementary tables.** It prints four tables (I–IV) and three figures, and cites no
Table S-number.

---

## 2. Requirements

| Dependency | Version used | Notes |
|---|---|---|
| Python | 3.10.9 | `>= 3.10` required |
| Biopython | 1.88 | all stages |
| pandas | 2.3.3 | S1–S7 |
| PyYAML | 6.0.3 | profile loading |
| Pharokka | 1.10.1 | re-annotation (input already deposited) |
| Phold | 1.3.0 | re-annotation (input already deposited) |
| Phynteny | not recorded | residual annotation (input already deposited); no version string appears in `phynteny.tsv` or anywhere else in its output |
| InterProScan 6 | EBI web service, job identifiers in section 4 | InterPro point release not recorded |
| MAFFT | version 7, strategy L-INS-i | the manuscript states a local run of v7.526 on 7 December 2026; no output records the command line or the build. See section 4, Figure 3 |
| IQ-TREE | 3.1.4 (Windows, 64-bit) | `iqtree3.exe` |
| VIRIDIC | stand-alone CLI, repository commit `d7db803` (19 October 2023); Docker image `phage-pipeline-viridic:v1`; BLAST+ `blastn` 2.17.0+ | `00_viridic_master.R` |
| tRNAscan-SE | 2.0 | external run; its raw output is deposited |
| IBS 2.0, iTOL | web servers (iTOL accessed 13 December 2026) | no version number recorded for iTOL |

```
pip install -r requirements.txt
```

`requirements.txt` was derived from the imports of the deposited code, not from `pip freeze`.
`matplotlib` is not imported by any deposited script and is not listed.

**Windows path length.** Some input files sit five folders deep (for example
`Sources_Files/Input/AureusPhage/<genome>/pharokka/<genome>_cds_final_merged_output.tsv`). With a long
extraction folder the total path exceeds 260 characters and the engine fails with `FileNotFoundError`.
This was observed with this repository's own folder name. Extract or clone into a short path such as
`C:\j3\`, or enable long paths in Windows.

---

## 3. Contents

```
README.md, ARCHITECTURE.md, MANIFEST.md, Supplementary_Code_Documentation.docx,
CITATION.cff, LICENSE, requirements.txt

Sources_Files/Genbank/            the 15 deposited GenBank records, one file per genome
Sources_Files/Input/AureusPhage/  the same 15 genomes as the four-source input contract:
                                  <genome>/{deposited,pharokka,phold,phynteny}/
Sources_Files/Viridic_Fna/        AureusPhage.fna, the VIRIDIC input (15 records in one file)
Sources_Files/host_genomes/       six S. aureus assemblies, the host reference of S7 (section 6)

results/result_aureus/            S1-S7 outputs and InterProScan 6 results of 7 December 2026:
                                  THE DATA OF THIS STUDY
results/iqtree_results/           IQ-TREE output of 7 December 2026 (the tree of Figure 3)
results/viridic_results/AureusPhage/
                                  the VIRIDIC run: BLAST database, calculations and
                                  04_VIRIDIC_out (matrix, clusters, heatmap). The 45 MB BLASTN
                                  intermediate is not deposited (section 4, Figure 2)

analysis/Figures/                 the three figures as printed, 300 dpi TIFF
analysis/Figures_input/           Newick and node support of the 7 December tree, the domain
                                  coordinate tables, the IBS 2.0 project, the six iTOL
                                  annotation files
analysis/Tables/                  the CSV behind each printed table (Tables I-IV)

code/                             the stage scripts S1-S7
code/phagecore/                   the shared engine, 18 modules
code/phage_characterization/      the AureusPhage profile and the panel declaration
code/data_prep/                   GenBank -> FASTA -> merged FASTA for VIRIDIC
```

`Sources_Files/Input/` keeps the sub-folder name `Input` because the engine's manifests, logs and the
profile refer to it; the `source_file` columns of the deposited manifests therefore read
`Input\AureusPhage\...`. One genome per folder; every genome folder carries all four sources. The 15
records in `Sources_Files/Genbank/` and the 15 files in the `deposited/` folders are the same records
(verified byte-identical), kept in both places because the engine reads the second layout and
`code/data_prep/` reads the first.

---

## 4. Reproducing the results

Commands are written for Windows Command Prompt, matching the pipeline's own CLI record. **Engine
commands are run from the `code\` folder**, because `phagecore` reads the panel declaration from
`code\phage_characterization\panels\`. Builders are run from the repository root.

**Which data are used.** All data of this study are the run of **7 December 2026**
(manifest `run_utc` 2026-12-07T06:05–06:31Z): S1–S7 outputs and InterProScan 6 results in
`results/result_aureus/`, the IQ-TREE search in `results/iqtree_results/`. S1–S7 had been run once
before, on **6 December 2026** (`run_utc` 2026-12-06T08:08–08:09Z). The two result sets were compared
file by file: they are byte-identical except the manifests (the `run_utc` line only),
`endolysin_audit_AureusPhage.csv` line 97 (OP940114.1 / vB_SauM_VL10: the same InterPro domain names in
a different order inside one cell), and `aragorn_trna_AureusPhage.txt`, which exists only in the
6 December set and from which no reported number is taken. The earlier run is not deposited.

**Engine identity.** The 6 December run wrote a provenance file recording engine commit `5635ec0`,
code fingerprint `b57b96194b43` (30 files), calibration `eed803cabbf7` and tests fingerprint
`e4359de12c70`; the engine change log records the tests fingerprint as `ad542f0122c4` instead (the two
records disagree and which is right is not known). That provenance file belongs to the earlier run and
is not deposited here; the commit and the fingerprint are quoted in the manuscript's Methods. The
7 December run itself has no provenance file, stage log or recorded engine fingerprint; that the engine
was the one of the 6 December run is inferred from the identical outputs, not recorded. The fingerprint
is the label assigned to the J3 mirror of the engine as it stood on 6 December 2026, not a value that
can be recomputed from any tree today (measured: commit `5635ec0` gives `9c90287057b1`; the working copy
at deposit gives `f002df5e4771`). Quote it with its label and date. The engine reports its own version
string as `phagecore 3.0.0` in manifests; the release label "V.5.2" is the authors' own.

In the working folder these commands were run as `--sources "Input\AureusPhage"` with outputs in
`results\result_aureus\`; the paths below differ from the originals only by the folder prefix.

### Table II — genome characteristics (S1)

```
python S1_genome_statistics.py --sources "..\Sources_Files\Input\AureusPhage" --profile phage_characterization\profiles\AureusPhage.yaml -o ..\results\result_aureus\Table1_AureusPhage.csv --manifest ..\results\result_aureus\manifest_s1.csv
```

Class, family and subfamily are read from `record.annotations["taxonomy"]` by ICTV rank suffix.
Taxonomy that NCBI leaves unplaced is recorded as *Unassigned* and flagged rather than left blank.
The printed table is `analysis/Tables/J3_TableII_genome_characteristics.csv`. Every column of it is
taken from `Table1_AureusPhage.csv` and `trna_summary_AureusPhage.csv` in `results/result_aureus/`; the
mapping column by column is in `MANIFEST.md`, section 1.

### Tables III and IV — holin, RBP and endolysin under three annotation sources (S2, S4, S5)

```
python S2_holin_rbp_annotation.py --sources "..\Sources_Files\Input\AureusPhage" --profile phage_characterization\profiles\AureusPhage.yaml -o ..\results\result_aureus\Table2_holin_rbp_AureusPhage.csv --manifest ..\results\result_aureus\manifest_s2.csv
```

Holin and RBP presence are called from the wording of the CDS `product` qualifier, using the keyword sets
in the profile; each positive call carries the matched string. This is text matching, not domain
assignment. `Table3_annotation_comparison_AureusPhage.csv` and `Table3_source_rbp_AureusPhage.csv` are
written by the same stage: the identical funnel run separately on the product names of the deposited
record, of Pharokka and of Phold, so that the annotation source is the only variable.

**Reason codes.** Every negative call carries one. Two are used: `below_detection_vocabulary` (the
source named CDS and none matched the keyword set) and `absent_in_annotation_source` (the source called
no CDS for the genome at all, as for the deposited records of vB_SauM-A, -C and -D). The code
`genuinely_absent` exists in the engine but is never emitted for a keyword comparison, because a
product-name scan of one source can show that a source did not *name* a feature, not that the feature is
not in the genome.

Endolysin candidates, in two passes around the InterProScan 6 submission:

```
python S4_endolysin_extractor.py --sources "..\Sources_Files\Input\AureusPhage" --profile phage_characterization\profiles\AureusPhage.yaml -o ..\results\result_aureus\endolysin_candidates_AureusPhage.faa --output-unique ..\results\result_aureus\endolysin_unique_AureusPhage.faa --csv ..\results\result_aureus\endolysin_audit_AureusPhage.csv --pharokka-triage ..\results\result_aureus\pharokka_triage_AureusPhage.csv --manifest ..\results\result_aureus\manifest_s4.csv
```

Submit `endolysin_unique_AureusPhage.faa` to InterProScan 6 and save the result in
`results\result_aureus\interpro_endolysin\`, then rerun the same command with
`--interpro ..\results\result_aureus\interpro_endolysin` added before `--manifest`.

RBP candidates, S5, again in two passes:

```
python S5_rbp_extractor.py --sources "..\Sources_Files\Input\AureusPhage" --profile phage_characterization\profiles\AureusPhage.yaml --output ..\results\result_aureus\rbp_candidates_AureusPhage.faa --csv ..\results\result_aureus\rbp_audit_AureusPhage.csv --min-length 80 --interpro-ready ..\results\result_aureus\rbp_submit_AureusPhage.faa
```

```
python S5_rbp_extractor.py --sources "..\Sources_Files\Input\AureusPhage" --profile phage_characterization\profiles\AureusPhage.yaml --output ..\results\result_aureus\rbp_candidates_AureusPhage.faa --csv ..\results\result_aureus\rbp_audit_AureusPhage.csv --interpro ..\results\result_aureus\interpro_rbp --rbp-triage ..\results\result_aureus\rbp_triage_AureusPhage.csv --colabfold-targets ..\results\result_aureus\colabfold_targets_AureusPhage.faa
```

**InterProScan 6** was run through the EBI web service; the TSV of each submission is deposited unedited.

| Submission | Endolysin | RBP |
|---|---|---|
| 7 December 2026 | `iprscan6-R20261207-060618-0405-90320574-p1m` (`results/result_aureus/interpro_endolysin/`) | `iprscan6-R20261207-060633-0235-26294878-p1m` (`results/result_aureus/interpro_rbp/`) |

The same sequences had been submitted once before, on 2 December 2026
(`iprscan6-R20261202-091831-0945-98958464-p1m` and `iprscan6-R20261202-091839-0465-37949585-p1m`); the
two submissions returned the same rows (171 endolysin, 86 RBP) apart from the run-date column. The
earlier TSVs are not deposited. **The InterPro release (point version) is not recorded**: the TSVs carry
member-database names and the analysis date, no release number. The manuscript states "InterProScan 6"
and cites Blum et al. 2025.

**InterProScan returns two classes of evidence.** A *profile match* (Pfam, PROSITE, CATH-Gene3D,
SUPERFAMILY and similar) and a neural prediction labelled `InterPro-N`; in the latter, column 9 is a
probability, not an E-value. All 58 domain assignments drawn in Figure 1 are profile matches; no neural
prediction was drawn.

**A verdict belongs to the sequence, not to the accession.** Identical protein sequences are submitted
once, and the verdict is joined to every copy by the MD5 digest of the sequence. Four of the 13 RBP
proteins therefore obtain their tower domain through an identical sequence submitted under another
accession, not through an InterPro row carrying their own accession.

### Figure 2 — VIRIDIC

The input FASTA was produced from the deposited records:

```
python code\data_prep\gb_to_fna.py -i Sources_Files\Genbank -o <folder for the per-genome .fna files>
python code\data_prep\merge_fna_viridic.py -i <folder of .fna sub-folders> -o Sources_Files\Viridic_Fna
```

(`merge_fna_viridic.py` expects one sub-folder per set, here `AureusPhage`.) VIRIDIC 1.1 was run as the
stand-alone command-line version inside the Docker image `phage-pipeline-viridic:v1`:

```
docker compose run --rm viridic find /opt/VIRIDIC -name 00_viridic_master.R -execdir Rscript 00_viridic_master.R projdir=/workspace/results/viridic_merged/AureusPhage in=/workspace/data/ViridicMergerd/AureusPhage.fna ncor=6 ";"
```

The two `/workspace/...` paths are the container's own paths as the run used them; in this archive the
input is `Sources_Files/Viridic_Fna/AureusPhage.fna` and the output tree is
`results/viridic_results/AureusPhage/`.

Default BLASTN parameter set; species threshold 95 %, genus threshold 70 %. Run on 25 November 2026 and
repeated on 2 December 2026 from an empty output directory; `clusters.csv` and `sim_MA_genCol.csv` are
byte-identical between the two runs. The deposited run is the repeat. Figure 2 is
`04_VIRIDIC_out/Heatmap.PDF`, rasterised and cropped to the journal's column width by the authors, not
redrawn.

**VIRIDIC is independent of S1–S7.** It reads the GenBank records only; no stage output enters it and no
VIRIDIC output enters a stage.

**`02_BlastN_out/` is not deposited.** The 45 MB `ALL_genomes_blastn_out.txt` and its (empty) log are the
intermediate of the all-against-all BLASTN step, not a result. Re-running the command above writes them
again from `Sources_Files/Viridic_Fna/AureusPhage.fna`; the BLAST database (`01_BlastDB/`), the
similarity table (`03_calculations_out/`) and the VIRIDIC output the article reports from
(`04_VIRIDIC_out/`) are all deposited, so the numbers can be checked without re-running the step.

### Figure 3 — TerL phylogeny (S3, MAFFT, IQ-TREE, iTOL)

```
python S3_terl_extractor.py --sources "..\Sources_Files\Input\AureusPhage" --profile phage_characterization\profiles\AureusPhage.yaml -o ..\results\result_aureus\TerL_combined_AureusPhage.faa
```

S3 recovered a TerL from 13 of the 15 records; vB_SauP-436A1 (MN150710.1) and vB_SauP-INT105 (PZ019817.1)
carry no CDS annotated as a terminase. Alignment: MAFFT version 7, strategy L-INS-i; the input is
`TerL_combined_AureusPhage.faa` and the alignment is `TerL_aligned_L-INS-i.fasta`, MD5
`0e38f8fa72fc91da406e82ddcabf85cc`. **No output file records the MAFFT command line or the exact build.**
The manuscript states a local run of MAFFT v7.526 on 7 December 2026; the documentation inside
`S3_terl_extractor.py` describes the MAFFT web server with L-INS-i and "no local MAFFT installation
required". A Windows MAFFT installation, version string `v7.526 (2024/Apr/26)`, exists on the authors'
machine, and the IQ-TREE log reads the alignment from a folder named `Mafft`; both are consistent with a
local run, but no output ties the alignment to that build, so they are hints, not a record. Tree:

```
iqtree3.exe -s TerL_aligned_L-INS-i.fasta --prefix TerL_aureus -B 1000 -alrt 1000 -T AUTO
```

IQ-TREE 3.1.4; ModelFinder selected Q.YEAST; 1,000 ultrafast bootstrap replicates and 1,000 SH-aLRT
replicates; no outgroup, so the tree is unrooted. The search was run on 7 December 2026 under random
number seed **949779**, recorded in `results/iqtree_results/TerL_aureus.log`. The six iTOL annotation
files in `analysis/Figures_input/iTOL/` carry the genus cluster, the endolysin architecture, the lysK
intron, the RBP call before and after the change of annotation source, the genome size and the tip
labels; each value in them comes from `analysis/Tables/` and from `04_VIRIDIC_out/clusters.csv`. The
tree was drawn with the iTOL web server on **13 December 2026**.

`analysis/Figures_input/Fig3_TerL.nwk` is the tree Figure 3 shows: byte-identical to
`results/iqtree_results/TerL_aureus.treefile` apart from the line ending. The five internal node labels
it carries — `0/40`, `100/100`, `81.1/67`, `0/49`, `0/53` (SH-aLRT / ultrafast bootstrap) — are the
labels printed in Figure 3 and quoted in the manuscript, and are tabulated in
`Fig3_TerL_node_support.csv`.

**Re-running IQ-TREE does not give back the same support values, even with the seed.** The same command
was re-run on the deposited alignment with a fixed seed: the model, the topology and the branch lengths
were reproduced, but the support labels of the unresolved branches were not. Across the runs available
during this work the unresolved nodes ranged from 0/40 to 0/57 while 100/100 stayed 100/100. A reader who
wants the values of the published figure should use the deposited files of this search, not re-run it.

### Figure 1 — domain architecture (S4, S5, InterProScan 6, IBS 2.0)

The residue coordinates of the 58 profile-match assignments are in
`analysis/Figures_input/Fig1_domain_coordinates_curated.csv`, derived from the two audit tables
(`endolysin_audit_AureusPhage.csv`, `rbp_audit_AureusPhage.csv`) and the two InterProScan 6 TSVs in
`results/result_aureus/`; `Fig1_domain_coordinates.csv` holds all 253 assignments from which they were
selected, every evidence class included. The figure was drawn in IBS 2.0 from these coordinates; the
project file is `analysis/Figures_input/Fig1_J3_IBS2.json`.

### Table I — published biofilm outcomes

Not computed. The table was assembled by the authors from the primary articles listed in its own study
column; each row cites the article it came from. The CSV is
`analysis/Tables/J3_TableI_biofilm_outcomes.csv`.

### What this archive does not contain

The scripts that assembled the four printed table CSVs and the figure input files from the stage
outputs, and the scripts that checked the article's printed numbers against them, are **not** deposited.
They are manuscript-preparation tools, not part of the S1–S7 analysis: they read stage outputs and write
presentation files, and nothing in `results/` depends on them. What they produced is deposited — the
four CSVs in `analysis/Tables/`, the coordinate tables, the Newick file, the node-support table and the
six iTOL files in `analysis/Figures_input/` — and `MANIFEST.md`, section 1, maps each of those files
back to the stage outputs it was derived from, column by column. Section 5 of this file states what each
of those checks found when it was last run.

---

## 5. What was tested

* **S1–S6 rerun from the deposited code and inputs.** S1, S2, S3, S4 (both passes), S5 (both passes) and
  S6 (both passes, reading the deposited tRNAscan-SE output) were run into an empty folder with the
  deposited InterProScan 6 TSVs. All **24 output files** that the commands produce were identical to the
  files in `results/result_aureus/` after two normalisations: the run timestamp in the manifests and the
  folder prefix in the `source_file` columns. The engine at commit `5635ec0` produced the same 24 files.
  Two inputs of this chain are external and are deposited as outputs, not re-derived: the MAFFT alignment
  and the tRNAscan-SE raw output.
* **The presentation files were rebuilt from the deposited stage outputs.** On 14 December 2026 the
  scripts that originally produced them (not deposited; see section 4) were re-run on a copy of this
  repository placed in a short path, reading only files that are in this archive. Measured against the
  deposited copies:
  * the four printed table CSVs in `analysis/Tables/` — **byte-identical**;
  * `Fig1_domain_coordinates_curated.csv`, the 58 assignments drawn in Figure 1 — **byte-identical**;
  * `Fig3_TerL.nwk` and `Fig3_TerL_node_support.csv` — identical content; the deposited copies carry LF
    line endings and the rebuilt ones CR LF;
  * `Fig1_domain_coordinates.csv` — the same 253 rows with one row in a different position (the
    OP940114.1 InterPro order sensitivity described below);
  * the six iTOL annotation files — the same lines with two of them swapped in position
    (`MN539738.1_vB_SauM_D` and `NC_047720.1_ISP` tie on the sort key of
    `Fig4_genome_order.txt`). iTOL reads these files keyed by tip label, so the figure is unaffected.

  The tie above is broken by a genome order file that belongs to a figure dropped from the article; it
  is not deposited and no printed value depends on it.
* **VIRIDIC input.** `gb_to_fna.py` followed by `merge_fna_viridic.py` on the 15 deposited records
  regenerated `Sources_Files/Viridic_Fna/AureusPhage.fna` byte for byte.
* **Figures as printed.** The three TIFF files in `analysis/Figures/` were compared pixel by pixel with
  the three images embedded in the manuscript file: identical, including Figure 3 after it was redrawn on
  13 December 2026.
* **Repeat runs.** Every file of the 6 December S1–S7 run was compared with the same-named file of the
  7 December run (section 4), and the two VIRIDIC runs and the two InterProScan submissions were compared
  in the same way. The differences found are listed in section 4 and section 7.
* **The article's printed numbers were checked against these files.** Every checkable number and
  statement of the article was re-derived from the deposited outputs: **81 checks, 0 failed**, on
  14 December 2026. The two scripts that perform those checks read the manuscript `.docx` and are
  manuscript-preparation tools, so they are not deposited.
* **Reference list.** The 40 numbered references of the article were checked entry by entry against the
  author-date list they were converted from: 15 checks, none failed, on 14 December 2026. The script and
  that list are manuscript-preparation files and are not deposited.
* **Run provenance.** The reported run was compared with the superseded runs of 25 November and
  2 December 2026: 50 checks, none failed, on 13 December 2026 in the working folder. Those runs are not
  deposited, so neither is the script.
* **Not tested:** re-running InterProScan, VIRIDIC, MAFFT or tRNAscan-SE, and the S7 stage.

---

## 6. The profile and the host reference

`code/phage_characterization/profiles/AureusPhage.yaml` carries every host-specific value used by the
analysis and is deposited in full, so that each call is auditable: the QC plausibility envelope, the
annotation vocabulary (holin, RBP and lysis keywords, VAPH markers, a precision denylist), the endolysin
length windows, and `known_cases`, the curated registry of loci where the deposited annotation alone
gives the wrong endolysin answer (for example the intron-split *lysK* of MN047438). The QC bounds were
derived empirically from a wider calibration set of *S. aureus* phage genomes, not from these 15 records.

**The calibration anchor (NC_023009) is not among the 15 records.** The pipeline therefore reports the
codon-usage and tRNA axis as uncalibrated for this subset
(`results/result_aureus/s7/A4_calibration_status.txt`), and the manuscript claims no calibration level
for it.

**`Sources_Files/host_genomes/`** holds six *S. aureus* assemblies. S7 read its host reference from a
folder of such files, but **no output file records which files were read** — the calibration status file
names the folder only. The six deposited here are the assemblies kept for that purpose; the set is not
tied to the run by any record. No number in the manuscript or in any deposited table comes from S7: its
only contribution is the uncalibrated label quoted above. Two of the six (`GCA_002310435.gbff` and
`GCF_002310435.gbff`) are the GenBank and RefSeq copies of the same assembly.

---

## 7. Known limitations of this release

* **Annotation dependence.** S1–S5 extract and curate what the annotation contains; they are not
  independent gene callers. Table IV quantifies the dependence by running the same funnel on three
  sources. Of the 2,834 CDS reported across the panel, 1,577 received an informative product name
  (Phold 1,461; deposited records 116; Pharokka 0) and 1,257 were `hypothetical protein` in every source.
* **Detection vocabulary.** A call can be missed because a source used wording outside the keyword set;
  such negatives carry `below_detection_vocabulary`, never a statement of biological absence.
* **Row order in some audit files is not stable between runs.** In `endolysin_audit_AureusPhage.csv`
  (row 97, OP940114.1 / vB_SauM_VL10) the order of the domain names inside one InterPro cell differs
  between the two InterProScan submissions; the content is the same.
* **One empty output file.** `results/result_aureus/colabfold_targets_AureusPhage.faa` is 0 bytes: S5
  selected no candidate for structure prediction. It is deposited as written, not truncated.
* **The engine commit of the run that produced the data was not recorded** (section 4). It is inferred
  from byte-identical outputs with the preceding run, whose commit was recorded.
* **Genotype is not phenotype.** The pipeline establishes genomic capacity. Whether a module produces a
  given lytic or biofilm phenotype is a wet-lab readout outside its scope, and the comparison with the
  published biofilm outcomes in Table I is descriptive. No result in this archive supports using genomic
  features to predict the direction of a biofilm response.

---

## 8. Licence and citation

Code is released under the GNU General Public Licence v3.0 or later (`LICENSE`). Genome records are
reproduced from NCBI GenBank and remain subject to their original terms. Please cite the manuscript and
this archive by its Zenodo DOI `[Zenodo DOI — assigned on deposit]`.

---

## 9. References for the external tools

Blum M, Andreeva A, Florentino LC, Chuguransky SR, Grego T, et al. InterPro: the protein sequence classification resource in 2025. *Nucleic Acids Res*. 2025;53(D1):D444–56.

Bouras G, Nepal R, Houtak G, Psaltis AJ, Wormald PJ, Vreugde S. Pharokka: a fast scalable bacteriophage annotation tool. *Bioinformatics*. 2023;39(1):btac776.

Bouras G, Grigson SR, Mirdita M, Heinzinger M, Papudeshi B, Mallawaarachchi V, et al. Protein structure informed bacteriophage genome annotation with Phold. *Nucleic Acids Res*. 2026;54(1):gkaf1448.

Chan PP, Lin BY, Mak AJ, Lowe TM. tRNAscan-SE 2.0: improved detection and functional classification of transfer RNA genes. *Nucleic Acids Res*. 2021;49(16):9077–96.

Cock PJA, Antao T, Chang JT, Chapman BA, Cox CJ, Dalke A, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*. 2009;25(11):1422–3.

Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS. UFBoot2: improving the ultrafast bootstrap approximation. *Mol Biol Evol*. 2018;35:518–22.

Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS. ModelFinder: fast model selection for accurate phylogenetic estimates. *Nat Methods*. 2017;14:587–9.

Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7: improvements in performance and usability. *Mol Biol Evol*. 2013;30(4):772–80.

Letunic I, Bork P. Interactive Tree of Life (iTOL) v6: recent updates to the phylogenetic tree display and annotation tool. *Nucleic Acids Res*. 2024;52(W1):W78–82.

Moraru C, Varsani A, Kropinski AM. VIRIDIC — a novel tool to calculate the intergenomic similarities of prokaryote-infecting viruses. *Viruses*. 2020;12(11):1268.

Wong TKF, Ly-Trong N, Ren H, et al. IQ-TREE 3: phylogenomic inference software using complex evolutionary models. *Mol Biol Evol*. 2026;msag117.

Xie Y, Li H, Luo X, Li H, Gao Q, Zhang L, et al. IBS 2.0: an upgraded illustrator for the visualization of biological sequences. *Nucleic Acids Res*. 2022;50(W1):W420–6.
