# ARCHITECTURE — Phage Characterization Toolkit, release V.5.2 (*Staphylococcus aureus*, J3 archive)

How the toolkit is layered, how a result is allowed to be a negative, and which inputs it reads. This
document describes the design of the code deposited in this archive; it is not a development roadmap.
It replaces the architecture note of the previous archive (v3.2.3, DOI 10.5281/zenodo.21988477). The
sections on the engine/profile split and the isolation contract carry over; sections 3–6 are new or
changed.

Two version labels appear and are not the same thing. "V.5.2" is the release label the authors assign to
this state of the pipeline. The engine's own version string, written into every manifest, is
`phagecore 3.0.0` (`code/phagecore/__init__.py`); it was not bumped with the release label. Cite the
engine by commit and fingerprint (section 8), not by that string.

---

## 1. One engine, a profile per host

The code analyses the **phage** genome; host biology supplies only configuration and curation. Parsing,
QC, deduplication, taxonomy, manifests and every detection mechanism are identical regardless of the host.
The toolkit is **one shared engine (`phagecore`) plus a host profile**, never forked codebases.

A profile carries two kinds of information:

- **CONFIG** — simple values: size, GC and CDS bounds, endolysin length windows, taxonomy overrides.
- **CONTENT** — authored curation: holin and receptor-binding vocabulary, precision denylists, marker
  lists, and `known_cases`, the registry of loci where the deposited annotation alone gives the wrong
  endolysin answer.

Universal invariants live once in the engine so they cannot drift between hosts (for example the CAT
Met/Ile2 ambiguity and pseudogene handling in S6, and the InterPro reconciliation logic in S5).

**This archive contains the *Staphylococcus aureus* profile only** (`code/phage_characterization/profiles/AureusPhage.yaml`).
`phagecore` is deposited as one package of 18 modules. `s10b_scaffold_rank.py`, which belongs to stage S10,
is the only module of the engine that is left out, because no stage used here imports it. `spanin.py`,
`lysinb.py` and `triage.py` are imported and do run (S4 imports all three, `lysis.py` imports the first two
and `rbp.py` the third), but no number they produce is printed in the manuscript: their outputs are
`spanin_audit_AureusPhage.csv`, `pharokka_triage_AureusPhage.csv` and `rbp_triage_AureusPhage.csv`, which are
deposited and reported nowhere.

---

## 2. The stages used here

| Tier | Scripts | Engine module | Profile |
|---|---|---|---|
| 1 — engine + profile | S1, S2, S4 | `phagecore` (`qc`, `lysis`, `reasons`, `source_audit`, `sources`, …) | `--profile` required |
| 2 — host-agnostic | S3 (TerL) | none: the terminase is universal | optional, not read |
| 3 — engine + profile | S5, S6, S7 | `phagecore.rbp`, `.trna`, `.codon`, `.interpro` | `--profile` required |

`load_profile(None)` raises: there is no silent default host. S7 additionally needs a host genome
(`--host`); six *S. aureus* assemblies are deposited in `Sources_Files/host_genomes/`, but no output file
records which of them the run read (README.md, section 6), and no manuscript number comes from S7.
Stages S8–S10 of the parent pipeline were not used, and neither was S4b
(`S4b_endolysin_domain_identity.py`), which measures domain-partitioned identity of endolysins: the
article reports endolysin architectures and lengths, not endolysin identity, so S4b produced nothing
here and is not deposited.

---

## 3. The four-source input contract

Every genome is read from up to four sources, kept in four folders
(`Sources_Files/Input/AureusPhage/<genome>/`):

| Folder | Content | Role |
|---|---|---|
| `deposited/` | the GenBank record | the submitter's annotation |
| `pharokka/` | Pharokka v1.10.1 `cds_final_merged_output.tsv` | re-annotation |
| `phold/` | Phold v1.3.0 `per_cds_predictions.tsv` | structure-informed re-annotation |
| `phynteny/` | Phynteny `phynteny.tsv` | PHROG-category prediction for what is still unknown |

The **merged** call used for Tables II and III takes the product name from the highest-precedence source
that has a *meaningful* one (Phold > Pharokka > deposited). A placeholder such as `hypothetical protein`
is not meaningful: an earlier version let it overwrite a better name from a lower-precedence source, and
the rule in `phagecore/sources.py` was written after that defect was found.

**Phynteny is not an annotation arm.** It is read as the fourth source and reports the residual it
resolves (a functional category for proteins with no name); it contributes no product name to the merged
call and does not appear as a column group in the per-source comparison. Table IV therefore compares three
sources: deposited, Pharokka, Phold. For this panel Phynteny categorised 1,772 CDS of the 15 genomes
(`Phynteny_status = read` for 15 of 15).

**Per-source arms.** Besides the merged call, S2 and S5 write the same detection funnel run separately on
each source (`Table3_annotation_comparison_AureusPhage.csv`, `Table3_source_rbp_AureusPhage.csv`). The
vocabulary and funnel are the same in every arm, so the annotation source is the only variable between
the three columns of Table IV. For three genomes (vB_SauM-A, -C, -D) the deposited record has no CDS
feature; the deposited arm cannot be evaluated for them and is reported as such, not as a negative.

**Compound-location CDS.** A deposited CDS whose location is a join (for example the intron-split *lysK*
of phage K, NC_005880.2) is counted but not translated by the merge. For endolysin calls this is
compensated by `known_cases` in the profile and by the Pharokka/Phold arms; the compensation was checked
for the 15 records of this panel. That check is recorded in the project change log, which is not part of
this archive; its outcome is visible in `results/result_aureus/endolysin_audit_AureusPhage.csv`.

---

## 4. A negative result carries a reason

Before the reason-code vocabulary existed, the pipeline wrote a bare "No" for four different situations.
`phagecore/reasons.py` defines the four states, and a negative call must carry one with its *basis*:

| Code | Meaning |
|---|---|
| `not_applicable_no_lysis_cassette` | the organism is outside the paradigm the module assumes |
| `below_detection_vocabulary` | the source named CDS and none matched the keyword set |
| `absent_in_annotation_source` | the source called no CDS at all for the genome |
| `genuinely_absent` | present in the source, checked, and not there; may be read as biology |

A keyword scan of the product names of **one** annotation source can show that the source did not *name*
a feature; it cannot show that the feature is not in the genome. For that reason a per-source keyword
comparison **never emits `genuinely_absent`**, for any module. In the 15 genomes of this study the codes
that occur are `below_detection_vocabulary` and `absent_in_annotation_source`. Each reason cell carries
its basis in words, for example `below_detection_vocabulary(694 labelled loci scanned across GB, Phk, Phd,
no Depolymerase keyword matched in any evaluated arm; absence is annotation-bounded)`.

The summary ("union") cell of each module has its own reason column. A union is computed only over the
arms that could be evaluated; if none could, the cell is left empty rather than written as "No". A
negative in this archive is therefore a statement about an annotation source, bounded by what that source
named, not a statement about biology; the manuscript's wording follows this.

---

## 5. A verdict belongs to the sequence, not to the accession

InterProScan is run once per distinct protein sequence (`endolysin_unique_AureusPhage.faa`,
`rbp_submit_AureusPhage.faa`), because identical proteins would otherwise be searched many times. The
verdict is then joined back to every protein that has the same sequence by the **MD5 digest of the
sequence** (`phagecore/interpro.py`, `phagecore/unique_index.py`), not by accession. Consequences:

- a candidate can obtain its domain call through an identical sequence submitted under another accession;
  the audit tables state which path applied (`direct submission` or `identical sequence`);
- without this join, a verdict would exist only for the one accession that was submitted, and the copies
  of that sequence would read as unassessed;
- InterProScan 6 returns two evidence classes: **profile matches** (Pfam, PROSITE, CATH-Gene3D,
  SUPERFAMILY and similar; column 9 is an E-value) and neural predictions labelled `InterPro-N` (column 9
  is a probability). They are never pooled: only profile matches count as a domain assignment in the
  tables and the figure, and the neural class is labelled wherever it is shown.

---

## 6. Run safety: a declared input set

A stage's input set is declared, not discovered. `code/phage_characterization/panels/AureusPhage.accessions`
is a frozen declaration of 117 accessions of the *S. aureus* arm of the parent pipeline (snapshot of
1 December 2026). The 15 genomes of this study are a subset of it. `phagecore/pipeline.py` compares the
accessions it finds with the declaration and reports missing, extra, duplicated or undeclared members
(a partially copied folder otherwise produces tables that look valid). The check is **informational by
default**: a deliberate subset such as this one is analysed and the difference is logged; the flag
`--enforce-declaration` turns a mismatch into an error. The declaration detects change in membership; it
does not detect content faults (a correct folder holding the wrong tool tables) and does not claim the set is
biologically correct. Completeness of the four sources *per genome* is a separate, fatal check.

Other safeguards that apply to every stage:

- **One bad file never aborts a run;** the error is recorded per file in the manifest.
- **Impossible output is flagged, never emitted silently** (a 40 kb genome with 0 CDS is `FAIL_NO_CDS`).
- **Identical sequences are flagged with provenance, never deleted.**
- **A lineage gate**, read from the taxonomic lineage and not from the declared host or record title,
  marks records whose lineage lies outside the paradigm the modules assume (for example filamentous
  phages) or places them in a genus of another host.
- **Every run writes a manifest** (script, profile, engine version string, run time, per-file status), so a
  table can be traced to the run that wrote it.
- **One genome per file.** `phagecore/genbank_io.py` reads the first record of each file; a multi-record
  file is truncated to its first genome without error, which is why Phynteny's multi-genome output is
  split into one `phynteny.tsv` per genome folder before use.

QC size and GC bounds in the profile are an empirical envelope of observed *S. aureus* phage genomes plus a
fixed margin. They are not validated out of sample, and an "out of bounds" count of zero on the genomes that
helped define the bounds is true by construction; this archive does not offer it as evidence of
calibration validity.

---

## 7. Isolation contract

- **Engine shared, stateless per run.** Host content enters through the profile at load time; each CLI
  invocation is one process with one profile.
- **No silent default.** A missing `--profile` is an error, never a fallback.
- **Profiles are independent.** Keyword sets, vocabulary and `known_cases` are never inherited.
- **Each stage owns its outputs;** no stage writes into another's files.
- **Two InterPro result folders** (`interpro_endolysin/`, `interpro_rbp/`) keep the lysis and
  host-recognition axes from cross-contaminating.
- **Nothing in this archive reads a stage script.** The scripts that assembled the printed tables and
  the figure inputs, and the checks run against the article, read stage outputs only; they are
  manuscript-preparation tools and are not deposited (`MANIFEST.md`, section 3).

---

## 8. Provenance of the code that produced the results

The earlier S1–S7 run (6 December 2026) wrote a provenance file, which is not deposited here, recording engine commit
`5635ec0`, code fingerprint `b57b96194b43` (30 files), calibration fingerprint `eed803cabbf7`, tests
fingerprint `e4359de12c70`. The engine's change log records the tests fingerprint as `ad542f0122c4`; the two
records disagree and which is correct is not known. The data of this study are the later run of 7 December 2026,
for which no commit or fingerprint was recorded; its outputs are byte-identical to those of the 6 December run
apart from the manifests' run time and one reordered cell, which is why the same engine is inferred, not
recorded.

The fingerprint is a *label* assigned to the J3 mirror of the engine on that date. It is not reproducible by
recomputation from the repository's commit (measured: `5635ec0` → `9c90287057b1`) nor from the working copy
at the time of deposit (`f002df5e4771`, 31 files), and the engine's own change log instructs that it be
quoted together with its label. What does hold, and was tested, is that the deposited code and the engine at
commit `5635ec0` produce the same 24 result files from the deposited inputs (`README.md`, section 5).

---

## 9. What the architecture does not do

The pipeline establishes **genomic capacity**. Whether an endolysin lyses a given strain, whether a tail
fibre protein determines host range, and whether any module changes a biofilm outcome are wet-lab readouts
outside its scope. A domain call reports a fold or enzyme-class capacity confirmed by InterPro profile
matches, never a predicted phenotype. The comparison in Table I of the manuscript between published biofilm
outcomes and the genomic characterisation is descriptive; the pipeline is not used to predict biofilm
response, and no result of this archive supports doing so.

Equally, S1–S5 are extraction and curation layers over existing annotations, not independent gene callers.
Their output represents what the annotations contain, which is why the manuscript reports the same funnel
run under three annotation sources rather than a single set of counts.
