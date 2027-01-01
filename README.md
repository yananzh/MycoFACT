<div align="right">

English | [简体中文](./README.zh-CN.md)

</div>

<div align="center">

<img src="assets/logos/logo_a_helix_mushroom_preview.png" alt="MycoFACT logo" width="128"/>

# MycoFACT

[![CI](https://github.com/yananzh/MycoFACT/actions/workflows/ci.yml/badge.svg)](https://github.com/yananzh/MycoFACT/actions/workflows/ci.yml)
[![Build](https://github.com/yananzh/MycoFACT/actions/workflows/build.yml/badge.svg)](https://github.com/yananzh/MycoFACT/actions/workflows/build.yml)

**Automatic feature table generation for fungal multi-locus identification sequences**

</div>

**MycoFACT** (**F**ungal **F**eature **A**nnotation & **C**omparison **T**ool, package
`fungal_annot`) prepares fungal marker gene sequences for NCBI BankIt submission. Pick a
reference record, and its GenBank annotations are transferred onto your query sequences
along the alignment coordinates — producing the five-column feature tables (.tbl) ready
for submission. The CLI additionally emits paired .fsa files and a validation report;
the GUI saves a combined feature table, an offline HTML report and the project.

Tailored presets cover the common markers: 5.8S, LSU, SSU, tef1, rpb1, rpb2, tub2,
tub1, act, cal, chs, gapdh, his3, tsr1, mcm7, plus mitochondrial markers (mtLSU, mtSSU,
cox1, cob, nad1/nad2/nad4/nad5, atp6, rps3 — all flagged for manual confirmation). Genes
outside this list are supported too: they fall back to the Generic preset (broad feature
whitelist, codon table taken from the reference record).

## How it works

> [!IMPORTANT]
> **Check Sanger trace quality before annotating.** Open each chromatogram (.ab1) in
> a trace viewer such as [SnapGene](https://www.snapgene.com/), Chromas or 4Peaks,
> inspect the peak quality, and trim the low-quality ends — the noisy stretch right
> after the primer and the deteriorating tail. Import only the clean, high-confidence
> region as FASTA: the annotation is transferred onto exactly the bases you supply,
> so inaccurate input produces inaccurate feature tables.

1. **Import & BLAST** — paste, drag & drop, or browse your FASTA; hits come back ranked.
2. **Reference selection** — pick the reference record in the hit table (a recommended
   row is pre-selected).
3. **Annotation review** — the transferred feature table is editable; every edit is
   revalidated instantly, an alignment view assists checking, and red-flagged items must
   be manually acknowledged.
4. **Validation & export** — click **Export Results** to save the three files described below.

A horizontal step bar at the top of the window lets you jump to any unlocked step, and
projects can be saved (JSON) and resumed at any time. BLAST and parsing run in background
threads, so the UI stays responsive.

## Features

- **Reference annotation transfer** — reference GenBank annotations are mapped onto query
  sequences along alignment coordinates, producing BankIt-portal-format five-column
  feature tables (features such as gene/CDS only; organism info is entered in the BankIt
  portal form).
- **Multi-gene presets** — the gene type is auto-detected from BLAST hit titles or the
  reference annotation, with a generic preset as fallback.
- **Reference selection** — find references with online BLAST and compare selected
  hits. The CLI also accepts an accession or a local GenBank reference.
- **Instant revalidation of edits** — red-flagged items require manual confirmation
  before export.

### Genome fallback for incomplete query coverage

With an NCBI contact email configured, both the GUI and CLI automatically search
NCBI Gene, then Protein (CDS only), then annotated Assembly GFF3 files when
the regular reference is too short or leaves a query end unaligned. Both
`histone 3` and `histone H3` select `his3`. Supply the sample species in the FASTA header,
for example `>sample1 [organism=Saccharomyces cerevisiae]`, or use
`--organism "Saccharomyces cerevisiae"` in the CLI. Conflicting species block
fallback. A species inferred from the reference requires manual confirmation (red).

Up to six windows per source are checked from the first 30 Gene records,
20 Protein records and five annotated assemblies. GeneID, protein_id or locus_tag
links the target to its GenBank annotation. Ambiguous transcript models are skipped
and tied best loci are rejected. Genome results carry at least a warning and show
the accession and interval. Full query alignment, partial flags, translation,
splice and identity checks still apply. No query bases are added. Offline
`--ref-gb` and unrecognized markers skip online fallback. Assemblies without
verifiable annotations cannot be used for transfer.

### Review and recovery (v0.5.2)

Use **Compare structures** to inspect strand, partial ends and boundaries on the query axis.
Orange marks differences. Hover over Identity for BLAST, alignment, CDS and protein values.
Grades describe evidence. A requires independent corroboration, B has limited support,
C needs review and D has errors. They never relax the nucleotide or translation checks.
A CDS without a linked gene triggers a warning. Longer genes are allowed. Opposite strands, overlapping CDS
segments and CDS outside the corresponding gene are errors.

Use **File → Recover batch** and **Retry failed or unfinished tasks** after interruption.
Snapshots contain sequence data and stay under `~/.fungal_annot/recovery` outside exports.
Keep them private and remove old snapshots when no longer needed. BLAST retry fills missing
queries first. Check step 2 before resuming annotation. Genome lookup runs once per query
when the regular pool fails or no eligible hit is found, given species, email and marker.
Each candidate must pass validation. Ties in alignment identity require review and differences
of at most 0.5 percentage points are flagged. Manual and local references remain explicit choices.

### Comparing references (v0.5.2)

Hover over Support for agreement by feature and independent evidence. Missing gene evidence among candidates requires matching structures and two independent sources with genes and direct CDS endpoints to qualify for an informational notice. Batch review filters by marker, reason and priority. Double-click to inspect a sequence. Record reasons for selected rows in the project and HTML report while retaining QC findings.

Step 2 selects up to five references by default (adjustable from 1 to 5). Both the GUI and automatic CLI searches select only eligible hits with exactly 100% query coverage. When none qualify, supply species and email for genome lookup.
**Recommended** is a suggestion. **Use** controls export. A recheck does not replace a manual choice.

- **Support** counts eligible reference rows matching both gene boundaries and target structure. It compares strand,
  segment coordinates, partial flags and CDS frame. Hover for splice, frame and identity details.
- For ranking, shared accession, BioSample, assembly, strain or identical reference DNA (including reverse
  complements) count once. Conflicting duplicates abstain. Missing metadata can hide relationships.
  Support is not a probability of correctness.
- Red, pending, Generic and missing-target results cannot vote. Rankings use structure support,
  validation status, warning count, marker evidence, species match, nucleotide and protein identity,
  then input order and accession. Review any lack of majority. Different markers are not pooled.
- Missing CDS or rRNA targets are flagged red for known markers. **View alignment** shows
  unmatched ends in input orientation. Reports separate local alignment coverage from BLAST qcovs.

## Installation

Requires Python ≥ 3.10 (CI runs on 3.12, covering Windows / macOS / Linux).

```bash
git clone https://github.com/yananzh/MycoFACT.git
cd MycoFACT
pip install -r requirements.txt
```

Ready-to-run builds: the `Build` workflow packages the app with PyInstaller (--onedir) on
every push to `main` and on `v*` tags, producing Windows zip / macOS .app zip /
Linux tar.gz; pushing a tag (e.g. `v0.1.0`) attaches them to a GitHub Release.

> [!WARNING]
> Binaries are currently unsigned. Windows SmartScreen shows a warning on first launch
> ("More info" → "Run anyway"); on macOS, right-click → Open on first start.

The app icon (mushroom + DNA helix, [assets/logos](assets/logos)) ships on all three
platforms: embedded `.ico` in the Windows executable, `.icns` in the macOS bundle, and
multi-size PNGs as the window/taskbar icon everywhere. Regenerate the icon files from the
SVG with `python scripts/build_icons.py` (needs PyQt6 + Pillow).

## Usage

### Graphical interface

```bash
python main.py
```

Enter your NCBI email in **Settings**, load FASTA (or click **Example**), then click
**BLAST**. Select references, review the annotations, and export the `.tbl` files.
Select the hits to compare in step 2, then use **Export Results** in step 4.

Use **Save / Save As** to save a JSON project and **Open** to resume it. The project
includes imported sequences, unimported text, references, results, confirmations,
settings, and the task log. New projects save alignment snapshots for offline editing and revalidation. Older results without snapshots remain read-only. **Log** retains task messages and
failure details. Exporting saves the project file into the output folder
automatically, so a session that ends with an export closes without a save prompt;
Closing or replacing a modified project that was not exported offers
Save / Discard / Cancel.

Edits show **Awaiting validation** until rechecked. Export completes validation first;
invalid cell syntax must be corrected. Confirmation applies to the adopted result and
is invalidated by edits, reference changes, re-annotation, or validation changes.

### Command line

```bash
# One-shot demo: generates a reference GenBank file + two queries (forward strand with an
# insertion / reverse complement) and runs the pipeline end-to-end offline
python scripts/make_demo.py
python main.py run --input demo/tef1_queries.fasta --out demo_out --gene-type tef1 \
    --ref-gb demo/reference.gb

# Offline mode: use a local reference GenBank file (testing / no-network environments)
python main.py run --input seqs.fasta --out outdir --gene-type tef1 --ref-gb reference.gb
# When --gene-type is omitted it is auto-detected from hit titles / the reference
# annotation; falls back to the generic preset if unrecognized

# Online mode: pick the reference via BLAST
python main.py run --input seqs.fasta --out outdir --gene-type tef1 --email you@example.org

# Specify the reference accession directly (skips BLAST)
python main.py run --input seqs.fasta --out outdir --gene-type tef1 --accession LCxxxxxx.1

# List all gene presets
python main.py presets
```

> [!NOTE]
> Online BLAST requires network access, and NCBI requires a contact email
> (`--email`). Optional flags: `--api-key` (higher Entrez rate limit; or set the
> `NCBI_API_KEY` environment variable to keep it out of your shell history), `--organism`
> (Entrez filter, e.g. `Fusarium`), `--db` (BLAST database, default `core_nt`),
> `--identity` (hit identity threshold, default 97), and `--no-auto-partial`
> (disable auto-partial for features touching sequence ends).

### Output

| File | Description |
| ---- | ----------- |
| `all_features.tbl` | One combined table of selected features. Omitted when no features can be exported. |
| `MycoFACT_project.json` | Reopen the project with **Open**. |
| `annotation_report.html` | Offline searchable review of features, coordinates, reference comparisons and findings. |

Keep the HTML report in place for repeat exports. It contains checksums to protect modified files.
The CLI retains per-sequence .tbl and .fsa files, its summary validation CSV and a separate output manifest.

Exports are staged before replacing the previous batch. Re-exporting into the same
directory updates unchanged files listed in the manifest and removes obsolete outputs,
including tables for sequences that now fail. Manually modified files and existing
files without a manifest are preserved: choose a new output directory in that case.
For output folders created by an earlier version, use a new empty directory.

Sequences for which nothing could be transferred (no feature matched the transfer
whitelist, or every candidate segment was dropped) are reported as errors and produce
**no `.tbl`/`.fsa`** — an empty `>Feature` stub is rejected by BankIt, so a missing file
means "this one needs attention", not "this one is fine".

## Project structure

```text
MycoFACT/
├── main.py                # Entry point: python main.py → GUI; run / presets → CLI
├── fungal_annot/
│   ├── core/              # Core layer: BLAST, reference fetching, annotation
│   │                      #   transfer, validation, .tbl writing
│   ├── services/          # Pipeline, background threads, project JSON persistence
│   ├── ui/                # PyQt6 four-page wizard UI
│   ├── resources/         # Stylesheets, icons, gene presets
│   └── tests/             # pytest tests
├── scripts/
│   ├── make_demo.py       # One-shot demo data generator
│   └── build_icons.py     # Icon regeneration from the SVG logo
└── demo/                  # Built-in examples (query FASTA / reference GenBank)
```

## Benchmark

MycoFACT v0.5.2 was evaluated on a held-out set of 160 public GenBank records from 154 species and 117 genera. The set contains 20 sequences per marker for ACT, CAL, GAPDH, HIS3, RPB2, TEF1, TUB2 and LSU.

| Analysis | One reference | Up to five references |
| --- | ---: | ---: |
| Regular reference selection (primary) | 79/160 (49.4%) | 94/160 (58.8%) |
| Same-species references excluded (secondary) | 49/160 (30.6%) | 58/160 (36.3%) |

The regular analysis gained 16 usable matches and lost one, a net increase of 9.38 percentage points (95% CI 4.49–14.38). Warnings increased from 25 to 40. Among Ready results, discrepancies against GenBank decreased from 8/77 to 3/66. The secondary analysis gained nine matches and lost none.

In a separate fallback analysis, same-species genome lookup recovered two matching HIS3 annotations among 54 queries that lacked a usable regular five-reference result. Both retained warnings. The combined regular workflow yielded 96/160 usable matches (60.0%).

A usable match is an output with Ready or Warnings status that agrees with the original GenBank target structure and, when recorded, the gene annotation. The benchmark compares agreement with source records and includes all 160 queries in the denominator. The source annotations did not undergo independent expert adjudication.

The manuscript's benchmark supplement contains the accession manifest, frozen query and reference records, query-level results, SHA-256 checksums and offline replay instructions. The earlier 80-query set is retained for regression testing.

## Status

- **Core + CLI + tests** (M0–M2) and the **PyQt6 wizard UI** (M3–M5: background thread
  queue, project JSON persistence, instant revalidation of review edits) are complete.
  (The previously announced in-app table2asn preflight entry was dropped: organism info
  is entered in the BankIt portal form, so a preflight pass does not apply.)
- **To do**: independent adjudication of annotation boundaries, a table2asn CI gate (requires a BankIt template
  .sbt), and Windows code signing / macOS notarization.

Run the test suite with:

```bash
pytest
```

## License

[MIT](LICENSE) © 2026 yanan zhang
