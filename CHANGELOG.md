# Changelog

## 0.5.3

- Fix the benchmark freeze check test on clean tagged checkouts.
- Stage Windows, macOS and Linux packages as workflow artifacts for publication after CI and Build pass.

## 0.5.2

- Separate missing gene evidence from boundary, strand, frame and partial conflicts. Check independent terminal support.
- Add filtered batch review, recorded reasons, and a differences-only view.
- Replay the 0.5.1 evidence offline and track the 21 warning transitions.

## 0.5.1

- Prioritize independently supported targets and linked gene records. Flag missing genes and conflicting structures for review.
- Expand same-species locus search with additional marker names and larger search limits.

## 0.5.0

- Rank complete structures by independent corroboration. Report record support, independent support and evidence grades separately.
- Compare query-coordinate structures in Qt and offline HTML. Include all findings, sources and alignment, CDS and protein metrics.
- Validate gene/CDS containment, strand and segment overlaps. Retain existing QC thresholds.
- Check genome candidates through transfer and QC. Share full-coverage eligibility with the benchmark and CLI.
- Restore editable v3 alignment snapshots. Add local recovery, selective retry, cache checksums and coordinated downloads.

## 0.4.5

- Size the review table to display all five references.
- Export only the combined feature table, project and offline HTML report from the desktop app.

## 0.4.4

- Restrict automatic reference selection and highlighting to eligible hits with 100% query coverage.
- Search the same-species genome directly when no hit qualifies and species and email are supplied.

## 0.4.3

- Compare up to five references by default.
- Show support per eligible reference including gene boundaries. Keep source deduplication for ranking.

## 0.4.2

- Consolidate desktop results into one combined table, a JSON project, a searchable offline HTML report and three CSVs.
- Embed output checksums in the report to preserve safe repeat exports without a separate manifest file.

## 0.4.1

- Export Results now saves four CSV reports alongside the feature tables and project.
- Remove the View match and Re-check all buttons. Automatic validation and export checks remain active.

## 0.4.0

- Compare reference annotations by structure, splice pattern and reading frame. Show support and a deterministic recommendation without overriding manual selection.
- Require CDS or rRNA for the corresponding marker. Preserve full query alignment, partial flags, translation checks and the default 97% identity threshold.
- Show unmatched ends in the original query direction, including failed genome attempts when available.
- Search NCBI Gene, Protein and annotated Assembly records for incomplete coverage. Recognize histone 3 and display FASTA organism tags.
- Update the bundled example, Guide and Help. Keep the application title stable while retaining unsaved-change prompts.
- Record the software version separately from project schema v2. Store source evidence and alignment diagnostics in project files.
