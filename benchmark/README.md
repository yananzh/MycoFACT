# MycoFACT Benchmark Suite

Offline-reproducible leave-one-out benchmark for evaluating MycoFACT feature transfer accuracy, status calibration, and synthetic defect detection across 8 fungal markers (`tef1`, `rpb2`, `tub2`, `act`, `cal`, `gapdh`, `his3`, `LSU`).

## Environment

Uses the main project's Python 3.12+ environment (`requirements.txt`). Plotting requires `matplotlib`:

```bash
pip install -r benchmark/requirements.txt
```

If `matplotlib` is not installed, `report.py` still writes all CSV tables and `report.md` and skips `figures/accuracy_vs_identity.png`.

## Pipeline Commands

Run every command from the repository root using `python -m benchmark.<module>`:

1. **Sample selection (online Entrez):**
   ```bash
   python -m benchmark.select_samples --sets dev,test --email you@example.org --seed 1 --retmax 2000
   ```
   Writes `benchmark/data/manifest.csv`. Preserves rows for sets not listed in `--sets`.

2. **Query & BLAST cache (online NCBI):**
   ```bash
   python -m benchmark.fetch_data --sets dev --email you@example.org
   ```
   Downloads query GenBank records to `benchmark/data/queries/` and caches top-100 `core_nt` Fungi BLAST hits to `benchmark/data/blast/`.

3. **Benchmark runner (online initial ref fill, then offline):**
   ```bash
   # Populate benchmark/data/refs/ on first run
   python -m benchmark.run_benchmark --set dev --online --email you@example.org

   # Offline reruns (default threshold=97 and diagnostic threshold=0)
   python -m benchmark.run_benchmark --set dev
   python -m benchmark.run_benchmark --set dev --diagnostic
   ```
   Offline mode raises `CacheMissError` and aborts instead of contacting NCBI if any required reference is missing from cache.

4. **Comparison against NCBI annotations:**
   ```bash
   python -m benchmark.compare --set dev
   ```
   Writes `benchmark/results/<set>/comparison.csv`, `disagreements.csv`, and `views/*.txt`.

5. **Synthetic defect injection:**
   ```bash
   python -m benchmark.inject_defects --set dev --seed 1
   ```
   Starts from `species`-scenario rows with `diagnostic=False`, `strict=True`, `status="green"`. Injects `frameshift`, `stop`, `donor` (for CDS markers), and `junk` (5′ or 3′ 15 bp tail for all markers including `LSU`), writing `benchmark/results/<set>/defects.csv`.

6. **Report generation:**
   ```bash
   python -m benchmark.report --set dev
   ```
   Writes `benchmark/results/<set>/tables/*.csv`, `report.md`, and `figures/accuracy_vs_identity.png`.

7. **Archive packaging (excludes `candidates/`):**
   ```bash
   python -m benchmark.pack_data --set dev --out benchmark/results/dev-data.zip
   ```

## Freeze Workflow (Preventing Test-Set Tuning)

1. Develop and run end-to-end on `--sets dev` / `--set dev`.
2. Inspect `dev` results and fix any software defects in `fungal_annot/`.
3. Commit all changes, verify a clean working tree (`git status --porcelain` is empty), and tag the release commit (e.g., `git tag bench-v1.0`).
4. Run `--set test`:
   ```bash
   python -m benchmark.run_benchmark --set test --online --email you@example.org
   ```
   `run_benchmark.py --set test` refuses to run unless the working tree is clean and `HEAD` carries an exact git tag. Passing `--force` overrides the guard and marks `frozen: false` in `meta*.json`.

## Manual Verdict Adjudication (`disagreements.csv`)

Inspect each row in `benchmark/results/<set>/disagreements.csv` together with its flanking-sequence view file (`view_file`) and set `verdict` to one of:
- `tool_error` — MycoFACT annotation is wrong.
- `truth_error` — NCBI GenBank annotation is wrong (excluded from post-verdict accuracy & calibration denominators).
- `equivalent` — alternative valid boundary/partial representation (counted as strict and tolerant match post-verdict).

Optional rationale goes in `notes`. Re-running `compare.py` preserves `verdict` and `notes` for rows whose `(accession, scenario, reference, tool_coords)` did not change, and clears `verdict` with a `[changed]` prefix in `notes` if tool output changed. Unlabelled rows remain conservatively counted as `tool_error` and flagged as `incomplete: N unlabelled` in `report.md`.

## Offline Reproduction from Data Package

Unpack the frozen data archive into `benchmark/` so `benchmark/data/` and `benchmark/results/<set>/disagreements.csv` are in place, then rerun offline:

```bash
python -m benchmark.run_benchmark --set test
python -m benchmark.run_benchmark --set test --diagnostic
python -m benchmark.compare --set test
python -m benchmark.inject_defects --set test --seed 1
python -m benchmark.report --set test
```

## Known Limitations

- **Title-based species filtering:** In the `species` leave-one-out scenario, BLAST hit titles are parsed heuristically for `Genus species`; titles without a parsable binomial (e.g. `sp.`, synonyms, or missing organism) are conservatively excluded, which can reduce reference coverage.
- **Amplicon `LSU` boundary saturation:** NCBI `LSU` (`partial sequence`, 400–1500 bp) records typically span the entire amplicon as a single `5'-/3'-partial rRNA` feature, making exact boundary matches easier than for spliced CDS markers; `LSU` is reported separately per marker.
- **NCBI ground truth is not a gold standard:** GenBank records are submitter-annotated and can contain errors or ambiguities; this is mitigated by eligibility filtering (`truth.py`) and manual adjudication (`disagreements.csv`), and both pre-verdict and post-verdict tables are reported.
