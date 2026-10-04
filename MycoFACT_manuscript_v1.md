# MycoFACT: reference-guided feature annotation and submission preparation for fungal multi-locus marker sequences

**Manuscript draft v1 — 2 October 2026**

**Authors:** [AUTHOR_NAMES]

**Affiliations:** [AFFILIATIONS]

**Corresponding author:** [NAME_AND_CONTACT]

> Editorial status: This is a pre-evaluation manuscript based on MycoFACT v0.3.0, repository commit 89e3657. Implementation statements describe the inspected source code. No independent biological benchmark, user study, or official submission-validation experiment is reported as completed. Text enclosed in square brackets with uppercase labels requires author input or experimental evidence. Sections 2.9–2.11 describe a proposed evaluation protocol; Sections 3.2–3.6 remain results templates. These editorial notes must be resolved before submission.

## Abstract

Preparing fungal marker sequences for public deposition requires feature coordinates and annotation qualifiers to describe the submitted sequence rather than its reference. This is particularly challenging for partial amplicons containing introns, reverse-oriented sequences, and coding regions whose endpoints differ from those of an annotated homolog. Here, we present MycoFACT, a graphical and command-line workflow for reference-guided annotation transfer and GenBank submission preparation. MycoFACT retrieves or imports annotated references, compares both query orientations, and projects features through an explicit coordinate mapping. The transfer procedure handles compound coding regions and partial boundaries, recalculates codon_start after coding-sequence truncation, and restricts inherited qualifiers to avoid copying reference-specific identifiers. Structured checks assess coordinate validity, coding-sequence translation, sequence similarity, and selected boundary risks, while an interactive review interface supports editing and revalidation. The software produces five-column feature tables; the command-line interface additionally provides paired FASTA files and a validation report. [RESULTS_PENDING: insert the independent benchmark size, complete-annotation accuracy with confidence intervals, unflagged error rate, and correctly completed workflow time relative to the predefined comparator.] MycoFACT provides an implemented framework for making reference-based annotation preparation inspectable and repeatable. Its empirical accuracy, efficiency, and submission compatibility remain to be quantified within the evaluated marker and taxonomic scope.

**Keywords:** fungal marker sequences; annotation transfer; partial coding sequences; reference-guided annotation; feature table; GenBank; reproducible workflow

## 1. Introduction

Sequence-based identification and phylogenetic analysis are central to contemporary fungal research. The nuclear ribosomal internal transcribed spacer (ITS) region was established as a universal fungal DNA barcode, while additional loci provide complementary information for particular taxonomic questions. Studies of secondary fungal barcodes have examined protein-coding and ribosomal markers, including translation elongation factor 1-alpha, RNA polymerase II subunits, beta-tubulin, actin, and the large ribosomal subunit. Consequently, laboratories may generate collections of marker sequences with different annotation requirements, even when the sequences arise from the same set of isolates. [Schoch et al., 2012](https://doi.org/10.1073/pnas.1117018109); [Stielow et al., 2015](https://doi.org/10.3767/003158515X689135).

The transition from a quality-controlled sequence to a submission annotation requires more than locating a similar database record. An annotated reference and a new amplicon can differ in orientation, endpoint coverage, insertions or deletions, and the portion of a compound coding sequence represented in the query. For example, a tef1 amplicon may begin within an intron and retain only a subset of the reference coding segments. Copying the reference coordinates would then misrepresent the query, whereas assigning the entire amplicon as a continuous coding sequence would include non-coding bases. Correct annotation requires the feature structure, partialness, and reading-frame offset to be expressed in the coordinate system of the submitted sequence.

Annotation qualifiers introduce a second source of potential error. Descriptive information such as a gene or product name may be relevant to a homologous query, but identifiers assigned to the reference record do not identify the new sequence. Similarly, a note asserting a complete coding sequence may no longer apply after truncation. These distinctions motivate a transfer procedure that separately considers coordinates, feature structure, and qualifier semantics. They also motivate explicit review of cases in which the reference does not provide enough evidence to describe the query reliably.

Existing tools address different parts of this process. BLAST provides a basis for identifying similar sequences but does not, by itself, establish that a candidate reference has suitable feature boundaries. Reference-based annotation transfer is an established approach: RATT, for example, transfers genome annotations using conserved synteny. GB2sequin addresses another task by converting custom GenBank annotations into submission-oriented files, including feature tables and FASTA. ITSx identifies and extracts ITS regions. These approaches provide useful foundations and complementary functions, but their tasks and input assumptions differ from preparing partially covered fungal markers through an integrated reference-selection, transfer, and review workflow. [Altschul et al., 1990](https://doi.org/10.1016/S0022-2836(05)80360-2); [Otto et al., 2011](https://doi.org/10.1093/nar/gkq1268); [Lehwark and Greiner, 2019](https://doi.org/10.1016/j.ygeno.2018.05.003); [Bengtsson-Palme et al., 2013](https://doi.org/10.1111/2041-210X.12073).

The submission environment also needs to be distinguished from the annotation task. NCBI documentation defines the five-column feature-table format, and its 2026 transition directs routine sequence submissions to Submission Portal-GenBank. MycoFACT is therefore described here as a tool for GenBank submission preparation; compatibility with a particular portal workflow must be established separately. [NCBI feature-table documentation](https://www.ncbi.nlm.nih.gov/genbank/feature_table/); [NCBI submission update, 2026](https://ncbiinsights.ncbi.nlm.nih.gov/2026/05/26/bankit-genbank-submission-update/).

We developed MycoFACT to bring reference selection, coordinate transfer, structured checking, and user review into a common workflow for fungal marker sequences. The implementation places particular emphasis on partial amplicons, compound coding regions, query orientation, and controlled qualifier inheritance. Here, multi-locus support denotes processing sequences from multiple marker types; it does not denote a joint species-classification algorithm. The proposed evaluation asks whether the workflow preserves complete annotation structure, identifies problematic transfers, and reduces the human effort required to obtain a correct annotation. These questions distinguish the implemented functionality from the empirical performance that must be demonstrated before publication.

## 2. Materials and methods

### 2.1. Implementation and data model

MycoFACT is implemented in Python and organized into core, service, and interface layers. The core layer contains reference retrieval, alignment, feature parsing and transfer, validation, and output serialization. The service layer coordinates sequence processing, project persistence, and output publication. The graphical interface uses PyQt6, while the command-line interface invokes the same annotation pipeline. Biopython supplies sequence and GenBank parsing, pairwise alignment, translation, and access to NCBI services. [Cock et al., 2009](https://doi.org/10.1093/bioinformatics/btp163).

The internal representation stores a feature type, strand, ordered coordinate intervals, partial-boundary flags, and qualifiers. Coordinates are represented as one-based, inclusive intervals. Partialness is associated with the low or high coordinate boundary rather than directly with the biological 5′ or 3′ end; the strand determines the biological interpretation. Transferred features also retain reference-coordinate information for subsequent checks. Each processing result contains the selected marker preset, issues, output features, and available provenance.

The inspected version is 0.3.0. The project specifies Python 3.10 or later and includes continuous-integration configurations for Python 3.12 on Windows, macOS, and Linux. These configurations describe intended engineering coverage rather than an independently measured cross-platform result. Exact runtime versions and execution environments for the publication benchmark will be recorded as [RUNTIME_ENVIRONMENT].

### 2.2. Sequence input and marker presets

Input consists of FASTA sequences. Import normalizes sequence case and whitespace and rejects symbols outside the accepted nucleotide alphabet, including alignment gaps and protein termination symbols. Query sequences are expected to have undergone appropriate upstream quality assessment and trimming. MycoFACT does not inspect Sanger chromatograms or infer base-call quality from FASTA input.

Presets define feature-type whitelists, marker aliases, and, where applicable, a fallback translation table. Nuclear presets include tef1, rpb1, rpb2, tub1, tub2, act, cal, chs, gapdh, his3, tsr1, and mcm7. Ribosomal presets include 5.8S, LSU, and SSU. Additional presets cover mitochondrial ribosomal and protein-coding markers. Their presence establishes configuration support, not marker-specific accuracy.

When a marker is not explicitly supplied, names and aliases are matched against available hit titles and reference gene or product qualifiers. An unrecognized marker falls back to a Generic preset with a broader feature whitelist and a review warning. This recognition step is based on text matching rather than a model trained to identify marker families. It does not establish orthology, species identity, or independent ITS1/5.8S/ITS2 segmentation.

### 2.3. Reference acquisition and recommendation

The pipeline accepts a local GenBank reference, a specified accession, or hits obtained from an online nucleotide BLAST search. The default database setting is core_nt, and the default hit-list size is 50. An optional organism filter can restrict the search. The online path parses candidate accessions, descriptions, high-scoring segment pairs, and similarity and coverage measures.

Candidate recommendation uses a lexicographic heuristic. Near-complete query coverage is prioritized, followed by a combined score derived from title-based completeness and culture-related cues, and then nucleotide identity. An additional RefSeq cue is applied when the available preset identifies an rRNA marker. Because titles and accession patterns are proxies, this procedure does not certify annotation quality or type-material status. Users can inspect alternative candidates and choose the reference adopted for annotation.

For BLAST-selected references whose reported length exceeds the larger of four times the query length and 20,000 bases, the pipeline requests the subject HSP interval with flanking sequence rather than automatically retrieving the entire record. The default flank is 500 bases per side, with a maximum requested window of 500,000 bases. The retrieved window is parsed in its returned coordinate frame, and the REGION declaration is checked for consistency with the sequence length. This windowing behavior belongs to the BLAST-assisted path; it should not be assumed for an arbitrary accession or local reference without suitable interval information.

Reference records are cached on disk. Processing retains the reference identifier, the acquisition route, and the retrieved region, along with selected similarity information when available. Benchmark reproduction will require frozen GenBank records and exact accession versions in addition to these operational records, because online databases and reference annotations can change.

### 2.4. Orientation selection and alignment mapping

The query and its reverse complement are aligned separately to the reference using local pairwise alignment. The implementation follows the local-alignment framework of Smith and Waterman through Biopython PairwiseAligner, with match, mismatch, gap-opening, and gap-extension scores of 2, −1, −5, and −1, respectively. The orientation with the higher alignment score is retained; ties retain the forward orientation. [Smith and Waterman, 1981](https://doi.org/10.1016/0022-2836(81)90087-5).

A post-alignment check requires the retained alignment to consume the complete query from its first to last position, including query bases aligned to reference gaps. A reference shorter than the query is rejected before alignment. The method is therefore local alignment with a full-query-coverage acceptance rule, rather than an implemented semiglobal algorithm. A query with unmatched terminal sequence can fail even when an internal region has a strong match. Only the first optimal alignment is used, so equally scoring alternatives are not summarized as boundary uncertainty.

Aligned blocks establish a reference-to-query mapping for positions represented by paired bases. Reference positions opposite gaps lack an exact mapping. When an endpoint cannot be mapped directly, the transfer procedure can search inward for a mapped boundary. For a reverse-oriented query, transfer initially occurs in reverse-complement coordinates and is then converted back to the submitted FASTA orientation:

**q_native = L_query + 1 − q_RC**, (1)

where L_query is the query length. A reverse-complement conversion changes the feature strand and exchanges its low- and high-coordinate partial flags. This preserves the distinction between coordinate boundaries and biological ends.

### 2.5. Feature transfer and partial-amplicon handling

Features are extracted from the reference according to the selected whitelist. The source feature is excluded from transfer; biological-source metadata are supplied independently during submission. Reference features absent from the record are not inferred merely from the marker preset.

For each feature interval, the algorithm first determines its overlap with the query-covered reference interval. A segment wholly outside that interval is omitted from the query annotation. If the retained structure continues into an omitted segment, the corresponding retained boundary is marked partial. A segment that crosses the coverage boundary is clipped to the overlapping region and treated as partial. These coverage-related operations are recorded as informational events because a partial amplicon need not be an exceptional input.

In contrast, an interval within the covered region that cannot be mapped, or collapses during endpoint mapping, generates an error-level issue and is omitted. A precisely mapped single-base feature remains valid. Compound features are processed segment by segment, then ordered in the query coordinate system. An inward adjustment of an endpoint preserves a partial flag at that coordinate boundary. The resulting structure is serialized with coding intervals arranged in reading order according to the strand.

By default, features touching a query endpoint are also treated conservatively as partial. For CDS features, the implementation uses checks for an intact ATG start and canonical termination triplet to allow selected complete-end exemptions. This endpoint heuristic is separate from translation using a selected genetic code and is a limitation for alternative initiation or termination rules. The automatic endpoint rule can be disabled, but reference-derived or clipping-derived partialness remains part of the transfer semantics.

### 2.6. Reading-frame offset and controlled qualifier inheritance

For a partial coding region, codon_start indicates the offset to the first complete codon within the annotated CDS. MycoFACT computes the number m of reference coding bases omitted at the biological 5′ end. The count follows the reference strand and accumulates coding intervals; intronic bases are excluded. If the reference codon_start is c_ref, the transferred value is:

**c_query = 1 + ((c_ref − 1 − m) mod 3)**. (2)

For example, removing one 5′ coding base from a reference with c_ref = 1 gives c_query = 3. An unchanged CDS retains the reference offset, including when the reference itself is partial. This calculation describes truncation relative to the annotated coding structure; it does not repair frameshifts caused by internal insertions or deletions. Such changes require additional checking and, where appropriate, manual correction.

Qualifier inheritance uses an explicit whitelist containing product, gene, gene_synonym, EC_number, and note. Reference-specific identifiers and derived attributes outside the whitelist, including protein_id, locus_tag, db_xref, and translation, are not copied. The software recalculates codon_start and rewrites matching complete cds or complete sequence phrases when a retained feature is partial. This text rule does not interpret every possible completeness claim in free text, and descriptive qualifiers remain subject to reference suitability and review.

The translation table used for internal checking is selected from a user override, a usable reference qualifier, or the preset fallback, in that order. A difference between an available reference table and the selected table produces a warning. If no table can be selected, translation-based checks are skipped with an explicit issue. Operational selection from a preset is not equivalent to independently verifying the correct genetic code for the query organism.

The current feature-table output omits transl_table even when it was used internally. Consequently, a successful internal translation check does not establish that the submission system will translate the exported annotation using the same table. Non-standard-code and mitochondrial cases require explicit verification of the code applied to the final submitted record.

### 2.7. Structured validation and review

Validation checks sequence identifiers, coordinate bounds, the presence of transferable features, and feature boundaries in or immediately adjacent to runs of at least five N bases. For each CDS with a usable translation table, intervals are joined in reading orientation and translated after applying codon_start. Trailing incomplete codons are omitted from translation, while a non-partial 3′ end whose coding length is not divisible by three is flagged. Internal termination codons, selected start/stop inconsistencies, and protein similarity to the corresponding reference CDS are also assessed.

The reference CDS used for a transferred feature is identified through its retained reference-coordinate provenance rather than its index in the feature list. This avoids pairing a retained CDS with a preceding CDS that was not transferred. Protein comparison uses a global pairwise alignment with the same numeric scoring settings as the nucleotide aligner. Reported protein identity is calculated over paired residues in aligned blocks; gap columns are excluded from its denominator. Values below 95% produce a warning.

The default nucleotide threshold is 97%. For coding features, the gate aggregates matching and paired bases over the mapped coding segments. For non-coding results, it uses the full set of paired mapping positions. Neither calculation is a gap-inclusive whole-sequence identity measure. The provenance report also stores the overall mapping identity, which can differ from the coding-specific gate. A missing reference context is explicitly reported rather than treated as evidence of high similarity. These thresholds are software settings, not fungal species-delimitation criteria or calibrated probabilities of correctness.

Issues are assigned error, warning, or information levels. A result is red when it contains an error, yellow when it contains a warning but no error, and green otherwise. In the graphical workflow, edits undergo revalidation, syntactically invalid edits block export, and red results require explicit confirmation before export. Confirmation is bound to the adopted sequence, reference, annotation, issues, and relevant settings, so changes invalidate it. A confirmation records acceptance for review purposes; it does not remove the reported biological problem. The command-line interface can write non-empty flagged annotations for manual review, emits a warning, and returns a non-zero status when red results occur. It does not impose the same interactive confirmation step.

### 2.8. Export and project persistence

Each exported annotation is represented as a five-column feature table with its query identifier. Complementary-strand intervals are written in reverse coordinate order, and multi-interval features use continuation lines before their qualifiers. Tables can also be combined into one file containing multiple Feature blocks. The graphical interface exports tables and saves a JSON project; the command-line interface additionally writes paired FASTA files and a CSV validation report. Results without transferable features do not produce empty table or FASTA artifacts.

Exported text is generated from the current feature objects, including reviewed changes. Batch publication uses staged outputs and an output manifest to manage replacement of earlier software-generated files while preserving manually modified files. This supports repeatable local file handling but does not constitute proof of submission acceptance.

Project files retain sequences, selected references, results, confirmations, settings, and task logs. Alignment context is not serialized. Restored annotations can be inspected and exported, but reannotation is required before context-dependent editing. Accordingly, project persistence preserves the recorded review state rather than a complete executable snapshot of every intermediate computation.

### 2.9. Proposed benchmark datasets and reference standard

**Evaluation status: the protocol below has not yet been executed.**

The primary benchmark will contain independently annotated fungal marker sequences representing [N_REAL] queries, [N_ISOLATES] isolates, [N_GENERA] genera, and [N_MARKERS] marker types. Initial sampling will emphasize tef1, rpb2, tub2, and LSU/SSU, with additional markers included only when appropriate references and independent annotation evidence are available. Mitochondrial and non-standard-code queries will form separate strata. Database-derived query records will not be used as their own transfer references.

Two experts will annotate each query independently using sequence, alignment, and coding evidence without access to the MycoFACT prediction. Disagreements will be adjudicated through [ADJUDICATION_PROCEDURE]. The standard will specify necessary feature types, exact interval boundaries, strand, compound structure, partialness, codon_start, and required qualifiers. Cases unresolved by the available evidence will be recorded separately, with reasons, rather than assigned a convenient prediction-derived truth label.

A controlled challenge set will introduce documented reverse complementation, terminal truncation, exon omission, coding and non-coding indels, ambiguous-base runs, and boundary deletions into independently selected templates. Structural changes will be accompanied by an explicit expected annotation or an expected need for manual review. Development and final evaluation templates will be separated by sequence cluster or taxonomic group. Repeated perturbations of one template will remain identifiable as related observations. A prospective laboratory set will assess naturally occurring workflow cases and submission preparation.

### 2.10. Proposed comparators, endpoints, and analysis

The benchmark will distinguish a fixed-reference condition, which evaluates transfer and checking, from a recommended-reference condition, which also evaluates reference retrieval and selection. Comparators will include expert manual annotation and a documented basic alignment-projection workflow. An existing annotation-transfer package will be included only if its supported input and annotation task match the test condition. GB2sequin and ITSx will be discussed or tested for their respective overlapping tasks, without treating format conversion or ITS extraction as interchangeable with the complete MycoFACT workflow.

The primary endpoint will be sequence-level complete-annotation accuracy: all required features, exact boundaries, strand, interval structure, partial flags, frame offsets, and required qualifiers must agree with the reference standard. Failure to generate an annotation remains a non-success in the overall denominator. Feature precision and recall, exact boundary accuracy, phase accuracy, and the proportion requiring manual revision will be reported separately. Boundary-tolerant scores will be supplementary and will not replace exact matching.

Risk detection will be evaluated against independently assigned error labels. Outcomes will include sensitivity, specificity, the rate of incorrect but unflagged outputs, and the fraction routed to review. A broad prediction alert will count as detected only under predefined rules linking the issue to the relevant error; merely producing any warning will not establish detection of every problem. Automatic predictions and expert-reviewed final annotations will be scored separately.

Workflow time will be measured with balanced task order and comparable participants or paired operator assignments. Active human time, remote-service waiting time, and local computation time will be reported separately. Time comparisons will require the same final correctness criterion. Effect estimates and 95% confidence intervals will be emphasized; resampling or models will account for clustering by isolate or template. Hardware, runtime dependencies, and analysis code will be frozen before final evaluation.

### 2.11. Proposed ablation and external compatibility assessment

Ablations will remove frame-offset recalculation, qualifier filtering, the distinction between coverage-related truncation and internal mapping failure, or validation. A further condition will replace reference recommendation with identity-only ranking. The same datasets and denominators will be used across conditions. Threshold sensitivity and failures will be examined by marker, reference divergence, intron structure, ambiguity, and coverage.

External assessment will separate internal checking, official format validation, portal import, and accessioned submission. Any table2asn assessment will use a recorded tool version and the required source metadata and submission inputs. Actual deposition will involve only eligible, genuinely generated laboratory sequences that require submission. Public benchmark records and synthetic challenge sequences will not be redeposited as newly sequenced records. The status of each external assessment will be reported explicitly as [EXTERNAL_VALIDATION_STATUS].

## 3. Results

### 3.1. Implemented annotation and review workflow

The inspected implementation provides a common processing route for multiple marker presets and both graphical and command-line entry points. The graphical workflow follows four stages: input and reference search, reference selection, annotation review, and export. It allows candidate-derived annotation variants to be inspected before adopting a result. Editing, validation messages, and an alignment view support coordinate review. The command-line workflow provides a route for local-reference processing and batch export without requiring online BLAST.

The implemented feature-transfer procedure preserves the distinction between missing reference sequence outside query coverage and mapping failure within the covered interval. It also keeps reference-specific identifiers outside the inherited qualifier whitelist and derives exported text from the current annotation state. These are implemented behaviors; the independent results below are required to establish their accuracy and practical benefit.

### 3.2. Independent annotation accuracy

**[RESULTS_PENDING — no accuracy measurements are currently available.]**

The final evaluation included [N_REAL] query sequences from [N_ISOLATES] isolates and [N_GENERA] genera. Under fixed-reference conditions, complete-annotation accuracy was [ACCURACY_FIXED; 95% CI], compared with [COMPARATOR_ACCURACY; 95% CI]. Under recommended-reference conditions, it was [ACCURACY_RECOMMENDED; 95% CI]. The difference between these conditions was [EFFECT_AND_CI], with [N_REFERENCE_ERRORS] cases attributed to unsuitable reference choice and [N_TRANSFER_ERRORS] to transfer or checking errors.

Across marker strata, exact boundary accuracy ranged from [LOWER_VALUE] to [UPPER_VALUE]. Strand, partialness, and codon_start correctness were [VALUES]. [N_NO_OUTPUT] queries produced no annotation; these remained in the overall denominator. Reviewed workflow accuracy was [REVIEWED_ACCURACY], reported separately from automatic output accuracy. Table 2 and Figure 3 will present the complete distribution, including unresolved and failed cases.

### 3.3. Partial and structurally challenging sequences

**[RESULTS_PENDING — the examples below specify reporting needs, not observed successes.]**

The challenge set contained [N_CHALLENGES] cases derived from [N_INDEPENDENT_TEMPLATES] templates. Results for reverse orientation, terminal truncation, and partial compound CDS features were [STRATIFIED_RESULTS]. In queries beginning within an intron, [N_CORRECT]/[N_TESTED] cases retained the expected coding intervals and frame offset. Coding indels and internal segment loss produced [DETECTION_RESULTS] and [UNFLAGGED_ERROR_RESULTS]. Cases with equally plausible alignments or divergent intron structure were [BOUNDARY_AMBIGUITY_RESULTS]. Representative correct and incorrect outcomes will be displayed with the independent expected annotation.

### 3.4. Risk detection and contribution of review

**[RESULTS_PENDING — no diagnostic performance or reviewer benefit is yet established.]**

Against the independently assigned error labels, issue-based screening achieved [SENSITIVITY] sensitivity and [SPECIFICITY] specificity. The rate of incorrect unflagged output was [UNFLAGGED_ERROR_RATE], while [REVIEW_FRACTION] of queries required review under the predefined routing policy. Experts changed [N_REVISED] annotations, and [N_RESIDUAL_ERRORS] errors remained after review. Figure 4 will report these outcomes by error type and distinguish detection, manual correction, and explicit acceptance without correction.

### 3.5. Workflow efficiency and external assessment

**[RESULTS_PENDING — no time saving or submission success is claimed.]**

Median active preparation time per query was [MYCOFACT_TIME] with MycoFACT and [MANUAL_TIME] with the comparator, corresponding to [PAIRED_EFFECT; 95% CI] at the shared final-correctness criterion. Remote waiting and local computation were [SEPARATE_TIMES]. Peak memory use and batch throughput were [RESOURCE_RESULTS] on [HARDWARE]. External checks produced [FORMAT_VALIDATION_COUNTS], [PORTAL_IMPORT_COUNTS], and, where applicable, [ELIGIBLE_SUBMISSION_OUTCOMES]. Non-standard-code cases showed [CODE_CONSISTENCY_RESULTS] between internal checking and the final record.

### 3.6. Ablation and limits of applicability

**[RESULTS_PENDING — all component contributions remain to be measured.]**

Removing phase recalculation changed complete-annotation accuracy by [EFFECT_PHASE], and removing qualifier filtering produced [QUALIFIER_ERROR_RESULTS]. The coverage distinction and validation modules changed review burden and unflagged errors by [EFFECTS]. Identity-only reference ranking resulted in [REFERENCE_SELECTION_RESULTS]. Threshold analyses showed [ACCURACY_COVERAGE_TRADEOFF]. Failures concentrated in [OBSERVED_FAILURE_CLASSES], defining the empirically supported scope of automatic use.

## 4. Discussion

### 4.1. Annotation preparation as a distinct laboratory task

MycoFACT treats submission-oriented annotation as a structured task with explicit evidence and review steps. Its design connects the feature model of an annotated reference to the coordinates and completeness of a new query, rather than treating reference retrieval or file serialization as sufficient. This is particularly relevant to partial coding markers, for which exon structure and frame offset must remain consistent after cropping and strand conversion.

The potential benefit is twofold: reducing repetitive coordinate preparation and making uncertain cases visible to the researcher. These benefits should be judged jointly. A short preparation time is useful only if the resulting annotation satisfies the required correctness criterion, and a conservative issue detector is useful only if its review burden is manageable. The independent benchmark, risk-detection analysis, and operator study will determine whether the implementation achieves this balance. [DISCUSSION_PENDING: replace this prospective statement with an interpretation of the measured effect sizes and uncertainty.]

### 4.2. Relationship to existing methods

The contribution of MycoFACT lies in adapting established components to a defined marker-annotation workflow. BLAST and local alignment are established methods, and reference-based feature transfer has a substantial prior literature. RATT demonstrates transfer at genome scale, whereas GB2sequin addresses conversion of existing annotations and ITSx addresses ITS extraction. Their different scopes inform which comparisons are meaningful; the present implementation does not establish superiority over these tools for their original tasks. [Altschul et al., 1990](https://doi.org/10.1016/S0022-2836(05)80360-2); [Smith and Waterman, 1981](https://doi.org/10.1016/0022-2836(81)90087-5); [Otto et al., 2011](https://doi.org/10.1093/nar/gkq1268); [Lehwark and Greiner, 2019](https://doi.org/10.1016/j.ygeno.2018.05.003); [Bengtsson-Palme et al., 2013](https://doi.org/10.1111/2041-210X.12073).

The mechanisms to examine here are strand-aware handling of partially represented compound features, recalculation of the CDS offset, controlled qualifier inheritance, and review tied to the current annotation. Ablation results are needed to determine which mechanisms contribute materially to correctness or efficiency. A technically plausible safeguard should not be presented as an empirically demonstrated improvement without that evidence.

### 4.3. Reference dependence and alignment ambiguity

Reference-guided annotation inherits uncertainty from the selected record. An absent feature cannot be recovered through coordinate transfer alone, and an incorrect reference boundary can be propagated even when sequence identity is high. Culture-related title cues and completeness phrases are useful for browsing but are not formal certification of biological validity. Reference selection therefore remains part of the scientific judgment involved in annotation.

The alignment acceptance rule introduces a further tradeoff. Requiring complete query consumption can reject contaminated or poorly trimmed ends, but it can also reject authentic query sequence not represented by the reference. A reference shorter than the query is currently rejected even when some insertions could be biologically valid. Repeats and alternative optimal alignments can create boundary ambiguity, and the current implementation does not quantify uncertainty across those alternatives. Divergent intron structures can also violate the assumption that reference intervals can be transferred reliably. The failure analysis must identify where such cases should be routed to expert review or a different method.

### 4.4. Validation is not a guarantee of correctness

The checks implemented in MycoFACT detect specified inconsistencies rather than establish complete biological validity. An incorrect exon boundary can preserve an open reading frame, and mapped-base identity can remain high despite problematic gaps. Protein comparison excludes gap columns, which further limits its interpretation as a comprehensive measure of structural agreement. The default similarity thresholds are operational settings and need empirical calibration for the evaluated task.

Genetic-code handling requires particular attention. The internal checker can select a table from the reference, override, or preset, but the exported table does not carry transl_table. In addition, selected endpoint checks use ATG and canonical termination triplets independently of the chosen code. Thus, internal translation and endpoint classification may behave differently in non-standard-code contexts. These cases should remain a separately assessed application scope until the final submission record and marker-specific behavior have been verified.

Human confirmation is likewise an audit event rather than a correction algorithm. A result accepted after review may still contain an error, and the command-line route can export flagged material for further examination. Green status means that the implemented checks did not raise an error or warning; it should not be interpreted as independent certification. Reporting unflagged errors and post-review correctness is therefore essential.

### 4.5. Reproducibility and future development

Local-reference processing offers a way to reproduce transfer independently of changing remote services. Publication reproducibility nevertheless requires frozen reference records, query datasets, preset definitions, runtime versions, and analysis settings. Saved projects preserve operational history but omit alignment context, so they must be complemented by inputs and executable reproduction instructions.

Future development could address alternative-alignment uncertainty, local curated reference collections, agreement across multiple references, genetic-code-aware endpoint classification, and explicit official-validation integration. Broader marker claims should follow independent evaluation rather than preset expansion alone. These extensions would strengthen the evidence available for review without changing the requirement that a researcher assess reference suitability and the biological meaning of the submitted annotation.

## 5. Conclusion

MycoFACT implements a graphical and command-line workflow for transferring and checking reference annotations on fungal marker sequences and preparing five-column feature tables. The implementation explicitly handles query orientation, partial compound coding features, frame offsets, and controlled qualifier inheritance, while exposing structured issues for review. Its appropriate scope is reference-supported marker annotation rather than species identification or de novo gene prediction. Independent accuracy, risk-detection, efficiency, and external-compatibility studies remain necessary to establish the quantitative benefits and supported application range of the workflow.

> Finalization instruction: after evaluation, replace the concluding evidence-status sentence with a measured, scope-limited conclusion supported by Sections 3.2–3.6. Do not remove the limitation without adding the evidence.

## Software and data availability

Source code is available from the [MycoFACT repository](https://github.com/yananzh/MycoFACT). The implementation described here is version 0.3.0, commit 89e3657. The archival software release will be identified by [SOFTWARE_ARCHIVE_DOI], and the software license by [CONFIRMED_LICENSE]. The benchmark queries, reference snapshots, independent annotations, data splits, analysis scripts, and per-sequence results will be deposited at [DATA_ARCHIVE_DOI]. Online-search records will include database names, search dates, and selected accession versions. Availability or access restrictions for prospective laboratory data will be described as [DATA_ACCESS_STATEMENT].

## Author contributions

[AUTHOR_CONTRIBUTIONS_USING_JOURNAL_OR_CREDIT_FORMAT].

## Funding

[FUNDING_STATEMENT_AND_GRANT_IDENTIFIERS].

## Competing interests

[AUTHOR_CONFIRMED_COMPETING_INTERESTS_STATEMENT].

## Acknowledgements

[ACKNOWLEDGEMENTS_CONFIRMED_BY_AUTHORS].

## References

1. Schoch CL, Seifert KA, Huhndorf S, et al. Nuclear ribosomal internal transcribed spacer (ITS) region as a universal DNA barcode marker for Fungi. *Proceedings of the National Academy of Sciences of the USA*. 2012;109:6241–6246. [doi:10.1073/pnas.1117018109](https://doi.org/10.1073/pnas.1117018109).
2. Stielow JB, Lévesque CA, Seifert KA, et al. One fungus, which genes? Development and assessment of universal primers for potential secondary fungal DNA barcodes. *Persoonia*. 2015;35:242–263. [doi:10.3767/003158515X689135](https://doi.org/10.3767/003158515X689135).
3. Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ. Basic local alignment search tool. *Journal of Molecular Biology*. 1990;215:403–410. [doi:10.1016/S0022-2836(05)80360-2](https://doi.org/10.1016/S0022-2836(05)80360-2).
4. Otto TD, Dillon GP, Degrave WS, Berriman M. RATT: Rapid Annotation Transfer Tool. *Nucleic Acids Research*. 2011;39:e57. [doi:10.1093/nar/gkq1268](https://doi.org/10.1093/nar/gkq1268).
5. Lehwark P, Greiner S. GB2sequin — A file converter preparing custom GenBank files for database submission. *Genomics*. 2019;111:759–761. [doi:10.1016/j.ygeno.2018.05.003](https://doi.org/10.1016/j.ygeno.2018.05.003).
6. Bengtsson-Palme J, Ryberg M, Hartmann M, et al. Improved software detection and extraction of ITS1 and ITS2 from ribosomal ITS sequences of fungi and other eukaryotes for analysis of environmental sequencing data. *Methods in Ecology and Evolution*. 2013;4:914–919. [doi:10.1111/2041-210X.12073](https://doi.org/10.1111/2041-210X.12073).
7. National Center for Biotechnology Information. Submission of annotation using a 5-column tab-delimited feature table. [Documentation](https://www.ncbi.nlm.nih.gov/genbank/feature_table/). Accessed 2 October 2026.
8. National Center for Biotechnology Information. BankIt Submitters: GenBank Submission Update. Published 26 May 2026. [Announcement](https://ncbiinsights.ncbi.nlm.nih.gov/2026/05/26/bankit-genbank-submission-update/). Accessed 2 October 2026.
9. Cock PJA, Antao T, Chang JT, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*. 2009;25:1422–1423. [doi:10.1093/bioinformatics/btp163](https://doi.org/10.1093/bioinformatics/btp163).
10. Smith TF, Waterman MS. Identification of common molecular subsequences. *Journal of Molecular Biology*. 1981;147:195–197. [doi:10.1016/0022-2836(81)90087-5](https://doi.org/10.1016/0022-2836(81)90087-5).

## Proposed figure legends

**Figure 1. MycoFACT annotation and review workflow.** FASTA queries enter reference search or local-reference processing, followed by reference selection, orientation-aware coordinate transfer, structured checking, and review. Insets show the reference-selection and annotation-review interfaces. The diagram distinguishes automatic computation from expert choices and displays the output differences between GUI and CLI. [FIGURE_NOT_YET_CREATED].

**Figure 2. Transfer of partial compound coding features.** Panels illustrate a partial reference CDS, truncation across coding intervals, and a reverse-oriented query. Reference and query coordinates are distinguished from the biological reading direction. Retained intervals, omitted out-of-coverage segments, partial endpoints, and codon_start are labeled. An internal mapping failure is shown separately from ordinary amplicon truncation. The examples are explanatory schematics, not empirical benchmark results. [FIGURE_NOT_YET_CREATED].

**Figure 3. Independent annotation accuracy and processing coverage.** Complete-annotation accuracy and exact boundary accuracy are shown by marker and reference condition, with 95% confidence intervals. No-output queries remain in the overall denominator. Additional panels distinguish automatic predictions from expert-reviewed results and classify failures by their independently assessed cause. [FIGURE_AND_DATA_PENDING].

**Figure 4. Risk detection, component contributions, and workflow time.** Panels report error-type detection, unflagged incorrect output, ablation effects, and paired active preparation time at a shared final-correctness criterion. Related perturbations are grouped by source template. Remote waiting is reported separately from active human time. [FIGURE_AND_DATA_PENDING].

## Proposed tables

**Table 1. Implemented capabilities and application scope.** Columns: input route; marker class; transferred feature types; frame/code checks; review behavior; output files; known constraints. Related tools are compared by supported task rather than unsupported universal yes/no claims.

**Table 2. Independent datasets and annotation outcomes.** Columns: marker; query count; independent isolate/template count; genus count; complete/partial counts; reference condition; exact complete-annotation successes; failed/no-output counts; 95% confidence interval.

**Table 3. Risk, efficiency, and external compatibility outcomes.** Columns: condition; error sensitivity/specificity; unflagged error rate; review fraction; final reviewed accuracy; active time; remote time; local time; official format-check outcome; portal-import outcome; eligible submission outcome. All entries are pending experiment.

## Proposed supplementary materials

- Supplementary Dataset S1: query identifiers, accession versions, provenance, and development/test allocation.
- Supplementary Dataset S2: frozen reference GenBank records and documented reference-selection conditions.
- Supplementary Dataset S3: independent feature annotations, expert disagreements, and adjudication records.
- Supplementary Methods S1: transfer rules, validation definitions, exact parameters, and reproduction instructions.
- Supplementary Results S1: per-query predictions, issues, failures, review changes, and external-check outcomes.
- Supplementary Results S2: ablation, threshold sensitivity, taxonomic generalization, and genetic-code strata.
- Supplementary Software S1: fixed release, runtime environment, and recorded engineering-check results.
