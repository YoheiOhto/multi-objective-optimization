# Rebuilding inputs from the archived tables

Run the commands in README from the repository root. The converter checks 52 Git blob identities before interpreting row numbers. The baseline is read only. Git blob IDs here identify files, not chemical structures. Keep line endings unchanged. Do not load the legacy TSVs as corrected training data. The notebooks use converted/ and require the new schema.

## Selection modes

Within each assay, match expert CAS or canonical isomeric SMILES first (59 pool rows). Retain all measurements, including 2,935 other rows with repeated structures. Of those, 812 have conflicting outcomes. Do not take their mean, vote or maximum. The remaining 2,123 records share labels within 985 groups. Agreement is not proof of specimen identity.

- standard (default): 72,767 eligible records before any independent holdout.
- concordant (opt-in): 73,752 structural units. Add only eligible duplicate groups with the same exact endpoint, compatible flags and no expert overlap. Each has one structure ID and all original measurement IDs. No single CAS is designated as the source of a pooled unit.

The export command writes 13 local TSVs for each mode. To select the alternative in the lookup notebook, pass candidate_mode='concordant' to build_lookup with separately approved design, normalization and holdout IDs. The alternate IDs are unit/ followed by assay/compound_id. The standard route remains the default. Source rows stay in converted/. Do not compare a new lookup to old results as if the inputs were identical.

## Expert permissions

|Flag|Archived evidence mode|Baseline-only conversion|
|---|---:|---:|
|panel_membership|402|402|
|structure_eligible|392|392|
|descriptor_eligible|392|392|
|overlap_check_eligible|402|402|
|binary_label_eligible|39|0|
|quantitative_value_eligible|9|0|
|database_verified|48|0|
|primary_source_verified|0|0|

These are expected counts from the internal review. The legacy source_verified column of the count control file refers only to the archived B matches in this baseline. None of the 48 was certified against a primary publication and all measurement conditions. The 39 ToxCast calls are binary. The nine LD50 values are continuous. No eligible toxicity value exists for panels 0907, 1001 or 1002. A missing endpoint produces an unavailable status or a missing toxicity component. Do not impute zero or chance performance. src.usage.assessment requires an intact panel unless allow_subset=True is supplied.

## Column and process boundaries

|Fields or operation|Release decision|
|---|---|
|Input paths, Git identifiers, assay counts, row-index restrictions|A for this project's metadata. See configs/repair. Restrictions mark ten unresolved specimen links and two lower bounds. No source values included.|
|CAS and original labels, names, units, PC10/PC50, citations, assay records|C for mixed ICE, JaCVAM, ICCVAM, JRC and ECHA sources. Retain locally. Confirm endpoints and rights per supplier.|
|ToxCast and ToxRefDB|EPA open releases may be reusable with attribution. The exact legacy version and all third-party additions are unconfirmed here. Treat mixed rows as C.|
|Archived SMILES, original xlogp and tpsa|C. Check PubChem depositor terms and provenance. Historic headings alone cannot identify the descriptors.|
|Canonical SMILES, InChIKey, Morgan, MolLogP and TPSA|Local RDKit calculation provided. Recalculation does not establish redistribution rights for a collection of derived records. Mixed exports remain C.|
|Measurement IDs, compound IDs, conflict, eligibility and unit files|Generate locally. Full linked exports remain C pending source review.|

The raw CAS field is kept in old_cas. Strip surrounding whitespace and validate format and check digit. Never infer a date-converted CAS or remove leading zeros. Canonicalization preserves specified stereochemistry and disconnected fragments. A matching fingerprint alone cannot exclude a candidate. Recompute Crippen MolLogP and TPSA from structure, reject negative regenerated TPSA and keep archived columns separately. The baseline-only workflow stores bounds as operators and holds all expert outcomes. It does not reconstruct the original source annotations. See DATA_AVAILABILITY.md for the evidence files. Run conversion only into new paths. Failed conversions must not be used. Validate the 52 views and compare counts and file hashes locally before use.

## Integrity and compatibility

Conversion writes counts.tsv before manifest.tsv. The manifest covers the four views for each of 13 assays plus counts.tsv and provenance.json. Keep the printed manifest SHA-256 in a separate trusted record. To verify against that record, run:

```sh
python -m src.prep verify converted --manifest-sha256 "$TRUSTED_SHA256"
```

Without a separately trusted value the manifest checks consistency only. It cannot authenticate a coordinated rewrite of files and hashes. The verifier expects the exact generated file set and order, including LF endings. Keep notes and notebook checkpoints outside this directory. Earlier exports including those from 9cd498e omit counts.tsv from the inventory. Preserve them as historical exports and convert again to a new destination. Do not update their hashes in place.

## What the baseline screen permits

|Operation|Behavior with no expert outcomes|
|---|---|
|GA candidate input|Standard and concordant units use eligible pool outcomes only. Search needs explicit approved settings.|
|Structure and property scores|Use assessment with the declared scope before calling scores. A complete panel request is unavailable if any member is ineligible. Explicit structural subsets must report missing IDs.|
|Toxicity diversity|Pool panels require finite eligible outcomes. The third component returned by scores is None when an expert response is missing. The three-objective fitness function rejects it.|
|Expert comparison|Only the eligible structural and property components can be compared. No overall rank, toxicity comparison, model fit or ROC based on missing expert labels.|
|Generation evaluation|Only matched candidate histories in complement mode. Supply the checkpoint from future_search and the exact lookup used for that run. Independent-test settings cannot evaluate search members.|
|Plot inputs|Join by occurrence and membership. Missing scores require a reason. A paired plot with no valid observations is rejected. Never plot a missing endpoint as a numeric baseline.|

For expert endpoints follow DATA_AVAILABILITY.md. Obtain the matching ICE workbooks or archived ToxCast release, local validation tables and a checked seven-row source review. Verify identity, assay, dose units, censoring and endpoint definition before enabling evidence mode. Database linkage alone does not establish primary-study verification. Do not edit eligibility flags by hand.

The public screen writes an empty representative column to match the evidence schema. An empty source_count means that no external record search was performed. A numeric zero means that a search returned no matching records. Older screening exports omitted representative and wrote a placeholder zero. They are not evidence of a failed source match.

## Audit trail

The inventory covers 52 tables, counts.tsv and provenance.json. It excludes itself. Keep all logs outside the export. Verification replays transformations from the repository baseline with pinned Git blob IDs. Keep that tree unchanged. Evidence verification also requires GA_EVIDENCE pointing to the same local sources. The Python, RDKit and NumPy versions and control hashes must match. A failed conversion has no usable completion guarantee. Verify before use.

The archived duplicate counts have different denominators. Of 75,761 pool records, 2,943 repeat a canonical structure within the assay pool. For 832 pool records, the same structure has multiple original outcomes when expert measurements are included. Expert overlap takes priority for 59 records, including eight repeated structures and twenty outcome conflicts, four with both. Thus 2,935 are held, including 812 discordant records. The alternative 985 units preserve all 2,123 measurements. They are a sampling option only. Shared endpoints and structures do not prove identical specimens, conditions or units. Blank units remain unknown.

The correlation workflow uses all valid joined occurrences for inference and a seeded subset for display. Select occurrences or reject repeated membership before sampling. Ties use SciPy ranks. Two observations can define a coefficient without a usable p-value. Positive class is 1 with threshold 0.5. Probability ROC and undefined single-class AUC are handled separately. Use maximize for scikit-learn scorers including negative error scorers. The candidate scale is for GA selection. Model tuning uses grouped training folds. No evaluation panel is used to fit a predictor transform.
