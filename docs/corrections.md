# Technical corrections

Negative historical TPSA values and ambiguous field order motivate fresh descriptors from archived structures. Computed MolLogP is distinct from PubChem XLogP. Experiments using the new descriptors require a separate methodological decision.

Rows 44 and 50 in 0702 retain lower bounds. Row 49 retains the archived original. The public screening export has no reference value and no accepted response there. PC10 and PC50 at 0902_ago row 78 are blank in screening mode. Reference values and separate calls require the local evidence file. Records requiring endpoint or material confirmation are withheld from numeric use. Two 1001 pool records sharing CAS and structure with experts have conflicting labels. Neither label is inferred. The historical 0907 implementation combines ER alpha agonist and antagonist only.

Fitness is assigned before selection. Selected and evaluated populations are recorded separately. Figure 4 input uses one representative. Scatter input requires matching run, assay, generation, position and membership. Repeated memberships retain separate occurrences. Undefined binary AUROC is missing. S5 ROC uses continuous regression scores without clipping. MSE and RMSE have distinct fields.

The S4 weighted sum replaces rank aggregation. Historical selection remains unverified. No statement about changed or unchanged conclusions follows from these checks.

## Outcomes and local review

original is the archived measurement string. severity is the gated endpoint. accepted_value rejects edits to active outcomes even for a B status caused by identifier or descriptor repair. corrected_value, correction_id, correction_source and correction_reason are reserved for reviewed corrections. There are no authorized replacement labels in this version. Keep bounds in operator and unit. Never treat a reference lead as an accepted value.

Local configs/review.tsv must be UTF-8 TSV with the following header. The toy row illustrates syntax only and is deliberately outside the valid seven-key set.

```tsv
test	row	cas	reference	operator	pc10	pc50	reason	source
demo	1	74-82-8	100	>			lower_bound	synthetic-table-row-1
```

Use the CAS from the archived validation table. Obtain the cited reports through DATA_AVAILABILITY.md. Review targets in src.prep.TARGETS cover 0701 rows 64 (value) and 69 (sample), 0702 rows 43 (material), 44 and 50 (bounds), 49 (sample and conditions), and 0902_ago row 78 (PC10 vs PC50). Source leads are not bundled. ICE uses the Data sheet and header names. Acute Oral Toxicity V1.0 lacks a separate route field. Any conflicting route, material or study evidence must be held. Database concordance is not primary-study verification. The historical ER alpha proxy for 0907 remains subject to author review.

Even an expert overlap with exactly the same outcome must retain only original. The previously populated severity on such excluded pool records is cleared. A legitimate zero remains in original and is distinct from missingness.
