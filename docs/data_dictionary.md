# Conversion schema

Each assay has four TSVs with headers. cas_sev_use.tsv retains all historical HTS records. validation_pubchem.tsv and validation_data.tsv contain the complete expert panel. all_data.tsv combines both in pool-first order. Use src.inputs.eligible to obtain candidate records. Never use row count as eligible count.

| Legacy column | Revised meaning |
|---|---|
| CAS | Outer whitespace trimmed. old_cas preserves the archived text. No date inference. |
| severity | Usable numeric value only. original preserves archived text. See operator, unit, reference, reference_unit, pc10 and pc50. |
| CanonicalSmiles | Archived structure. canonical is the isomeric RDKit representation. |
| xlogp | Empty until independently verified. mol_logp is RDKit Crippen MolLogP. |
| tpsa | RDKit TPSA in square angstroms. legacy_xlogp and legacy_tpsa preserve both previous fields. |

measurement_id is the assay, role and one-based old_row. It identifies an archival record, not a confirmed laboratory measurement. compound_id hashes intact canonical SMILES. inchikey is a structure key. Disconnected fragments are retained. Name and unit are empty where unavailable.

status A and B identify accepted HTS rows. B specifically flags whitespace repair or a negative historical TPSA. Recomputed descriptors apply to both. C excludes expert overlaps or unusable structures, D requires source review, E requires methodological judgment. An unexplained exclusion fails validation. primary_reason provides a mutually exclusive reason. observations lists overlapping evidence, including descriptive features that are not exclusions. A multicomponent representation alone cannot distinguish a salt from a formulation.

eligible and quantitative_ready are binary gates for this provisional input definition. panel_member identifies archived expert membership even when the label is withheld. source_table_checked indicates a targeted reference comparison, not proof of matching specimen or conditions. source_certified refers only to primary-study verification. source_status records the archival review state.

## Expert adjudication

The status column describes the first screening pass only. Use evidence_class and decision for expert decisions. A means primary study and conditions verified. B means archived endpoint and unambiguous database linkage under the study definition. C lacks sufficient evidence. D is censored. E has unresolved sample identity. F indicates a conflict or heterogeneous responses requiring review. F is not proof of an erroneous measurement. Only A/B experts may have quantitative_ready=1, and no expert is eligible for candidate sampling. source_count counts related database records, not verified independent observations. structure_group combines assay and structure. representative is populated only for a confirmed repeated measurement.

The eight flags returned by src.usage.permissions are panel_membership, structure_eligible, descriptor_eligible, overlap_check_eligible, binary_label_eligible, quantitative_value_eligible database_verified and primary_source_verified. Class B indicates a database match, class A requires original study conditions. For 0907, 1001 and 1002 the reviewed panel has no eligible toxicity endpoints. A baseline-only screen cannot establish specimen identity. Never use a screening panel as a verified panel.
