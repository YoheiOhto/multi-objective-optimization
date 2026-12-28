# Exploring multi-objective trade-offs in reference compound selection for validation studies of toxicity assays

[Journal of Cheminformatics, DOI 10.1186/s13321-026-01370-8](https://doi.org/10.1186/s13321-026-01370-8)

## Review status
See [Supporting Information implementation](docs/reproducibility.md) for future S2–S5 analyses. Rebuild old lookup inputs before use. Run python verify_si.py for synthetic checks.

The [public baseline 81dee04f](https://github.com/mizuno-group/multi-objective-optimization/tree/81dee04fb8581b4401553483c2b58d3d297dc9ff) preserves the earlier code and data. Its identity as the actual publication run is unconfirmed. The 1,030 historical results in that baseline are separate from this fork. No result files are changed here. No search, training, inference, statistical analysis or figure generation has been repeated on study data. Reproduction of the published results with these changes remains unverified.

This change adds conversion metadata and excludes all mixed-source exports. The existing fork tables are legacy inputs. The separately reviewed candidate tables preserve all 75,761 pool records and 402 expert records. Of the pool rows, 72,767 pass the provisional eligibility checks. The other 2,994 remain traceable. All 402 expert memberships are retained. Use src.usage.permissions for each endpoint. Of 48 supported values, 39 are binary and nine continuous. Database evidence is distinct from primary-study confirmation. Do not train on every row of all_data.tsv.

## Reproducibility

Use CPython 3.12.3 on Linux x86-64 in a clean environment at the repository root.

```sh
python -m pip install -r requirements.txt
python -m pip install -r requirements-analysis.txt
python verify.py

```

The verification script uses synthetic records. For conversion alone install only requirements.txt and skip the optional analysis checks. Use a fresh checkout with LF line endings and a destination that does not yet exist. The archived input blobs in this branch match the linked baseline. Only use inputs you are authorized to process.

```sh
python -m src.prep convert converted --baseline .
python -m src.prep verify converted
python -m src.release converted units-standard
python -m src.release converted units-concordant --mode concordant
```

[Selection modes and field permissions](docs/release.md) explain both exports. This screening run holds all expert outcomes. See DATA_AVAILABILITY.md for evidence mode. None of these conversion or verification commands trains on real data, regenerates figures or builds full matrices. Install requirements-analysis.txt separately for optional analysis functions. Run python verify_analysis.py for mock generation evaluation, synthetic plotting and Optuna. See [access conditions](docs/rights.tsv), [evidence inputs](DATA_AVAILABILITY.md) and the [cell inventory](docs/cell_map.tsv). Read [changes](CHANGELOG.md), [data availability](DATA_AVAILABILITY.md), [schema](docs/data_dictionary.md), [corrections](docs/corrections.md), [notebook differences](docs/functions.tsv) and [reproduction limits](docs/reproducibility.md).

The workflow in docs/synthetic-ci.yml is an inactive template for authorized maintainers. The converted folder and evidence annotations must remain local.

Store the manifest SHA-256 printed at conversion outside the export. Verification now includes counts.tsv. Regenerate older exports into a fresh directory. See [integrity and operation limits](docs/release.md#integrity-and-compatibility).
