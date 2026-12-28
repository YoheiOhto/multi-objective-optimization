# Local evidence and release boundary

The combined exports are for internal review. No permission to redistribute all source or derived records is assumed. See [source review](docs/rights.tsv). Omit unverified tables, annotations and source files from public distribution.

For offline regeneration, obtain an unmodified public baseline at 81dee04f. From [ICE](https://ice.ntp.niehs.nih.gov/) request the original Acute_Oral_Toxicity.xlsx v1.0 and DART.xlsx v2.0. Place them under the evidence root in data/raw. Obtain the original [ToxCast release](https://www.epa.gov/comptox-tools/exploring-toxcast-data) from the study archive and confirm its version before using data/processed/toxcast/m5dat.tsv. Ask the authors for data/raw/validation_test_cas/{test}.csv and data/processed/{test}/{cas_sev,cas_not_in_whole,validation}.tsv. Verify archival hashes. Do not substitute a fresh lookup for an original PubChem record.

Reference leads are [07-01](https://jacvam.jp/files/list/07/07_01_all.pdf#page=761), [07-02](https://jacvam.jp/files/list/07/07_02_all.pdf#page=38) and [09-02](https://jacvam.jp/files/list/09/09_02_all.pdf#page=49). The original workbooks, private provenance and annotated source extracts are not bundled. Without these inputs, the baseline conversion without --evidence is an earlier screening stage only.

Evidence mode requires --evidence ../evidence and an independently verified local configs/review.tsv (tab-separated header test, row, cas, reference, operator, pc10, pc50, reason, source). Never publish the local evidence. The m5dat release is unresolved. Check counts.tsv, manifest.tsv and python -m src.prep verify converted. A baseline-only run cannot certify the full adjudication.

See [field-level decisions](docs/release.md). Use python -m src.prep convert converted-evidence --baseline . --evidence ../evidence with a reviewed, locally held seven-row annotation table. Verify with python -m src.prep verify converted-evidence. The exact internal annotations and mixed-source tables are excluded. Public conversion is a screening reconstruction, not an independent certification of source records.
