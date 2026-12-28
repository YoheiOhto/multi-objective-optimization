# Draft input and software corrections

The comparison base is [81dee04f](https://github.com/mizuno-group/multi-objective-optimization/tree/81dee04fb8581b4401553483c2b58d3d297dc9ff). Its use as the actual publication run is unconfirmed. All historical result files are preserved. Results have not been recomputed or revalidated with these inputs.

- Added local conversion for 52 assay tables with headers, measurement and structure identifiers, explicit eligibility, separate descriptor definitions and source-review fields. Old numerical fields remain traceable. Seven upstream reference tables remain historical.
- Excluded expert overlaps from candidates. Retained all records in duplicate groups for adjudication. A repeated structure is insufficient evidence for merging specimens.
- Added reproducible input conversion, checked matrix indexing, fixed-size population management, occurrence matching, probability-based ROC and missing single-class AUROC.
- Reworked eleven notebooks as opt-in workflows. See docs/functions.tsv for incompatible changes, partial functions and optional dependencies. These notebooks do not reproduce the publication's exact study protocol.

- Published only conversion controls and input inventory under configs/repair. The 52 corrected tables are generated locally. Added separate standard and concordant selection modes. Existing result and archival input files are unchanged.

- Require exact converted file inventories including counts.tsv, recompute SHA-256 and support independent manifest pinning. Earlier exports need fresh conversion. Bind new generation histories to the originating lookup and reject unavailable endpoints before fitting. No real experiments were repeated.

- Rebuild and compare archived records during verification, route active labels through one gate, split database and primary evidence permissions, bind history occurrences and figure inputs, and use numeric statistics before display sampling. Input conversion uses the CPU-only requirements file. New provenance, correction fields and history identifiers require new outputs. No study outcomes were recomputed.
