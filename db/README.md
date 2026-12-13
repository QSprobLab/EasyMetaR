# Database formats

Two CSV formats are used by the v2 workflow. Example files:
`db/target_db_template.csv` (target DB) and `db/msms_lib_template.csv`
(MS2 reference library).

## Target database (`--db` of `extract_targets_pra_allmsms.py`)

Required columns:

| column | type | notes |
|---|---|---|
| `compound_name` | text | unique display name |
| `MonoisotopicMass` | float | neutral monoisotopic mass (Da) |

Recommended columns:

| column | notes |
|---|---|
| `Molecular_Formula` | used for isomer clustering |
| `inchikey` | preferred unique identifier; used for isomer grouping and DB merging |
| `RT_pos`, `RT_neg` | reference retention times (minutes); leave empty if unknown |
| `RT_pos_source`, `RT_neg_source` | provenance (`measured`, `learned_from_QC`, `predicted`, ...) |
| `HMDB_ID`, `KEGGID`, `smiles`, `origin` | identifiers carried into `feature_info.csv` |
| `Fragments`, `Fragments_neg` | semicolon-separated m/z values (predicted or reference MS2) |
| `frag_source` | e.g. `fiora_predicted`, `KEGG_MetEx_predicted`, `experimental` |

Adducts are generated automatically by the extractor (`[M+H]+`, `[M+Na]+`,
`[M+K]+`, `[M+H-H2O]+`, `[M+ACN+H]+`, `[2M+H]+` for positive; `[M-H]-`,
`[M+Cl]-`, `[M+FA-H]-`, `[M+Ac-H]-`, `[M+Na-2H]-`, `[M+K-2H]-` for negative) —
do not add adduct rows manually.

## MS2 reference library (`--db` of `validate_by_msms.py`)

A flat table, one row per compound (a single representative spectrum):

| column | notes |
|---|---|
| `compound` (or `compound_name`/`Name`) | matched to target `compound_name` |
| `adduct` | one of the adduct labels above; empty = infer from `precursor_mz` |
| `precursor_mz` | precursor m/z of the library spectrum (optional; if absent, `MonoisotopicMass` + adduct are used) |
| `Fragments` (or `fragments`/`Fragment`) | semicolon/comma-separated fragment m/z; empty → precursor-only evidence (Level 4) |
| `lib_source` | optional provenance column written by `build_combined_msms_lib.py` |
| `RT_pos`/`RT_neg` | optional; used only when `--qc_evidence` is not supplied |

`msp_to_msms_db.py` converts an NIST MSP file into this format; fiora
predictions can be exported in the same shape.

## QC RT anchors (`--qc_evidence` of `validate_by_msms.py`)

Output of `serum_rt_anchors.py`; one row per compound:

| column | notes |
|---|---|
| `compound` | compound name |
| `rt_anchor_min` | measured RT of the compound in the QC injection (minutes) |
| `rt_anchor_n` | number of QC spectra supporting the anchor |
| `precursor_mz`, `adduct` | best-matching precursor |
| `n_matched_frags`, `frag_coverage` | fragment support of the anchor |

When `--qc_evidence` is supplied, MS2 evidence from the QC injections is
transferred to a sample feature only if the feature's RT is within
`--ms2_rt_window` (default 0.5 min) of the anchor.
