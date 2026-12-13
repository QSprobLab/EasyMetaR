# MSI confidence-level annotation workflows (v2)

This document describes the upgraded (v2) annotation workflow added in the
`feature/msi-confidence-workflows` contribution. It supersedes the original
three-script pipeline (`extract_targets_pra.py` → `fill_and_tic.py` →
`postprocess_qc_rsc.py`) for studies that need **MSI confidence levels**
(Level 3 / Level 4) and multi-scenario MS2 handling.

```
 raw .d ──MSConvert──► .mzML/.mgf
                          │
        ┌─────────────────┴──────────────────┐
        │ 1. extract_targets_pra_allmsms.py  │  MS1 target extraction
        │    (per polarity, RT-aware)        │  → targets_{mode}_filtered.csv
        └─────────────────┬──────────────────┘
                          │
        ┌─────────────────┴──────────────────┐
        │ 2. validate_by_msms.py             │  MS2 annotation + MSI level
        │    (mzML / MGF, QC-evidence mode)  │  → *_validated.csv
        └─────────────────┬──────────────────┘
                          │
        ┌─────────────────┴──────────────────┐
        │ 3. annotate_msms_to_targets.py     │  merge MS2 onto targets
        │    (pos-only or pos+neg)           │  → *_annotated.csv
        └─────────────────┬──────────────────┘
                          │
        ┌─────────────────┴──────────────────┐
        │ 4. postprocess_qc_rsc.py           │  feature table + feature info
        │    (MSI propagation, evidence tier)│  → feature_table.csv / feature_info.csv
        └────────────────────────────────────┘
```

## 1. Confidence definitions

| Level | Criterion (default v2 rules) |
|---|---|
| **Level 3** | MS2 evidence: same precursor adduct within `--precursor_ppm_tol` (20 ppm by default), ≥ `--min_matched_frags` (2) matched fragments within `--frag_tol_ppm` (20 ppm), fragment coverage ≥ `--min_frag_coverage` (0.5), **and** the compound is not isomer-ambiguous (see below). |
| **Level 4** | Accurate mass + RT only, or precursor-only MS2 match; no fragment-level evidence, or isomers not distinguishable. |

`validate_by_msms.py` writes both a per-row `msi_level` and, in
`annotate_msms_to_targets.py`, a compound-level `msi_level_compound`
(strongest evidence among all features of the same compound). Use the
compound-level value when reporting one level per named metabolite, and the
row-level value when reporting per feature.

### Isomer handling

Compounds sharing a molecular formula are clustered; a cluster is
**RT-resolvable** only when its members are separated by more than
`--rt_resolvable_min` (default 0.6 min, applied to the RT spread of the
matched features). If a compound shares its formula with another compound and
the matched features do not resolve them, the MSI level is capped at Level 4
even when fragments match (prevents over-stating isomers such as
retinal/retinol-like pairs or lipid regio-isomers).

`--allow_msi_level2` exists for legacy compatibility but is **off by default**:
Level 2 requires authentic reference spectra, which predicted libraries
(fiora, KEGG MetEx) do not provide.

## 2. Evidence tiers (postprocess)

`feature_info.csv` contains an `evidence_tier` column:

| tier | meaning |
|---|---|
| `MS2_fragments` | ≥1 matched fragment at the feature's RT |
| `MS2_precursor_only` | precursor matched, no fragment matched |
| `MS1_mass_RT` | no MS2 evidence; mass + RT matching only |

## 3. Scenario A — dual-polarity tissue with dedicated QC-MS/MS files (e.g. Peyer's patches)

Layout:

```
data/pos/{AD,BLK,control,QC,...}/*.mzML     # MS1 only for biological samples
data/pos/MSMS/QC_MSMS_1.mzML                # MS1 + DDA MS2, 3 QC injections
data/neg/...                                # same for negative mode
db/ms1_polar_db_RT_final.csv                # target DB with RT_pos/RT_neg
db/msms_lib_pos.csv, db/msms_lib_neg.csv    # MS2 reference libraries
```

```bash
# 1) MS1 extraction per polarity
python script/extract_targets_pra_allmsms.py --mode pos \
  --db db/ms1_polar_db_RT_final.csv --work_dir data/pos \
  --mz_tolerance 10 --mz_bias_ppm 7 --rt_tolerance 0.3 \
  --abs_int_threshold 1000 --min_scans 5 --rt_min 0 --rt_max 25 \
  --n_workers 8 --output_suffix _filtered

python script/extract_targets_pra_allmsms.py --mode neg ... --output_suffix _filtered

# 2) MS2 validation (QC-MS/MS files are auto-mapped per group/sample)
python script/validate_by_msms.py --targets targets_pos_filtered.csv \
  --db db/msms_lib_pos.csv --work_dir data/pos --mode pos \
  --ms2_source auto --ms2_rt_window 0.5 --precursor_ppm_tol 20 \
  --frag_tol_ppm 20 --min_ms2_intensity 100 --min_matched_frags 2 \
  --min_frag_coverage 0.5 --n_workers 8 --output_suffix _final

# 3) merge MS2 results onto targets (pos + neg)
python script/annotate_msms_to_targets.py \
  --pos_targets targets_pos_filtered.csv \
  --pos_summary targets_pos_msms_summary_final.csv \
  --neg_targets targets_neg_filtered.csv \
  --neg_summary targets_neg_msms_summary_final.csv \
  --pos_output targets_pos_filtered_annotated.csv \
  --neg_output targets_neg_filtered_annotated.csv

# 4) feature table + info (MSI levels, evidence tiers, isomer groups)
python script/postprocess_qc_rsc.py \
  --pos targets_pos_filtered_annotated.csv \
  --neg targets_neg_filtered_annotated.csv \
  --db db/ms1_polar_db_RT_final.csv \
  --output-tab feature_table.csv --output-info feature_info.csv
```

Notes:
* If a QC sample is also listed as a biological group directory, exclude it
  from downstream statistics, or drop it from the work_dir.
* `--qc_evidence` (see Scenario B) is not needed when MS2 is acquired per
  sample/group.

## 4. Scenario B — single-polarity plasma/serum, MS1-only biological samples,
MS2 from interleaved QC DDA

Typical layout (e.g. mouse serum):

```
serum/pos/{AD,Control,FN041,LGG,LP}/*.mzML   # ~3400 MS1 spectra each, NO MS2
serum/pos/QC/QC{1,2,3}.mzML                  # ~240 MS1 + ~1160 MS2 per injection
serum/mgf/*.mgf                               # optional export of the same MS2
```

Two problems must be solved before extraction:

1. **QC chromatograms are too sparse to learn an RT reference** (only ~20 peaks
   per MS1 scan). Do not use `learn_rt_from_qc.py` for such data.
2. **MS2 exists only in QC injections**, so fragments cannot be matched
   per-sample and must be transferred at the compound level.

Workflow:

```bash
# 1) compound-level RT anchors from the QC DDA MS2 (mzML or MGF input)
python script/serum_rt_anchors.py \
  --qc_dir serum/pos/QC \                # or: --mgf_dir serum/mgf
  --db db/ms1_polar_db_RT_final.csv \
  --lib db/msms_lib_combined_pos.csv \
  --out db/rt_anchors.csv \
  --precursor_ppm 15 --min_frags 2 --min_cov 0.5

# 2) MS1 extraction (tighter mass tolerance because no RT reference catalogue)
python script/extract_targets_pra_allmsms.py --mode pos \
  --db db/ms1_polar_db_RT_final.csv --work_dir serum/pos \
  --mz_tolerance 5 --rt_tolerance 0.5 --rt_min 0 --rt_max 25 \
  --abs_int_threshold 500 --rel_int_threshold 0.001 --min_scans 3 \
  --no_rt_correction --n_workers 8 --output_suffix _filtered

# 3) QC-evidence MS2 validation: fragments from QC are transferred to sample
#    features only when |RT_feature - RT_anchor| <= --ms2_rt_window
python script/validate_by_msms.py --targets targets_pos_filtered.csv \
  --db db/msms_lib_combined_pos.csv --work_dir serum/pos --mode pos \
  --ms2_source msms_dir --ms2_dir serum/pos/QC \
  --qc_evidence db/rt_anchors.csv --ms2_rt_window 0.5 \
  --precursor_ppm_tol 20 --frag_tol_ppm 20 --min_matched_frags 2 \
  --min_frag_coverage 0.5 --n_workers 6 --output_suffix _serum

# 4) pos-only annotation: simply omit the --neg_* arguments
python script/annotate_msms_to_targets.py \
  --pos_targets targets_pos_filtered.csv \
  --pos_summary targets_pos_msms_summary_serum.csv \
  --pos_output targets_pos_filtered_annotated.csv

# 5) feature table + info (no --neg argument)
python script/postprocess_qc_rsc.py \
  --pos targets_pos_filtered_annotated.csv \
  --db db/ms1_polar_db_serum_pos.csv \
  --output-tab feature_table.csv --output-info feature_info.csv
```

Expected behaviour with this data type:
* 0 MS2 in biological samples → `msms_confidence = NoMS2` for nearly all rows;
* Level 3 appears only for compounds whose QC anchor RT matches a sample
  feature within 0.5 min and for which fragments matched;
* QC files must not be included as biological samples in statistics.

## 5. Scenario C — MGF-only MS2

`validate_by_msms.py` and `serum_rt_anchors.py` accept `.mgf`:

```bash
python script/validate_by_msms.py ... --ms2_source msms_dir --ms2_dir mgf_dir
python script/serum_rt_anchors.py --mgf_dir mgf_dir --db ... --lib ... --out ...
```

MGF parsing details: `RTINSECONDS` is converted to minutes; `PEPMASS` first
value is the precursor; fragment lines are `m/z intensity`; CE is read from
`CE=` when present. Empty (0-byte) MGF files are skipped without error, so
partially failed conversions do not abort the run. mzML and MGF for the same
injection give the same annotation results (verified on QC DDA data); use
whichever export is complete.

## 6. Scenario D — augmenting the reference library

Predicted spectra can raise coverage when authentic MS2 libraries are sparse,
at the cost of Level 2 eligibility (see §1).

```bash
# 1) KEGG for MetEx workbook: fill exact mass + predicted [M+H]+ fragments
python script/fill_db_from_kegg.py        # expects db/KEGG for MetEx.xlsx

# 2) combine fiora-predicted spectra with KEGG-predicted spectra
python script/build_combined_msms_lib.py  # → db/msms_lib_combined_pos.csv
```

`build_combined_msms_lib.py` adds a `lib_source` column
(`fiora_predicted` / `KEGG_MetEx_predicted`) so validation results can keep
the provenance of each match. The KEGG workbook is not distributed with this
repository (license); place it at `db/KEGG for MetEx.xlsx` if you have it.

## 7. Parameters that matter

| Parameter | Script | Typical | Effect |
|---|---|---|---|
| `--mz_tolerance` / `--mz_bias_ppm` | extract | 5–10 ppm / 0–7 | too wide → false targets at isobaric masses |
| `--rt_tolerance` | extract | 0.3 min | requires reliable DB RT values |
| `--abs_int_threshold` / `--rel_int_threshold` | extract | 500–1000 / 0.001–0.01 | drop noise peaks |
| `--min_scans` | extract | 3–5 | minimum consecutive scans |
| `--ms2_rt_window` | validate | 0.5 min | max |ΔRT| for QC-evidence transfer |
| `--precursor_ppm_tol` | validate | 15–20 ppm | parent-ion agreement |
| `--frag_tol_ppm` | validate | 20 ppm | fragment m/z agreement |
| `--min_matched_frags` / `--min_frag_coverage` | validate | 2 / 0.5 | Level 3 gates |
| `--rt_resolvable_min` | validate | 0.6 min | isomer RT separation needed to lift the cap |
| `--allow_msi_level2` | validate | off | only with authentic reference spectra |

## 8. Outputs and columns

* `targets_{mode}_filtered.csv` — one row per (target, adduct, scan cluster):
  `compound, adduct, mz, rt, intensity, n_scans, ppm_error, ...`
* `targets_{mode}_msms_summary{suffix}.csv` — MS2 validation per target:
  `msms_validated, msms_confidence, msms_n_matched_frags, msms_frag_coverage,
  best_precursor_adduct, best_precursor_ppm, best_ms2_rt, msi_level, reason,
  isomer_ambiguous, ...`
* `targets_{mode}_filtered_annotated.csv` — targets + MS2 summary columns +
  `msi_level_compound`.
* `feature_table.csv` — samples × features intensity matrix.
* `feature_info.csv` — one row per feature: `Feature_ID, compound_name, mode,
  adduct, mz, rt, msi_level, msi_level_pos/neg, evidence_tier, isomer_group,
  isomer_size, msms_validated, msms_confidence, HMDB_ID, KEGGID, ...`

## 9. Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `PermissionError`/`WinError 5` on a CSV | the file is open in Excel — close it |
| RT matches all shifted by ~1 min | .d was exported with RT in seconds vs minutes; the extractor auto-detects (`rt > 200` or unit `second`) but check with `--rt_min/--rt_max` |
| `0 MS2` for every target | MS2 is in a separate directory — use `--ms2_source msms_dir --ms2_dir ...` or `--ms2_source auto` |
| All targets Level 4 despite MS2 files present | DB has no fragment column, or adduct labels do not match (`--precursor_ppm_tol` / check `adduct` column values) |
| MSI levels not updated in `feature_info.csv` | stale `msi_level_compound`; re-run `annotate_msms_to_targets.py` (it rewrites compound levels) before postprocess |
| Isomer pairs always Level 4 | expected when features do not separate in RT; see §1 |
