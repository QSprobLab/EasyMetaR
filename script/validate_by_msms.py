#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
基于 MS/MS 的靶向代谢物验证脚本（中性质量匹配版）

核心改进:
  ★ FIORA 只预测 [M+H]+ / [M-H]- 的 MS/MS。
    实测数据可能来自任意加合物（[M+Na]+、[M+H-H2O]+ 等）。
    本版把 targets 的 (mz, adduct) 和 MS2 母离子 mz 都反算为
    中性单同位素质量（MonoisotopicMass），用中性质量做匹配，
    绕过加合物体系不一致的问题。
  ★ 极性过滤: 只保留与 --mode 同极性的 MS2。
  ★ filter string 用 PSI-MS accession MS:1000512 读取（pymzml 3.x 可靠）。
  ★ confidence 占位值 'MATCHED' 让 assign_confidence 按碎片数/覆盖率判级。

输入:
  --targets    MS1 提取结果（targets_{mode}_filtered.csv，须含 mz/adduct/rt）
  --db         MS/MS 数据库（msp_to_msms_db.py 输出，含 compound/adduct/precursor_mz/Fragments）
  --work_dir   原始 mzML 根目录
  --mode       pos / neg
  --ms2_rt_window      MS2 搜索 RT 窗口（分钟），默认 0.3
  --precursor_ppm_tol  MS2 母离子中性质量容差（ppm），默认 20
  --frag_tol_ppm       碎片 m/z 容差（ppm），默认 20
  --min_ms2_intensity  MS2 碎片最低强度，默认 100
  --min_matched_frags  High 置信最少匹配碎片数，默认 2
  --min_frag_coverage  High 置信匹配强度占比，默认 0.5
"""

import os
import re
import argparse
import multiprocessing as mp
from functools import partial

import numpy as np
import pandas as pd
from tqdm import tqdm
import warnings

warnings.filterwarnings("ignore")


# ---------- 加合物 → 中性质量换算 ----------

ADDUCT_INFO = {
    "[M+H]+": {"mass_diff": 1.007276, "mult": 1},
    "[M+Na]+": {"mass_diff": 22.989218, "mult": 1},
    "[M+K]+": {"mass_diff": 38.963158, "mult": 1},
    "[M+H-H2O]+": {"mass_diff": -17.003288, "mult": 1},
    "[M+ACN+H]+": {"mass_diff": 42.034364, "mult": 1},
    "[2M+H]+": {"mass_diff": 1.007276, "mult": 2},
    "[M-H]-": {"mass_diff": -1.007276, "mult": 1},
    "[M+Cl]-": {"mass_diff": 34.969402, "mult": 1},
    "[M+FA-H]-": {"mass_diff": 44.998201, "mult": 1},
    "[M+Ac-H]-": {"mass_diff": 59.013851, "mult": 1},
    "[M+Na-2H]-": {"mass_diff": 20.974667, "mult": 1},
    "[M+K-2H]-": {"mass_diff": 36.947610, "mult": 1},
    "[2M-H]-": {"mass_diff": -1.007276, "mult": 2},
}

POS_ADDUCTS = ["[M+H]+", "[M+Na]+", "[M+K]+", "[M+H-H2O]+", "[M+ACN+H]+"]
NEG_ADDUCTS = ["[M-H]-", "[M+Cl]-", "[M+FA-H]-", "[M+Ac-H]-", "[M+Na-2H]-", "[M+K-2H]-"]


def mz_to_neutral(mz, adduct):
    info = ADDUCT_INFO.get(adduct)
    if info is None or mz is None or mz <= 0:
        return None
    return (mz - info["mass_diff"]) / info["mult"]


def neutral_to_mz(neutral_mass, adduct):
    info = ADDUCT_INFO.get(adduct)
    if info is None or neutral_mass is None:
        return None
    return neutral_mass * info["mult"] + info["mass_diff"]


def ppm_diff(a, b):
    if a is None or b is None or b == 0:
        return float("inf")
    return abs(a - b) / b * 1e6


# ---------- 极性判断 ----------


# ---------- 极性判断（cvParam 优先；Agilent 导出 mzML 无 filter string） ----------

CV_POSITIVE = "MS:1000130"
CV_NEGATIVE = "MS:1000129"


def _cv_present(spectrum, accession):
    try:
        v = spectrum.get(accession)
    except Exception:
        return False
    if isinstance(v, list):
        return len(v) > 0
    return v is not None


def _get_polarity_from_spectrum(spectrum, fallback_mode=None):
    if _cv_present(spectrum, CV_POSITIVE):
        return "pos"
    if _cv_present(spectrum, CV_NEGATIVE):
        return "neg"
    fs_str = None
    try:
        fs_str = spectrum.get("MS:1000512")
        if isinstance(fs_str, list):
            fs_str = fs_str[0] if fs_str else None
    except Exception:
        fs_str = None
    if not fs_str:
        try:
            fs_str = spectrum["filter string"]
            if isinstance(fs_str, list):
                fs_str = fs_str[0] if fs_str else None
        except Exception:
            fs_str = None
    if fs_str:
        fs_s = str(fs_str)
        m = re.search(r"(?:FTMS|ITMS|FT-ICR)\s+([+-])\s+", fs_s, re.IGNORECASE)
        if not m:
            m = re.search(r"\s([+-])\s+[pc]\s+(?:ESI|NSI|APCI|APPI)", fs_s, re.IGNORECASE)
        if m:
            return "pos" if m.group(1) == "+" else "neg"
    try:
        p = spectrum.polarity
        if p:
            pl = str(p).lower()
            if "positive" in pl:
                return "pos"
            if "negative" in pl:
                return "neg"
    except Exception:
        pass
    return fallback_mode


# ---------- 数据库加载 ----------


def load_db_fragments(db_path, mode="pos"):
    encodings = ["utf-8", "utf-8-sig", "gbk", "gb2312", "latin1"]
    df = None
    for enc in encodings:
        try:
            df = pd.read_csv(db_path, encoding=enc)
            print(f"📊 数据库加载成功 ({enc}): {len(df)} 条")
            break
        except UnicodeDecodeError:
            continue
    if df is None:
        raise ValueError(f"无法读取数据库: {db_path}")

    comp_col = next(
        (c for c in ["compound", "compound_name", "Compound", "Name"] if c in df.columns),
        None,
    )
    if comp_col is None:
        raise ValueError(f"数据库缺少化合物名列，实际列: {list(df.columns)}")
    if comp_col != "compound":
        df = df.rename(columns={comp_col: "compound"})
    df["compound"] = df["compound"].astype(str).str.strip()

    frag_col_candidates = [
        "Fragments",
        "fragments",
        "Fragment",
        "fragment",
        "MS2_Fragments",
        "ms2_fragments",
        "ProductIons",
    ]
    frag_col = next((c for c in frag_col_candidates if c in df.columns), None)

    if frag_col is None:
        print("⚠️ 数据库无碎片列，所有化合物只能给 Medium/Low")
        df["frag_list"] = [[] for _ in range(len(df))]
    else:

        def parse_frags(s):
            if pd.isna(s) or str(s).strip() == "":
                return []
            parts = re.split(r"[;,\s\|]+", str(s).strip())
            out = []
            for p in parts:
                try:
                    v = float(p)
                    if 20 < v < 2000:
                        out.append(v)
                except ValueError:
                    continue
            return out

        df["frag_list"] = df[frag_col].apply(parse_frags)
        n_with = int((df["frag_list"].apply(len) > 0).sum())
        print(f"📊 碎片列 '{frag_col}': {n_with}/{len(df)} 有碎片")

    rt_col_candidates = [
        "RT_pos" if mode == "pos" else "RT_neg",
        "tr",
        "rt",
        "RT",
        "rt_min",
    ]
    rt_col = next((c for c in rt_col_candidates if c in df.columns), None)
    df["db_rt"] = df[rt_col] if rt_col else np.nan
    if rt_col:
        print(f"📊 RT 列: '{rt_col}'（非空 {df['db_rt'].notna().sum()}/{len(df)}）")

    if "adduct" not in df.columns:
        df["adduct"] = ""

    # 剔除母离子残留（差 < 10 ppm 视为母离子本身）
    if "precursor_mz" in df.columns:

        def clean_prec(row):
            frags = row["frag_list"]
            prec = row["precursor_mz"]
            if pd.isna(prec) or not frags:
                return frags
            try:
                prec = float(prec)
            except (TypeError, ValueError):
                return frags
            return [f for f in frags if abs(f - prec) / prec * 1e6 > 10]

        df["frag_list"] = df.apply(clean_prec, axis=1)
        n_emptied = int((df["frag_list"].apply(len) == 0).sum())
        if n_emptied > 0:
            print(f"📊 清洗母离子残留后，{n_emptied} 条碎片为空")

    # 反算 DB 的中性质量
    if "precursor_mz" in df.columns:
        df["db_neutral"] = df.apply(
            lambda r: (
                mz_to_neutral(r["precursor_mz"], r["adduct"])
                if pd.notna(r["precursor_mz"]) and r["adduct"]
                else None
            ),
            axis=1,
        )
    else:
        df["db_neutral"] = np.nan

    keep = ["compound", "frag_list", "db_rt", "adduct", "db_neutral"]
    for extra in [
        "precursor_mz",
        "InChIKey",
        "name_alias",
        "instrument",
        "is_predicted",
    ]:
        if extra in df.columns:
            keep.append(extra)
    return df[keep]


# ---------- MS2 谱提取与匹配 ----------



# ---------- MS2 谱缓存（同一文件只解析一次） ----------
_MS2_CACHE = {}
_MS2_META_CACHE = {}


def _file_has_ms2(filepath, chunk=8 * 1024 * 1024):
    pat = b'"ms level" value="2"'
    try:
        with open(filepath, "rb") as fh:
            tail = b""
            while True:
                buf = fh.read(chunk)
                if not buf:
                    return False
                blob = tail + buf
                if pat in blob:
                    return True
                tail = blob[-64:]
    except Exception:
        return False


def _parse_spectrum_meta(filepath):
    if filepath in _MS2_META_CACHE:
        return _MS2_META_CACHE[filepath]
    text = open(filepath, "r", encoding="utf-8", errors="ignore").read()
    meta = {}
    for m in re.finditer(r'<spectrum\s+index="(\d+)"(.*?)</spectrum>', text, re.S):
        idx = int(m.group(1))
        blk = m.group(2)

        def _val(acc, _blk=blk):
            mm = re.search(r'accession="' + re.escape(acc) + r'"[^>]*value="([^"]+)"', _blk)
            return float(mm.group(1)) if mm else None

        meta[idx] = (_val("MS:1000511"), _val("MS:1000016"), _val("MS:1000744"))
    _MS2_META_CACHE[filepath] = meta
    return meta


def _iter_ms2_cached(filepath, target_mode="pos"):
    """按文件缓存 MS2 谱：[(rt_min, precursor_mz, frag_mz, frag_int, ce), ...]"""
    key = (os.path.abspath(filepath), target_mode)
    if key in _MS2_CACHE:
        return _MS2_CACHE[key]
    out = []
    if not _file_has_ms2(filepath):
        _MS2_CACHE[key] = out
        return out
    import pymzml

    meta = _parse_spectrum_meta(filepath)
    try:
        run = pymzml.run.Reader(filepath)
    except Exception:
        _MS2_CACHE[key] = out
        return out
    for i, spec in enumerate(run):
        try:
            if str(spec.ms_level) != "2":
                continue
        except Exception:
            continue
        pol = _get_polarity_from_spectrum(spec, fallback_mode=target_mode)
        if pol != target_mode:
            continue
        info = meta.get(i)
        if info is None:
            continue
        _lvl, rt_sec, prec = info
        if rt_sec is None or prec is None:
            continue
        try:
            peaks = spec.peaks("centroided")
        except Exception:
            try:
                peaks = spec.centroidedPeaks
            except Exception:
                continue
        if peaks is None or len(peaks) == 0:
            continue
        try:
            ce = spec.get("MS:1000045")
            ce = float(ce[0]) if isinstance(ce, list) else (float(ce) if ce is not None else np.nan)
        except Exception:
            ce = np.nan
        out.append((rt_sec / 60.0, float(prec),
                    np.asarray(peaks[:, 0], float), np.asarray(peaks[:, 1], float), ce))
    _MS2_CACHE[key] = out
    return out


def _iter_ms2_mgf(filepath, target_mode="pos"):
    """按文件缓存 MGF 格式 MS2 谱：[(rt_min, precursor_mz, frag_mz, frag_int, ce), ...]

    兼容 ProteoWizard / Agilent 导出的 MGF：BEGIN IONS / TITLE / RTINSECONDS /
    PEPMASS (m/z intensity) / CHARGE / 碎片行 (m/z intensity)。空文件返回空列表。
    """
    key = (os.path.abspath(filepath), target_mode, "mgf")
    if key in _MS2_CACHE:
        return _MS2_CACHE[key]
    out = []
    try:
        if os.path.getsize(filepath) == 0:
            _MS2_CACHE[key] = out
            return out
    except Exception:
        _MS2_CACHE[key] = out
        return out
    cur = None
    with open(filepath, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            up = s.upper()
            if up == "BEGIN IONS":
                cur = {"mz": [], "int": [], "rt": np.nan, "prec": np.nan, "ce": np.nan}
            elif up == "END IONS":
                if cur is not None and np.isfinite(cur["prec"]) and len(cur["mz"]) > 0:
                    if np.isfinite(cur["rt"]):
                        out.append((cur["rt"], float(cur["prec"]),
                                    np.asarray(cur["mz"], float),
                                    np.asarray(cur["int"], float), cur["ce"]))
                cur = None
            elif cur is not None:
                if up.startswith("PEPMASS="):
                    parts = s.split("=", 1)[1].split()
                    if parts:
                        try:
                            cur["prec"] = float(parts[0])
                        except ValueError:
                            pass
                elif up.startswith("RTINSECONDS="):
                    try:
                        cur["rt"] = float(s.split("=", 1)[1]) / 60.0
                    except ValueError:
                        pass
                elif up.startswith("CE="):
                    try:
                        cur["ce"] = float(s.split("=", 1)[1])
                    except ValueError:
                        pass
                elif up.startswith(("TITLE=", "CHARGE=", "SCANS=", "ION=", "SEQ=", "PEPMASS", "CHARGE")):
                    continue
                else:
                    p = s.split()
                    if len(p) >= 2:
                        try:
                            cur["mz"].append(float(p[0]))
                            cur["int"].append(float(p[1]))
                        except ValueError:
                            pass
    _MS2_CACHE[key] = out
    return out


def _iter_ms2_any(filepath, target_mode="pos"):
    """按文件后缀选择 MGF / mzML 解析器。"""
    if str(filepath).lower().endswith(".mgf"):
        return _iter_ms2_mgf(filepath, target_mode)
    return _iter_ms2_cached(filepath, target_mode)


def extract_ms2_for_compound(
    filepath,
    target_neutral_mass,
    target_rt,
    ms2_rt_window,
    precursor_ppm_tol=20.0,
    min_ms2_intensity=100.0,
    target_mode="pos",
    mz_bias_ppm=0.0,
):
    """提取与 target_neutral_mass + target_rt 匹配的同极性 MS2（按文件缓存）。

    mz_bias_ppm: 该极性母离子的实测系统偏差；母离子 m/z 先反修正
                 (prec_corr = prec_mz / (1+bias*1e-6)) 再反算中性质量。
    """
    mode_adducts = POS_ADDUCTS if target_mode == "pos" else NEG_ADDUCTS
    bias = 1.0 + (mz_bias_ppm or 0.0) * 1e-6

    ms2_list = []
    for rt, prec_mz, frag_mz_all, frag_int_all, ce in _iter_ms2_any(filepath, target_mode):
        if abs(rt - target_rt) > ms2_rt_window:
            continue

        prec_corr = prec_mz / bias if bias else prec_mz
        best_adduct = None
        best_ppm = float("inf")
        best_neutral = None
        for adduct in mode_adducts:
            m = mz_to_neutral(prec_corr, adduct)
            if m is None:
                continue
            p = ppm_diff(m, target_neutral_mass)
            if p < best_ppm:
                best_ppm = p
                best_adduct = adduct
                best_neutral = m
        if best_adduct is None or best_ppm > precursor_ppm_tol:
            continue

        keep = frag_int_all >= min_ms2_intensity
        if not np.any(keep):
            continue
        ms2_list.append(
            {
                "rt": rt,
                "precursor_mz": prec_mz,
                "precursor_adduct": best_adduct,
                "precursor_neutral": best_neutral,
                "precursor_ppm": best_ppm,
                "frag_mz": frag_mz_all[keep],
                "frag_int": frag_int_all[keep],
                "ce": ce,
            }
        )
    return ms2_list


def match_fragments(db_frags, observed_mz, observed_int, frag_tol_ppm=20.0):
    if not db_frags or len(observed_mz) == 0:
        return [], [], 0.0
    matched_db = []
    matched_idx = set()
    total_int = float(np.sum(observed_int)) if len(observed_int) else 0.0
    for db_frag in db_frags:
        if db_frag <= 0:
            continue
        ppm_arr = np.abs(observed_mz - db_frag) / db_frag * 1e6
        best = int(np.argmin(ppm_arr))
        if ppm_arr[best] <= frag_tol_ppm:
            matched_db.append(db_frag)
            matched_idx.add(best)
    coverage = (
        float(np.sum(observed_int[list(matched_idx)])) / total_int
        if total_int > 0
        else 0.0
    )
    return matched_db, sorted(matched_idx), coverage


# ---------- 单样本-单化合物 ----------


def _validate_one(args_tuple):
    (
        sample,
        compound,
        mz,
        rt,
        adduct,
        db_frags,
        db_rt,
        filepath,
        ms2_rt_window,
        precursor_ppm_tol,
        frag_tol_ppm,
        min_ms2_intensity,
        mode,
        neutral_mass,
        db_neutral_mass,
        mz_bias_ppm,
    ) = args_tuple

    base = {
        "sample": sample,
        "compound": compound,
        "adduct": adduct,
        "ms1_mz": mz,
        "ms1_rt": rt,
        "db_rt": db_rt,
        "ms1_neutral": neutral_mass,
        "db_neutral": db_neutral_mass,
        "n_ms2": 0,
        "best_precursor_ppm": np.nan,
        "best_precursor_adduct": "",
        "best_ms2_rt": np.nan,
        "ms2_rt_error": np.nan,
        "n_db_frags": len(db_frags) if db_frags else 0,
        "n_matched_frags": 0,
        "matched_db_frags": "",
        "frag_coverage": 0.0,
        "confidence": "NoMS2",
        "reason": "",
        "ms2_source": "",
        "best_ce": np.nan,
    }

    if not os.path.exists(filepath):
        base["reason"] = "file_not_found"
        return base
    if neutral_mass is None:
        base["reason"] = "ms1_neutral_mass_unknown"
        return base

    ms2_list = extract_ms2_for_compound(
        filepath,
        neutral_mass,
        rt,
        ms2_rt_window=ms2_rt_window,
        precursor_ppm_tol=precursor_ppm_tol,
        min_ms2_intensity=min_ms2_intensity,
        target_mode=mode,
        mz_bias_ppm=mz_bias_ppm,
    )

    if not ms2_list:
        base["confidence"] = "NoMS2"
        base["reason"] = "no_same_polarity_MS2_in_RT_window"
        return base

    base["n_ms2"] = len(ms2_list)
    ms2_list.sort(key=lambda x: (x["precursor_ppm"], abs(x["rt"] - rt)))
    best = ms2_list[0]
    base["best_precursor_ppm"] = best["precursor_ppm"]
    base["best_precursor_adduct"] = best["precursor_adduct"]
    base["best_ms2_rt"] = best["rt"]
    base["ms2_rt_error"] = abs(best["rt"] - rt)
    base["best_ce"] = best.get("ce", np.nan)

    # DB 无碎片 → Medium（有 MS2 但无碎片参考）
    if not db_frags:
        base["confidence"] = "Medium"
        base["reason"] = "MS2_found_but_no_db_fragments"
        return base

    # ★ 匹配碎片（此处缩进正确：if not db_frags 分支之后，独立执行）
    matched_db, matched_idx, coverage = match_fragments(
        db_frags, best["frag_mz"], best["frag_int"], frag_tol_ppm
    )
    base["n_matched_frags"] = len(matched_db)
    base["matched_db_frags"] = ";".join(f"{v:.4f}" for v in matched_db)
    base["frag_coverage"] = round(coverage, 4)

    # ★ 占位值，让 assign_confidence 按碎片数/覆盖率判 High/Medium/Low
    base["confidence"] = "MATCHED"
    base["reason"] = "ms2_matched_fragment_scored"

    return base


def collect_ms2_validation_parallel(validation_tasks, n_workers=4):
    if not validation_tasks:
        return pd.DataFrame()
    n_workers = min(n_workers, len(validation_tasks), 8)
    print(f"🚀 并行验证: {len(validation_tasks)} 任务, {n_workers} 进程")
    results = []
    with mp.Pool(processes=n_workers) as pool:
        for r in tqdm(
            pool.imap_unordered(_validate_one, validation_tasks),
            total=len(validation_tasks),
            desc="MS/MS 验证",
        ):
            results.append(r)
    return pd.DataFrame(results)


def assign_confidence(df, min_matched_frags=2, min_frag_coverage=0.5):
    if df.empty:
        return df

    def _level(row):
        conf = row["confidence"]
        if conf == "NoMS2":
            return "NoMS2"
        if conf == "Medium":
            return "Medium"
        if conf == "MATCHED":
            n = row["n_matched_frags"]
            cov = row["frag_coverage"]
            if n >= min_matched_frags and cov >= min_frag_coverage:
                return "High"
            if n >= 1:
                return "Medium"
            return "Low"
        return conf

    df["confidence"] = df.apply(_level, axis=1)
    return df


def find_sample_file(work_dir, sample, mode):
    exts = [".mzML", ".mzml", ".mzXML", ".mzxml"]
    candidates = []
    for root, _, files in os.walk(work_dir):
        for f in files:
            if not any(f.lower().endswith(e.lower()) for e in exts):
                continue
            stem = os.path.splitext(f)[0]
            if stem != sample:
                continue
            rel = os.path.relpath(os.path.join(root, f), work_dir).lower()
            parts = rel.split(os.sep)
            if parts and parts[0] in ("pos", "neg") and parts[0] == mode:
                return os.path.join(root, f)
            candidates.append(os.path.join(root, f))
    return candidates[0] if candidates else None


def find_msms_file(ms2_dir, sample, mode=""):
    """在独立 MS/MS 目录中按样本名匹配 MS2 文件。

    规约：MS/MS 文件与 MS1 样本同名（QC_1.mzML）或加 _MSMS 后缀
    （QC_MSMS_1.mzML ↔ QC_1），两种都支持。
    """
    if not ms2_dir or not os.path.isdir(ms2_dir):
        return None
    exts = (".mzml", ".mzxml", ".mgf")
    cands = []
    for f in os.listdir(ms2_dir):
        stem, ext = os.path.splitext(f)
        if ext.lower() not in exts:
            continue
        full = os.path.join(ms2_dir, f)
        if stem == sample:
            return full
        if stem.replace("_MSMS", "").replace("_msms", "") == sample:
            cands.append(full)
        if f"{sample}_MSMS" in stem or f"{sample.lower()}_msms" in stem.lower():
            cands.append(full)
    return cands[0] if cands else None


def assign_msi_level(
    df,
    min_matched_frags=2,
    min_frag_coverage=0.5,
    isomer_map=None,
    rt_resolvable_min=0.6,
    allow_level2=False,
):
    """按 Metabolomics Standards Initiative (MSI, 2007) 映射 confidence level。

    规则（本数据集没有实测标准品库，fiora 为理论预测谱，故不认 Level 1/2 的
    标准品级证据；Level 2 仅当出现与实验谱库匹配的碎片命中时才会给出）：
      Level 2 : MS2 碎片 ≥2 且覆盖率 ≥0.5（High），且该化合物无同分异构体歧义
      Level 3 : 有 MS2 **碎片级** 证据（至少 1 个碎片命中）且无同分异构体歧义
      Level 4 : 仅 MS1(m/z+RT) 或仅母离子匹配（无碎片命中），或同分异构体歧义
                （同一分子式+加合物对应多个候选，且 RT 无法分辨）

    同分异构体歧义的判定（isomer_map 传入 (size, group, rt_spread)）：
      - size <= 1                     → 不歧义
      - size > 1 且组内 RT 极差 >= rt_resolvable_min → RT 可分辨 → 不歧义
      - size > 1 且 RT 未知或极差 < rt_resolvable_min → 歧义
    """
    if df.empty:
        return df
    isomer_map = isomer_map or {}

    def _ambiguous(comp):
        info = isomer_map.get(comp)
        if not info:
            return False
        size = info[0] or 1
        spread = info[2]
        if size <= 1:
            return False
        if pd.notna(spread) and spread >= rt_resolvable_min:
            return False
        return True

    def _level(row):
        conf = row.get("confidence", "NoMS2")
        ambiguous = _ambiguous(row.get("compound", ""))
        n_frags = row.get("n_matched_frags", 0)
        try:
            n_frags = float(n_frags) if pd.notna(n_frags) else 0.0
        except Exception:
            n_frags = 0.0
        frag_supported = conf in ("High", "Medium", "Low") and n_frags >= 1
        if ambiguous:
            return "Level 4"
        if frag_supported and conf == "High" and allow_level2:
            return "Level 2"
        if frag_supported:
            return "Level 3"
        return "Level 4"

    df["msi_level"] = df.apply(_level, axis=1)
    df["isomer_size"] = (
        df["compound"].map(lambda c: (isomer_map.get(c) or (1, "", np.nan))[0])
        .fillna(1).astype(int)
    )
    df["isomer_ambiguous"] = df["compound"].map(_ambiguous)

    def _text(row):
        lvl = row["msi_level"]
        conf = row.get("confidence", "NoMS2")
        if lvl == "Level 2":
            return "Level 2 (putative annotation; experimental reference MS2 spectrum matched)"
        if lvl == "Level 4":
            if conf in ("High", "Medium"):
                return ("Level 4 (isomer-ambiguous; MS2/in-silico evidence present but "
                        "isobaric isomers unresolved by MS1 and RT)")
            return "Level 4 (isomer-ambiguous; isobaric isomers unresolved by MS1 and RT)"
        if conf in ("High", "Low"):
            if conf == "High":
                return ("Level 3 (putative; MS2 fragments match fiora-predicted spectrum and RT, "
                        "no experimental reference spectrum)")
            return ("Level 3 (putative; MS2 fragments partially match fiora-predicted spectrum)")
        return ("Level 4 (MS1 accurate mass + RT only or precursor-only MS2 match; "
                "no fragment-level evidence, isomers not distinguishable)")

    df["msi_level_text"] = df.apply(_text, axis=1)
    return df


def main():
    parser = argparse.ArgumentParser(description="MS/MS 验证（中性质量匹配版）")
    parser.add_argument("--targets", required=True)
    parser.add_argument("--db", required=True)
    parser.add_argument("--work_dir", required=True)
    parser.add_argument("--mode", required=True, choices=["pos", "neg"])
    parser.add_argument("--ms2_rt_window", type=float, default=0.3)
    parser.add_argument("--precursor_ppm_tol", type=float, default=20.0)
    parser.add_argument("--frag_tol_ppm", type=float, default=20.0)
    parser.add_argument("--min_ms2_intensity", type=float, default=100.0)
    parser.add_argument("--min_matched_frags", type=int, default=2)
    parser.add_argument("--min_frag_coverage", type=float, default=0.5)
    parser.add_argument("--n_workers", type=int, default=4)
    parser.add_argument("--output_suffix", type=str, default="")
    parser.add_argument("--ms2_source", type=str, default="auto",
                        choices=["auto", "same_file", "msms_dir"],
                        help="MS2 来源：auto=独立MS/MS文件优先、否则同文件；same_file=只用样本自身mzML；msms_dir=只用 --ms2_dir")
    parser.add_argument("--ms2_dir", type=str, default=None,
                        help="独立 MS/MS mzML 目录（默认 {work_dir}/{mode}/MSMS）")
    parser.add_argument("--allow_msi_level2", action="store_true",
                        help="允许把 High（实验参考谱匹配）映射为 MSI Level 2；"
                             "默认关闭：当前碎片库为 fiora 理论预测，不构成 Level 2 证据")
    parser.add_argument("--mz_bias_ppm", type=float, default=None,
                        help="MS2 母离子系统偏差(ppm)；实测≈0（QC MS2 实测 -3~0 ppm），"
                             "与 MS1 的 +7 ppm 偏差不同，不要混用")
    parser.add_argument("--qc_evidence", type=str, default=None,
                        help="化合物级 QC MS2 证据 CSV（compound, n_support, rt_anchor, coverage）；"
                             "用于 MS2 只在 pooled QC 采集、生物学样本无 MS2 的数据集（如小鼠血清）")
    args = parser.parse_args()

    # MS2 母离子偏差：实测 QC_MSMS 前体与数据库理论值偏差中位数≈-2.5~0 ppm，
    # 与 MS1 峰（+7 ppm）不同源，故默认 0
    mode_bias_default = {"pos": 0.0, "neg": 0.0}.get(args.mode, 0.0)
    if args.mz_bias_ppm is None:
        args.mz_bias_ppm = mode_bias_default
    if args.ms2_dir is None:
        # work_dir 若已以模式名结尾（如 data/pos），不再重复拼接，避免 data/pos/pos/MSMS
        _wd_parts = os.path.normpath(args.work_dir).replace("\\", "/").split("/")
        if _wd_parts and _wd_parts[-1].lower() == args.mode.lower():
            args.ms2_dir = os.path.join(args.work_dir, "MSMS")
        else:
            args.ms2_dir = os.path.join(args.work_dir, args.mode, "MSMS")
    print(f"🎯 母离子偏差: {args.mz_bias_ppm:+.1f} ppm; MS2 目录: {args.ms2_dir}")

    # 1. targets
    print(f"\n1️⃣ 读取 targets: {args.targets}")
    targets = pd.read_csv(args.targets)
    required = ["sample", "compound", "mz", "rt", "adduct"]
    missing = [c for c in required if c not in targets.columns]
    if missing:
        raise ValueError(f"targets 缺少列: {missing}")
    targets = targets.dropna(subset=["mz", "rt"]).reset_index(drop=True)
    print(
        f"   候选: {len(targets)}, 化合物: {targets['compound'].nunique()}, "
        f"样本: {targets['sample'].nunique()}"
    )

    # 2. 数据库
    print(f"\n2️⃣ 加载数据库: {args.db}")
    db = load_db_fragments(args.db, mode=args.mode)

    db["_key"] = db["compound"].astype(str) + "||" + db["adduct"].astype(str)
    db_frag_map = dict(zip(db["_key"], db["frag_list"]))
    db_rt_map = dict(zip(db["_key"], db["db_rt"]))
    db_frag_map_simple = db.groupby("compound")["frag_list"].first().to_dict()
    db_rt_map_simple = db.groupby("compound")["db_rt"].first().to_dict()
    db_neutral_map = db.groupby("compound")["db_neutral"].first().to_dict()

    # 3. 定位文件（MS2 可来自独立 MS/MS 文件，也可来自样本自身 mzML）
    print(f"\n3️⃣ 定位样本 / MS2 文件...")
    sample_files = {}
    ms2_files = {}
    for sample in targets["sample"].unique():
        sample_fp = find_sample_file(args.work_dir, sample, args.mode)
        msms_fp = find_msms_file(args.ms2_dir, sample, args.mode)
        fp = None
        if args.ms2_source == "auto":
            fp = msms_fp or sample_fp
        elif args.ms2_source == "msms_dir":
            fp = msms_fp
        else:
            fp = sample_fp
        sample_files[sample] = fp
        ms2_files[sample] = fp
        if fp is None:
            print(f"   ⚠️ 未找到 {sample} 的 MS2 来源")
    n_found = sum(1 for v in sample_files.values() if v)
    n_from_msms = sum(1 for s, v in sample_files.items()
                      if v and v == find_msms_file(args.ms2_dir, s, args.mode))
    print(f"   找到 {n_found}/{len(sample_files)} 个 MS2 来源（其中独立 MS/MS 文件 {n_from_msms}）")

    # 4. 构建任务
    print(f"\n4️⃣ 构建任务...")
    tasks = []
    n_neutral_unknown = 0
    for _, row in targets.iterrows():
        sample = row["sample"]
        compound = row["compound"]
        fp = sample_files.get(sample)
        if fp is None:
            continue
        adduct = str(row.get("adduct", "")).strip()
        db_frags = db_frag_map.get(f"{compound}||{adduct}")
        if db_frags is None:
            db_frags = db_frag_map_simple.get(compound, [])
        db_rt = db_rt_map.get(f"{compound}||{adduct}", np.nan)
        if pd.isna(db_rt):
            db_rt = db_rt_map_simple.get(compound, np.nan)
        if not pd.isna(db_rt) and db_rt <= 0:
            db_rt = np.nan

        neutral_mass = mz_to_neutral(float(row["mz"]), adduct)
        if neutral_mass is None:
            n_neutral_unknown += 1
            continue
        db_neutral_mass = db_neutral_map.get(compound, np.nan)

        tasks.append(
            (
                sample,
                compound,
                float(row["mz"]),
                float(row["rt"]),
                row["adduct"],
                db_frags,
                db_rt,
                fp,
                args.ms2_rt_window,
                args.precursor_ppm_tol,
                args.frag_tol_ppm,
                args.min_ms2_intensity,
                args.mode,
                neutral_mass,
                db_neutral_mass,
                args.mz_bias_ppm,
            )
        )
    print(f"   任务数: {len(tasks)}")
    if n_neutral_unknown > 0:
        print(f"   ⚠️ {n_neutral_unknown} 条加合物未知，跳过")

    if not tasks:
        print("❌ 无任务")
        return

    # 5. 验证
    print(f"\n5️⃣ 执行验证...")
    result = collect_ms2_validation_parallel(tasks, args.n_workers)

    # 6. 分级
    print(f"\n6️⃣ 置信度分级...")
    result = assign_confidence(
        result,
        min_matched_frags=args.min_matched_frags,
        min_frag_coverage=args.min_frag_coverage,
    )

    # 6b. 合并 QC 化合物级 MS2 证据（血清数据：MS2 只在 pooled QC 里采集，
    #     生物学样本无 MS2，故把 QC 中确认的化合物证据下沉到所有样本行）
    if getattr(args, "qc_evidence", None):
        import os as _os

        if _os.path.exists(args.qc_evidence):
            ev = pd.read_csv(args.qc_evidence, encoding="utf-8-sig")
            need = {"compound", "n_support"}
            if need.issubset(ev.columns):
                ev = ev.set_index(ev["compound"].astype(str))
                covered = result["compound"].astype(str).isin(ev.index)
                if covered.any():
                    rt_win = float(getattr(args, "ms2_rt_window", 0.5) or 0.5)

                    def _apply(row):
                        comp = str(row["compound"])
                        if comp not in ev.index:
                            return row
                        e = ev.loc[comp]
                        if isinstance(e, pd.DataFrame):
                            e = e.iloc[0]
                        if row["confidence"] == "NoMS2":
                            rt_anchor = float(e["rt_anchor"]) if pd.notna(e.get("rt_anchor", np.nan)) else np.nan
                            same_rt = (pd.isna(rt_anchor) or pd.isna(row.get("rt"))
                                       or abs(float(row["rt"]) - rt_anchor) <= rt_win)
                            if not same_rt:
                                row["qc_evidence_conflict"] = True
                                return row
                            row["confidence"] = "Low"
                            row["n_matched_frags"] = int(e["n_support"])
                            row["frag_coverage"] = float(e.get("coverage", 0.0)) if pd.notna(e.get("coverage", np.nan)) else 0.0
                            row["ms2_rt"] = rt_anchor
                            row["ms2_source"] = "pooled_QC_DDA"
                            if "best_ms2_rt" in row.index:
                                row["best_ms2_rt"] = rt_anchor
                        return row

                    before = int((result["confidence"] == "NoMS2").sum())
                    result = result.apply(_apply, axis=1)
                    after = int((result["confidence"] == "NoMS2").sum())
                    print(f"   QC 证据合并: {before - after} 行获得化合物级 MS2 碎片证据"
                          f"（{int(covered.sum())} 行所属化合物在 QC 中确认）")
            else:
                print(f"   ⚠️ QC 证据文件缺列: {list(ev.columns)}")
        else:
            print(f"   ⚠️ QC 证据文件不存在: {args.qc_evidence}")

    # MSI confidence level 映射：
    #   isomer_map[compound] = (isomer_size, isomer_group, 组内 RT 极差)
    # 组内 RT 极差 >= 0.6 min 视为色谱可分辨，不再算异构体歧义
    isomer_map = {}
    if "isomer_size" in targets.columns:
        comp_df = targets.drop_duplicates("compound").set_index("compound")
        rt_col = "db_rt" if "db_rt" in comp_df.columns else None
        group_col = "isomer_group" if "isomer_group" in comp_df.columns else None
        group_list = (
            comp_df[group_col].fillna("").tolist() if group_col else [""] * len(comp_df)
        )
        group_idx = pd.Index(group_list, name="isomer_group")
        rt_series = (
            pd.to_numeric(comp_df[rt_col], errors="coerce")
            if rt_col else pd.Series(np.nan, index=comp_df.index)
        )
        spread_map = {}
        if group_col:
            spread_df = pd.DataFrame(
                {"group": group_list, "rt": rt_series.values}
            )
            spread_df = spread_df[spread_df["group"] != ""]
            if not spread_df.empty:
                spread_map = (
                    spread_df.groupby("group")["rt"].agg(lambda x: x.max() - x.min())
                    .to_dict()
                )
        for comp in comp_df.index:
            size = int(comp_df.at[comp, "isomer_size"] or 1) if "isomer_size" in comp_df.columns else 1
            grp = str(comp_df.at[comp, group_col]) if group_col else ""
            if grp in ("", "nan", "None"):
                grp = ""
            spread = spread_map.get(grp, np.nan)
            isomer_map[comp] = (max(size, 1), grp, spread)
        n_amb = int(result["compound"].map(
            lambda c: (isomer_map.get(c) or (1, "", np.nan))[0] > 1
            and not (
                pd.notna((isomer_map.get(c) or (1, "", np.nan))[2])
                and (isomer_map.get(c) or (1, "", np.nan))[2] >= 0.6
            )
        ).sum())
        print(f"   异构体歧义行: {n_amb}/{len(result)}")
    result = assign_msi_level(
        result,
        min_matched_frags=args.min_matched_frags,
        min_frag_coverage=args.min_frag_coverage,
        isomer_map=isomer_map,
        allow_level2=args.allow_msi_level2,
    )
    print("   MSI Level 分布:")
    print(result["msi_level"].value_counts().sort_index().to_string())

    # 7. 输出
    print(f"\n7️⃣ 输出...")
    out_cols = [
        "sample",
        "compound",
        "adduct",
        "confidence",
        "msi_level",
        "msi_level_text",
        "isomer_size",
        "isomer_ambiguous",
        "n_ms2",
        "best_precursor_ppm",
        "best_precursor_adduct",
        "best_ms2_rt",
        "ms2_rt_error",
        "n_db_frags",
        "n_matched_frags",
        "frag_coverage",
        "matched_db_frags",
        "best_ce",
        "reason",
        "ms2_source",
        "ms2_rt",
        "qc_evidence_conflict",
        "ms1_mz",
        "ms1_rt",
        "ms1_neutral",
        "db_neutral",
        "db_rt",
    ]
    out_cols = [c for c in out_cols if c in result.columns]
    result = result[out_cols].sort_values(["confidence", "compound", "sample"])
    out_csv = f"targets_{args.mode}_msms_validated{args.output_suffix}.csv"
    result.to_csv(out_csv, index=False, encoding="utf-8-sig")
    print(f"💾 {out_csv}  ({len(result)} 行)")

    # 8. 汇总
    print(f"\n8️⃣ 化合物汇总...")
    conf_rank = {"High": 3, "Medium": 2, "Low": 1, "NoMS2": 0}
    result["_rank"] = result["confidence"].map(conf_rank).fillna(0)
    idx = result.groupby(["compound"])["_rank"].idxmax()
    compound_summary = result.loc[idx].copy()
    compound_summary = compound_summary.drop(columns=["_rank", "sample"])
    compound_summary["n_samples_tested"] = (
        result.groupby("compound")["sample"].nunique().values
    )
    compound_summary["n_samples_high"] = (
        result[result["confidence"] == "High"]
        .groupby("compound")["sample"]
        .nunique()
        .reindex(compound_summary["compound"])
        .fillna(0)
        .astype(int)
        .values
    )
    compound_summary = compound_summary.sort_values(
        ["confidence", "n_samples_high"], ascending=[True, False]
    )
    # 化合物级 MSI：取最弱证据（最保守），避免用单样本"最好"等级抬高化合物级别
    lvl_num = compound_summary["msi_level"].map(
        {"Level 2": 2, "Level 3": 3, "Level 4": 4}
    ).fillna(3)
    compound_summary["msi_level_compound"] = lvl_num.map(
        {2: "Level 2", 3: "Level 3", 4: "Level 4"}
    )
    n_by_level = compound_summary["msi_level_compound"].value_counts().sort_index()
    print(f"   [化合物级 MSI] " + ", ".join(f"{k}:{v}" for k, v in n_by_level.items()))
    out_summary = f"targets_{args.mode}_msms_summary{args.output_suffix}.csv"
    compound_summary.to_csv(out_summary, index=False, encoding="utf-8-sig")
    print(f"💾 {out_summary}  ({len(compound_summary)} 个化合物)")

    # 9. 统计
    print(f"\n✅ 完成！逐样本置信度:")
    print(result["confidence"].value_counts().to_string())
    print(f"\n按化合物最高置信度:")
    print(compound_summary["confidence"].value_counts().to_string())
    # QA：MSI 分布与逐化合物级别
    import json as _json

    qa = {
        "mode": args.mode,
        "mz_bias_ppm": args.mz_bias_ppm,
        "ms2_source_setting": args.ms2_source,
        "ms2_dir": args.ms2_dir,
        "precursor_ppm_tol": args.precursor_ppm_tol,
        "frag_tol_ppm": args.frag_tol_ppm,
        "ms2_rt_window": args.ms2_rt_window,
        "min_matched_frags": args.min_matched_frags,
        "min_frag_coverage": args.min_frag_coverage,
        "n_rows": int(len(result)),
        "per_sample_msi": result["msi_level"].value_counts().to_dict(),
        "per_compound_msi": compound_summary["msi_level_compound"].value_counts().to_dict(),
        "msi_rule": {
            "Level 2": "MS2 >=2 matched fragments and coverage>=0.5, unique mass (no isomer ambiguity)",
            "Level 3": "MS2 partial OR MS1-only with unique mass (m/z+RT anchored to QC)",
            "Level 4": "isomer-ambiguous: same precursor mass matches multiple candidates, MS1 cannot resolve",
        },
    }
    qa_out = f"qa_msi_{args.mode}{args.output_suffix}.json"
    with open(qa_out, "w", encoding="utf-8") as f:
        _json.dump(qa, f, ensure_ascii=False, indent=2)
    print(f"💾 MSI QA: {qa_out}")

    if "best_precursor_adduct" in result.columns:
        sub = result[result["confidence"] != "NoMS2"]
        if len(sub) > 0:
            print(f"\n匹配成功的 MS2 母离子加合物分布:")
            print(sub["best_precursor_adduct"].value_counts().to_string())


if __name__ == "__main__":
    main()