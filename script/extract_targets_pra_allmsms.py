#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
靶向代谢物提取脚本（支持正/负离子分开采集与正负切换采集 mzML）

目录结构: data/{mode}/{group}/*.mzML
  - QC  : 质控样本（用于 RT 校正）
  - BLK : 溶剂空白（用于背景扣除）
  - MSMS: 二级质谱文件（不参与定量，自动排除）
  - 其他: 各实验组（以文件夹名作为组名）

版本说明（2025-12 修订，适配 Agilent 6530B 正/负分开采集数据）:
  ★ 极性判断: 本数据集 mzML 没有 filter string，极性只写在每张谱的 cvParam 中
    （MS:1000130 positive scan / MS:1000129 negative scan）。旧版只解析 filter
    string，导致所有 MS1 被判为"极性未知"而全部跳过、峰表为空。
    本版按 cvParam → filter string → pymzml polarity → --mode 兜底 的顺序判定。
  ★ 质量轴偏差: 正、负离子分开采集且质量轴存在系统性偏差（实测 QC 中
    正离子约 +7 ppm，负离子约 -1.5 ppm）。新增 --mz_bias_ppm，匹配时把理论
    m/z 按该偏差修正后再算 ppm，ppm_error 输出为校正后的残余误差。
  ★ 同分异构体: 精确质量无法区分的同分异构体（如 Retinal / 11-Cis-Retinal /
    9-Cis-Retinal）在库中自动聚类为 isomer_group，输出 isomer_group /
    isomer_size 列，代表化合物按用户给定目标清单顺序优先。
"""

import os
import re
import argparse
import json
import multiprocessing as mp
from functools import partial

import numpy as np
import pandas as pd
from tqdm import tqdm
import warnings

warnings.filterwarnings("ignore")


# --- 全局变量和配置 ---
ADDUCTS_POS = {
    "[M+H]+": {"charge": 1, "mass_diff": 1.007276, "priority": 1},
    "[M+Na]+": {"charge": 1, "mass_diff": 22.989218, "priority": 2},
    "[M+K]+": {"charge": 1, "mass_diff": 38.963158, "priority": 3},
    "[M+H-H2O]+": {"charge": 1, "mass_diff": -17.003288, "priority": 4},
    "[M+ACN+H]+": {"charge": 1, "mass_diff": 42.034364, "priority": 5},
    "[2M+H]+": {"charge": 1, "mass_diff": 1.007276, "priority": 6},
}

ADDUCTS_NEG = {
    "[M-H]-": {"charge": -1, "mass_diff": -1.007276, "priority": 1},
    "[M+Cl]-": {"charge": -1, "mass_diff": 34.969402, "priority": 2},
    "[M+FA-H]-": {"charge": -1, "mass_diff": 44.998201, "priority": 3},
    "[M+Ac-H]-": {"charge": -1, "mass_diff": 59.013851, "priority": 4},
    "[M+Na-2H]-": {"charge": -1, "mass_diff": 20.974667, "priority": 5},
    "[M+K-2H]-": {"charge": -1, "mass_diff": 36.947610, "priority": 6},
    "[2M-H]-": {"charge": -1, "mass_diff": -1.007276, "priority": 7},
}


# --- 质量精度配置（按极性分别设定，依据 QC 实测） ---
# 正、负离子分开采集，两套质量轴校准存在不同系统偏差：
#   QC 实测中位偏差：pos ≈ +7.0 ppm，neg ≈ -1.5 ppm
# 匹配时先按偏差修正理论 m/z，再以 ±mz_tolerance(ppm) 判定。
MODE_DEFAULTS = {
    "pos": {"mz_tolerance": 10.0, "mz_bias_ppm": 7.0},
    "neg": {"mz_tolerance": 10.0, "mz_bias_ppm": -1.5},
}

# 用户指定的重点目标化合物（同分异构体聚类时优先作为代表化合物）
TARGET_LIST = [
    "Retinal", "Retinol", "Retinoic_Acid", "11-cis-Retinol", "Beta-Carotene",
    "11-Cis-Retinal", "Retinol_Palmitate", "11-cis-Retinyl_palmitate",
    "13,14-Dihydroretinol", "4-Hydroxyretinoic_acid",
    "All-trans-18-Hydroxyretinoic_acid", "9-Cis-Retinal", "9-cis-Retinol",
    "15-Hydroxyretin-4-one", "NADPH", "L-Ascorbic_Acid", "Trypanothione",
    "Trypanothione_disulfide",
    "L-Cysteine,_L-gamma-glutamyl-,_bimol._(2->2')-disulfide",
    "L-gamma-Glutamyl-L-cysteinyl-N-(3-((4-aminobutyl)amino)propyl)glycinamide",
    "Glutathionylspermine", "Bis(glutathionyl)spermine",
    "Bis(glutathionyl)spermine_disulfide", "Glutathionylaminopropylcadaverine",
    "Homotrypanothione", "Homotrypanothione_disulfide",
]


# --- 极性判断 ---



# PSI-MS 极性 cvParam
CV_POSITIVE = "MS:1000130"   # positive scan
CV_NEGATIVE = "MS:1000129"   # negative scan


def _cv_present(spectrum, accession):
    """pymzml: spectrum.get(accession) 命中该 cvParam 时返回真值，否则 None"""
    try:
        v = spectrum.get(accession)
    except Exception:
        return False
    if isinstance(v, list):
        return len(v) > 0
    return v is not None


def _get_polarity_from_spectrum(spectrum, fallback_mode=None):
    """
    判定单张谱的极性，返回 (polarity, source)，polarity 为 'pos'/'neg'/None。

    优先级：
      1) cvParam（MS:1000130 positive scan / MS:1000129 negative scan）
         —— 本数据集唯一可靠来源（Agilent 导出的 mzML 没有 filter string）
      2) filter string（"FTMS + p ESI ..."）—— 兼容旧数据集
      3) pymzml polarity 属性（正负切换文件中常为 None）
      4) fallback_mode（--mode 指定的极性，纯极性单模式采集时兜底）
    """
    if _cv_present(spectrum, CV_POSITIVE):
        return "pos", "cv"
    if _cv_present(spectrum, CV_NEGATIVE):
        return "neg", "cv"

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

    if not fs_str:
        try:
            fs = spectrum.get_element_by_path(
                'spectrum/scanList/scan/cvParam[@name="filter string"]')
            if isinstance(fs, dict):
                fs_str = fs.get("value")
            elif isinstance(fs, list) and fs:
                first = fs[0]
                fs_str = first.get("value") if isinstance(first, dict) else str(first)
        except Exception:
            fs_str = None

    if fs_str:
        fs_s = str(fs_str)
        m = re.search(r"(?:FTMS|ITMS|FT-ICR)\s+([+-])\s+", fs_s, re.IGNORECASE)
        if not m:
            m = re.search(r"\s([+-])\s+[pc]\s+(?:ESI|NSI|APCI|APPI)", fs_s, re.IGNORECASE)
        if m:
            return ("pos" if m.group(1) == "+" else "neg"), "filter"

    try:
        p = spectrum.polarity
        if p:
            pl = str(p).lower()
            if "positive" in pl:
                return "pos", "property"
            if "negative" in pl:
                return "neg", "property"
    except Exception:
        pass

    if fallback_mode:
        return fallback_mode, "assumed"
    return None, None


# --- 辅助函数 ---


def load_database(db_path, mode="pos"):
    """加载代谢组学数据库"""
    encodings_to_try = ["utf-8", "utf-8-sig", "gbk", "gb2312", "latin1"]
    df = None
    for enc in encodings_to_try:
        try:
            df = pd.read_csv(db_path, encoding=enc)
            print(f"📊 使用 {enc} 编码加载数据库: {len(df)} 条记录")
            break
        except UnicodeDecodeError:
            continue

    if df is None:
        raise ValueError(f"无法读取数据库文件: {db_path}")

    required_cols = ["compound_name", "MonoisotopicMass"]
    if not all(col in df.columns for col in required_cols):
        raise ValueError(f"数据库必须包含列: {required_cols}")

    adducts_dict = ADDUCTS_POS if mode == "pos" else ADDUCTS_NEG
    print(f"🔍 为模式 '{mode}' 准备加合物列表: {list(adducts_dict.keys())}")

    rt_col = "RT_pos" if mode == "pos" else "RT_neg"
    rt_col = rt_col if rt_col in df.columns else None
    n_rt = 0
    if rt_col:
        n_rt = int(df[rt_col].notna().sum())
        print(f"🔍 检测到 RT 列: {rt_col}（MS/MS 确认，{n_rt} 个化合物有 RT）")
    else:
        print(f"⚠️ 数据库无 {rt_col} 列，RT 约束失效（将依赖 QC 学习 RT）")

    expanded_rows = []
    for _, row in df.iterrows():
        base_mass = row["MonoisotopicMass"]
        compound_name = row["compound_name"]

        for adduct_name, adduct_info in adducts_dict.items():
            theoretical_mz = (base_mass + adduct_info["mass_diff"]) / abs(
                adduct_info["charge"]
            )
            new_row = row.to_dict()
            new_row["mz"] = theoretical_mz
            new_row["adduct"] = adduct_name
            new_row["rt"] = (
                float(row[rt_col]) if (rt_col and pd.notna(row[rt_col])) else np.nan
            )
            new_row["compound"] = compound_name
            new_row["priority"] = adduct_info.get("priority", 999)
            expanded_rows.append(new_row)

    expanded_df = pd.DataFrame(expanded_rows)
    print(f"📊 扩展数据库完成: {len(expanded_df)} 条记录")
    expanded_df["compound"] = expanded_df["compound"].apply(lambda x: x.strip())
    return expanded_df


def filter_database_by_adducts(df, adducts_dict, mode="pos"):
    allowed_adducts = set(adducts_dict.keys())
    filtered_df = df[df["adduct"].isin(allowed_adducts)]
    print(f"🔍 加合物过滤后: {len(filtered_df)} 条记录")
    return filtered_df


def filter_database_by_mz(df, min_mz=50.0, max_mz=1500.0):
    filtered_df = df[(df["mz"] >= min_mz) & (df["mz"] <= max_mz)]
    print(f"🔍 m/z 范围过滤后: {len(filtered_df)} 条记录")
    return filtered_df


def filter_database_by_rt(df, rt_min=None, rt_max=None):
    filtered_df = df.copy()
    if rt_min is not None:
        rt_mask = filtered_df["rt"].isna() | (filtered_df["rt"] >= rt_min)
        filtered_df = filtered_df[rt_mask]
    if rt_max is not None:
        rt_mask = filtered_df["rt"].isna() | (filtered_df["rt"] <= rt_max)
        filtered_df = filtered_df[rt_mask]
    print(f"🔍 RT 范围过滤后: {len(filtered_df)} 条记录")
    return filtered_df


def detect_chromatographic_peaks(
    raw_peaks, mz_bin_tol_ppm=10.0, rt_gap_min=0.05, min_scans=5
):
    """色谱峰检测：m/z bin + RT 连续 run + 峰顶点。"""
    if not raw_peaks:
        return []
    raw_peaks.sort(key=lambda x: x[0])
    peaks = []
    n = len(raw_peaks)
    i = 0
    while i < n:
        mz0 = raw_peaks[i][0]
        bin_peaks = []
        j = i
        while j < n:
            ppm = abs(raw_peaks[j][0] - mz0) / mz0 * 1e6 if mz0 > 0 else float("inf")
            if ppm <= mz_bin_tol_ppm:
                bin_peaks.append(raw_peaks[j])
                j += 1
            else:
                break
        bin_peaks.sort(key=lambda x: x[1])
        run = [bin_peaks[0]]
        for p in bin_peaks[1:]:
            if p[1] - run[-1][1] <= rt_gap_min:
                run.append(p)
            else:
                if len(run) >= min_scans:
                    apex = max(run, key=lambda x: x[2])
                    peaks.append({"mz": apex[0], "rt": apex[1], "intensity": apex[2]})
                run = [p]
        if len(run) >= min_scans:
            apex = max(run, key=lambda x: x[2])
            peaks.append({"mz": apex[0], "rt": apex[1], "intensity": apex[2]})
        i = j
    return peaks


def process_sample_file_optimized(filepath, rt_range, rel_int_threshold, abs_int_threshold,
                                  min_scans=5, mz_bin_tol_ppm=10.0, rt_gap_min=0.05,
                                  target_mode='pos'):
    """单文件处理：逐扫描收集原始峰 + 色谱峰检测。★ 极性过滤。"""
    try:
        import pymzml
        run = pymzml.run.Reader(filepath)   # ★ 去掉 MSlevel=1
    except Exception as e:
        print(f"⚠️ pymzml 打开失败 {filepath}: {e}")
        return []

    rt_min_min = rt_range[0] if (rt_range is not None and rt_range[0] is not None) else -float('inf')
    rt_max_min = rt_range[1] if (rt_range is not None and rt_range[1] is not None) else float('inf')

    raw_peaks = []
    n_total_ms1 = 0
    n_polarity_skipped = 0
    n_polarity_unknown = 0
    n_polarity_assumed = 0

    for spectrum in run:
        try:
            if spectrum.ms_level != 1:
                continue
        except Exception:
            pass
        n_total_ms1 += 1

        pol, pol_source = _get_polarity_from_spectrum(spectrum, fallback_mode=target_mode)
        if pol is None:
            n_polarity_unknown += 1
            continue
        if pol_source == "assumed":
            n_polarity_assumed += 1
        if pol != target_mode:
            n_polarity_skipped += 1
            continue

    
        st = spectrum.scan_time
        if st is None:
            continue
        rt_val = float(st[0])
        if len(st) > 1 and "second" in str(st[1]).lower():
            rt = rt_val / 60.0
        elif rt_val > 200:
            rt = rt_val / 60.0
        else:
            rt = rt_val
        if rt < rt_min_min or rt > rt_max_min:
            continue
        try:
            peaks = spectrum.peaks("centroided")
        except Exception:
            try:
                peaks = spectrum.centroidedPeaks
            except Exception:
                continue
        if peaks is None or len(peaks) == 0:
            continue
        mz_array = peaks[:, 0]
        intensity_array = peaks[:, 1]

        valid_mask = intensity_array >= abs_int_threshold
        if rel_int_threshold > 0 and np.any(valid_mask):
            max_int = np.max(intensity_array[valid_mask])
            if max_int > 0:
                rel_mask = intensity_array >= (rel_int_threshold * max_int)
                valid_mask = valid_mask & rel_mask

        valid_indices = np.where(valid_mask)[0]
        for idx in valid_indices:
            raw_peaks.append((mz_array[idx], rt, intensity_array[idx]))

    if n_total_ms1 > 0:
        msg = (
            f"   [{os.path.basename(filepath)}] MS1={n_total_ms1}, "
            f"极性不匹配跳过={n_polarity_skipped}, 极性未知跳过={n_polarity_unknown}, "
            f"按--mode兜底={n_polarity_assumed}"
        )
        if n_polarity_skipped > 0:
            msg += f"  ⚠️ 正负切换文件，已按 {target_mode} 过滤"
        print(msg)

    return detect_chromatographic_peaks(
        raw_peaks, mz_bin_tol_ppm, rt_gap_min, min_scans
    )


def process_single_file_wrapper(
    file_path,
    rt_range,
    rel_int_threshold,
    abs_int_threshold,
    min_scans=5,
    mz_bin_tol_ppm=10.0,
    rt_gap_min=0.05,
    target_mode="pos",
):
    sample_name = os.path.splitext(os.path.basename(file_path))[0]
    group_name = os.path.basename(os.path.dirname(file_path))
    peaks_data = process_sample_file_optimized(
        file_path,
        rt_range,
        rel_int_threshold,
        abs_int_threshold,
        min_scans,
        mz_bin_tol_ppm,
        rt_gap_min,
        target_mode,
    )
    for peak in peaks_data:
        peak["sample"] = sample_name
        peak["group"] = group_name
    return peaks_data


def collect_peaks_parallel(
    files,
    rt_range,
    rel_int_threshold,
    abs_int_threshold,
    n_workers=None,
    min_scans=5,
    mz_bin_tol_ppm=10.0,
    rt_gap_min=0.05,
    target_mode="pos",
):
    """并行处理多个文件"""
    if not files:
        return []
    if n_workers is None:
        n_workers = max(1, mp.cpu_count() - 1)

    n_workers = min(n_workers, len(files), 8)
    print(
        f"🚀 使用 {n_workers} 个进程并行处理 {len(files)} 个文件（极性={target_mode}）..."
    )

    func = partial(
        process_single_file_wrapper,
        rt_range=rt_range,
        rel_int_threshold=rel_int_threshold,
        abs_int_threshold=abs_int_threshold,
        min_scans=min_scans,
        mz_bin_tol_ppm=mz_bin_tol_ppm,
        rt_gap_min=rt_gap_min,
        target_mode=target_mode,
    )

    all_results = []
    with mp.Pool(processes=n_workers) as pool:
        for res in tqdm(
            pool.imap_unordered(func, files), total=len(files), desc="处理文件"
        ):
            all_results.extend(res)
    return all_results


def match_chunk_to_db(chunk_data, db_list, mz_tolerance, rt_tolerance, mz_bias_ppm=0.0):
    """
    匹配数据块到数据库。

    mz_bias_ppm: 该极性的系统质量偏差（dB = (实测-理论)/理论*1e6）。
                先按偏差修正理论 m/z 再判定窗口：
                    mz_corrected = db_mz * (1 + mz_bias_ppm*1e-6)
    输出 ppm_error 为修正后的残余误差（用于窗口判定/报告的 ppm 列），
    ppm_error_raw 为未修正的原始偏差（保留真实偏差信息）。
    """
    results = []
    bias = 1.0 + (mz_bias_ppm or 0.0) * 1e-6
    for _, row in chunk_data.iterrows():
        sample_mz = row["mz"]
        sample_rt = row["rt"]
        sample_intensity = row["intensity"]
        sample_name = row.get("sample", "Unknown")
        group_name = row.get("group", "Unknown")

        best_match = None
        best_key = None
        best_ppm = float("inf")

        for db_row in db_list:
            db_mz = db_row["mz"]
            db_mz_corr = db_mz * bias
            # 有符号ppm：正值=实测重于理论（与实测偏差表 dB=(实测-理论)/理论 同号）
            ppm_error = (
                (sample_mz - db_mz_corr) / db_mz_corr * 1e6
                if db_mz_corr != 0
                else float("inf")
            )
            ppm_raw = (
                (sample_mz - db_mz) / db_mz * 1e6 if db_mz != 0 else float("inf")
            )

            if abs(ppm_error) <= mz_tolerance:
                db_rt = db_row.get("rt")
                if pd.isna(db_rt):
                    rt_ok = True
                    rt_error = 0
                else:
                    rt_error = abs(db_rt - sample_rt)
                    rt_ok = rt_error <= rt_tolerance

                if rt_ok:
                    priority = db_row.get("priority", 999)
                    # 同分异构体：同一加合物、质量相同，ppm 几乎相等，
                    # 用 isomer_rank（用户清单优先=1）打破平局
                    key = (
                        priority,
                        round(abs(float(ppm_error)), 1),
                        int(db_row.get("isomer_rank", 1) or 1),
                    )

                    if best_key is None or key < best_key:
                        best_key = key
                        best_ppm = ppm_error
                        best_match = {
                            "sample": sample_name,
                            "group": group_name,
                            "compound": db_row["compound"],
                            "mz": sample_mz,
                            "rt": sample_rt,
                            "intensity": sample_intensity,
                            "db_mz": db_mz,
                            "db_rt": db_rt if not pd.isna(db_rt) else np.nan,
                            "adduct": db_row["adduct"],
                            "ppm_error": ppm_error,
                            "ppm_error_raw": ppm_raw,
                            "rt_error": rt_error if not pd.isna(db_rt) else np.nan,
                            "metabolite_type": db_row.get("Metabolite_Type", ""),
                            "category": db_row.get("Category", ""),
                            "origin": db_row.get("origin", ""),
                            "HMDB_ID": db_row.get("HMDB_ID", ""),
                            "KEGGID": db_row.get("KEGGID", ""),
                            "isomer_group": db_row.get("isomer_group", ""),
                            "isomer_size": db_row.get("isomer_size", 1),
                            "isomer_rank": db_row.get("isomer_rank", 1),
                        }

        if best_match:
            results.append(best_match)

    return results


def annotate_isomer_groups(db_df, isomer_ppm=5.0, target_list=None):
    """
    同分异构体聚类标注（MS1 层面无法区分的化合物）。

    判定规则（两级）：
      1) 主规则：同一加合物 + 相同分子式（Molecular_Formula）→ 结构异构体，
         精确质量必然相同，MS1 无法区分（如 Retinal/9-Cis-Retinal/11-Cis-Retinal 均为 C20H28O）；
      2) 兜底：数据库缺分子式的条目，按同加合物 + m/z 相对差 <= isomer_ppm 聚类
         （union-find 单链接，按 m/z 升序处理）。

    追加列：
      isomer_group : "ISO_A", "ISO_B"...（>=2 个成员才有组名，否则空）
      isomer_size  : 组内成员数（1 表示非同分异构体）
      isomer_rank  : 组内优先级序号，TARGET_LIST 成员按清单顺序排 1..k，
                     非清单成员排在其后（保持 DB 原顺序）

    返回新的 DataFrame（不修改入参）。
    """
    import numpy as np

    df = db_df.reset_index(drop=True).copy()
    df["isomer_group"] = ""
    df["isomer_size"] = 1
    df["isomer_rank"] = 1

    if df.empty:
        return df

    target_list = target_list or []
    tgt_rank = {name: i for i, name in enumerate(target_list, start=1)}

    parent = list(range(len(df)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    # —— 主规则：同加合物 + 同分子式 ——
    formula_col = "Molecular_Formula" if "Molecular_Formula" in df.columns else None
    has_formula = pd.Series(False, index=df.index)
    if formula_col:
        fmt = df[formula_col].astype(str).str.strip().str.replace(" ", "", regex=False)
        has_formula = fmt.notna() & (fmt != "") & (fmt != "nan") & (fmt != "None")
        key = df["adduct"].astype(str) + "|" + fmt
        for _, g in df[has_formula].groupby(key[has_formula]):
            idxs = g.index.to_list()
            if len(idxs) > 1:
                first = idxs[0]
                for other in idxs[1:]:
                    union(first, other)

    # —— 兜底：无分子式的条目按 m/z 容差聚类 ——
    rest = df[~has_formula]
    tol = isomer_ppm * 1e-6
    for adduct, g in rest.groupby("adduct"):
        idxs = g.index.to_list()
        order = sorted(idxs, key=lambda i: df.at[i, "mz"])
        for a_pos in range(len(order)):
            ia = order[a_pos]
            mz_a = df.at[ia, "mz"]
            for b_pos in range(a_pos + 1, len(order)):
                ib = order[b_pos]
                mz_b = df.at[ib, "mz"]
                if mz_b > mz_a * (1 + tol) * (1 + 1e-9):
                    break
                union(ia, ib)

    groups = {}
    for i in range(len(df)):
        groups.setdefault(find(i), []).append(i)

    g_no = 0
    for members in groups.values():
        if len(members) < 2:
            continue
        g_no += 1
        gname = f"ISO_{g_no:03d}"
        # 组内排序：TARGET_LIST 成员按清单顺序，其余按 DB 顺序
        members_sorted = sorted(
            members,
            key=lambda i: (tgt_rank.get(df.at[i, "compound"], 10**6), i),
        )
        for rank, i in enumerate(members_sorted, start=1):
            df.at[i, "isomer_group"] = gname
            df.at[i, "isomer_size"] = len(members)
            df.at[i, "isomer_rank"] = rank

    n_groups = g_no
    n_iso = int((df["isomer_size"] > 1).sum())
    print(f"  🧬 同分异构体聚类: {n_iso} 个化合物 / {n_groups} 组")
    return df


def match_peaks_to_db_parallel(
    sample_peak_df, db_df, mz_tolerance, rt_tolerance, n_workers=None, mz_bias_ppm=0.0
):
    """并行匹配样本峰到数据库"""
    if sample_peak_df.empty or db_df.empty:
        print("⚠️ 样本峰或数据库为空")
        return pd.DataFrame()

    if n_workers is None:
        n_workers = max(1, mp.cpu_count() - 1)

    n_workers = min(n_workers, 8)

    db_list = db_df.to_dict("records")
    print(f"  📊 样本峰: {len(sample_peak_df)}, 数据库: {len(db_list)}")
    print(f"  🚀 使用 {n_workers} 个进程并行匹配...")

    chunk_size = max(1, len(sample_peak_df) // (n_workers * 10))
    chunks = [
        sample_peak_df.iloc[i : i + chunk_size]
        for i in range(0, len(sample_peak_df), chunk_size)
    ]

    func = partial(
        match_chunk_to_db,
        db_list=db_list,
        mz_tolerance=mz_tolerance,
        rt_tolerance=rt_tolerance,
        mz_bias_ppm=mz_bias_ppm,
    )

    all_results = []
    with mp.Pool(processes=n_workers) as pool:
        for results in tqdm(
            pool.imap_unordered(func, chunks), total=len(chunks), desc="匹配进度"
        ):
            all_results.extend(results)

    print(f"  📊 匹配结果: {len(all_results)} 个")
    return pd.DataFrame(all_results)


def correct_rt_based_on_qc(target_peak_df, qc_peak_df, cv_threshold=0.3):
    """基于QC样品的稳定化合物进行RT校正"""
    if qc_peak_df.empty or target_peak_df.empty:
        print("⚠️ QC数据为空，跳过RT校正")
        return target_peak_df

    print(f"\n📊 开始RT校正...")

    qc_stats = (
        qc_peak_df.groupby("compound")
        .agg({"rt": ["mean", "std", "count"], "sample": "nunique"})
        .reset_index()
    )

    qc_stats.columns = ["compound", "rt_mean", "rt_std", "peak_count", "sample_count"]
    qc_stats["rsd"] = qc_stats["rt_std"] / qc_stats["rt_mean"]
    total_qc_samples = qc_peak_df["sample"].nunique()

    stable_compounds = qc_stats[
        (qc_stats["peak_count"] >= 3)
        & (qc_stats["rsd"] < cv_threshold)
        & (qc_stats["sample_count"] >= total_qc_samples * 0.67)
    ].copy()

    if len(stable_compounds) < 5:
        print(f"⚠️ 稳定化合物不足5个，跳过RT校正")
        return target_peak_df

    qc_rt_ref = dict(zip(stable_compounds["compound"], stable_compounds["rt_mean"]))

    sample_shifts = {}
    for sample in target_peak_df["sample"].unique():
        sample_data = target_peak_df[target_peak_df["sample"] == sample]
        shifts = []
        for compound in stable_compounds["compound"]:
            compound_data = sample_data[sample_data["compound"] == compound]
            if not compound_data.empty:
                sample_rt = compound_data["rt"].mean()
                qc_rt = qc_rt_ref.get(compound)
                if qc_rt is not None and not pd.isna(sample_rt) and not pd.isna(qc_rt):
                    shifts.append(sample_rt - qc_rt)
        if shifts:
            sample_shifts[sample] = np.median(shifts)

    if not sample_shifts:
        return target_peak_df

    corrected_df = target_peak_df.copy()
    corrected_df["rt_original"] = corrected_df["rt"]

    for sample, shift in sample_shifts.items():
        mask = corrected_df["sample"] == sample
        corrected_df.loc[mask, "rt"] = corrected_df.loc[mask, "rt"] - shift

    print(f"✅ RT校正完成！{len(sample_shifts)} 个样本")
    return corrected_df


def filter_by_blk_with_ratio(
    target_df, blk_df, intensity_ratio=0.1, min_blk_intensity=1000
):
    """空白过滤：使用强度比率"""
    if blk_df.empty or target_df.empty:
        print("   跳过 BLK 过滤")
        return target_df

    print(f"\n📊 BLK过滤...")

    blk_intensity = blk_df.groupby("compound")["intensity"].mean().reset_index()
    blk_intensity.columns = ["compound", "blk_mean"]
    blk_intensity = blk_intensity[blk_intensity["blk_mean"] >= min_blk_intensity]

    if blk_intensity.empty:
        return target_df

    sample_intensity = (
        target_df.groupby(["sample", "compound"])["intensity"].mean().reset_index()
    )
    sample_intensity.columns = ["sample", "compound", "sample_mean"]

    sample_intensity = sample_intensity.merge(blk_intensity, on="compound", how="left")
    sample_intensity["blk_mean"] = sample_intensity["blk_mean"].fillna(0)
    sample_intensity["blk_ratio"] = sample_intensity["blk_mean"] / (
        sample_intensity["sample_mean"] + 1
    )

    keep_compounds = sample_intensity[sample_intensity["blk_ratio"] <= intensity_ratio][
        "compound"
    ].unique()

    filtered_df = target_df[target_df["compound"].isin(keep_compounds)]
    print(f"   过滤后剩余 {len(filtered_df)} 个匹配")

    return filtered_df


def classify_file_by_path(filepath, work_dir, mode):
    """
    根据文件路径分类。兼容两种结构：
      A) work_dir/{mode}/{group}/*.mzML   （第一段是 pos/neg）
      B) work_dir/{group}/*.mzML          （第一段是组名，无 mode 中间层）
    qc → QC；blk/blank/空白 → BLK；msms/ms2 → MSMS（排除）；其余 → SAMPLE。
    """
    rel_path = os.path.relpath(filepath, work_dir)
    path_parts = [p.lower() for p in rel_path.split(os.sep)]

    # 结构 A：第一段是 pos/neg，必须与 --mode 一致
    if path_parts and path_parts[0] in ("pos", "neg"):
        if path_parts[0] != mode.lower():
            return None
        path_parts = path_parts[1:]
    # 结构 B：第一段不是 pos/neg，不校验 mode（由 --mode 参数驱动极性过滤）

    # 只看目录名部分（最后一个是文件名）
    for part in path_parts[:-1]:
        if part in ("qc", "qcsample", "qc_sample"):
            return "qc"
        if part in ("blk", "blank", "空白", "blanks"):
            return "blk"
        if part in ("msms", "ms2"):
            return "msms"
    return "sample"


def aggregate_by_compound(df):
    """按化合物聚合，取强度最高值"""
    if df.empty:
        return df

    agg_df = (
        df.sort_values("intensity", ascending=False)
        .drop_duplicates(subset=["sample", "compound"])
        .copy()
    )
    print(f"   聚合: {len(df)} -> {len(agg_df)} 条记录")
    return agg_df


def build_rt_reference(qc_matched, min_qc_samples=3, rt_rsd_cv=0.2):
    """从 QC 样本学习 RT 参考库。"""
    rt_ref = {}
    if qc_matched is None or qc_matched.empty:
        print("⚠️ QC 匹配为空，无法建立 RT 参考库（RT 约束仍将失效）")
        return rt_ref
    for compound, grp in qc_matched.groupby("compound"):
        n_samples = grp["sample"].nunique()
        if n_samples < min_qc_samples:
            continue
        rts = grp["rt"].dropna()
        if len(rts) == 0:
            continue
        rt_mean = rts.mean()
        rt_std = rts.std()
        rsd = rt_std / rt_mean if rt_mean > 0 else float("inf")
        if rsd < rt_rsd_cv:
            rt_ref[compound] = rt_mean
    print(f"📊 建立 RT 参考库: {len(rt_ref)} 个化合物")
    return rt_ref


def apply_rt_reference(db_df, rt_ref):
    """把 QC 学到的 RT 填入数据库空缺（不覆盖 MS/MS 确认的 RT）"""
    db_df = db_df.copy()
    qc_rt = db_df["compound"].map(rt_ref)
    missing = db_df["rt"].isna()
    db_df.loc[missing, "rt"] = qc_rt[missing]
    n_conf = int((~missing).sum())
    n_fill = int(missing.sum())
    print(
        f"📊 RT 约束: MS/MS 确认 {n_conf} 条 + QC 学习填充 {n_fill} 条（保留 MS/MS RT 优先）"
    )
    return db_df


def main():
    parser = argparse.ArgumentParser(
        description="靶向代谢物提取（适配分组文件夹结构，支持正负切换 mzML）"
    )
    parser.add_argument("--mode", type=str, required=True, choices=["pos", "neg"])
    parser.add_argument("--db", type=str, required=True)
    parser.add_argument("--work_dir", type=str, required=True)
    parser.add_argument("--rt_min", type=float, default=None)
    parser.add_argument("--rt_max", type=float, default=None)
    parser.add_argument("--rt_tolerance", type=float, default=0.3)
    parser.add_argument("--mz_tolerance", type=float, default=None,
                        help="匹配窗口(ppm)；默认按极性取 MODE_DEFAULTS（pos/neg 均 10 ppm）")
    parser.add_argument("--mz_bias_ppm", type=float, default=None,
                        help="该极性系统质量偏差(ppm)；默认按极性取 MODE_DEFAULTS（pos +7.0 / neg -1.5）")
    parser.add_argument("--isomer_ppm", type=float, default=5.0,
                        help="同分异构体聚类的 m/z 相对容差(ppm)，同一加合物内判定")
    parser.add_argument("--rel_int_threshold", type=float, default=0.01)
    parser.add_argument("--abs_int_threshold", type=float, default=1000)
    parser.add_argument("--blk_ratio", type=float, default=0.1)
    parser.add_argument("--blk_min_intensity", type=float, default=500)
    parser.add_argument("--min_scans", type=int, default=5)
    parser.add_argument("--rt_gap_min", type=float, default=0.05)
    parser.add_argument("--mz_bin_tol_ppm", type=float, default=10.0)
    parser.add_argument("--relaxed_filtering", action="store_true")
    parser.add_argument("--output_suffix", type=str, default="")
    parser.add_argument("--n_workers", type=int, default=None)
    parser.add_argument("--no_rt_correction", action="store_true", default=False)
    parser.add_argument(
        "--include_qc_in_targets",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="把 QC 样本也写入 targets（QC 有独立 MS/MS 文件，MSI Level 2 验证依赖 QC 行）",
    )

    args = parser.parse_args()

    # 按极性套用质量精度默认值（正/负分开采集，两套质量轴偏差不同）
    mode_defaults = MODE_DEFAULTS.get(args.mode, {"mz_tolerance": 10.0, "mz_bias_ppm": 0.0})
    if args.mz_tolerance is None:
        args.mz_tolerance = mode_defaults["mz_tolerance"]
    if args.mz_bias_ppm is None:
        args.mz_bias_ppm = mode_defaults["mz_bias_ppm"]
    print(f"🎯 匹配参数: mz_tolerance={args.mz_tolerance} ppm, "
          f"mz_bias_ppm={args.mz_bias_ppm:+.1f} ppm, rt_tolerance={args.rt_tolerance} min")

    if args.n_workers is None:
        args.n_workers = max(1, min(mp.cpu_count() - 1, 8))
    else:
        args.n_workers = min(args.n_workers, 8)

    print(f"💻 CPU核心: {mp.cpu_count()}, 进程数: {args.n_workers}")
    print(f"🔬 目标极性: {args.mode}（正负切换文件将只保留 {args.mode} 离子 MS1）")

    if args.relaxed_filtering:
        print("🔧 宽松模式")
        args.blk_ratio = args.blk_ratio * 2 if args.blk_ratio else 0.2
        args.abs_int_threshold = (
            args.abs_int_threshold / 2 if args.abs_int_threshold else 250
        )

    # 1. 加载数据库
    print("\n" + "=" * 60)
    print("1️⃣ 加载数据库...")
    raw_db = load_database(args.db, mode=args.mode)

    print("\n2️⃣ 过滤数据库...")
    adducts_dict = ADDUCTS_POS if args.mode == "pos" else ADDUCTS_NEG
    db_pass_adduct = filter_database_by_adducts(raw_db, adducts_dict, mode=args.mode)
    db_pass_mz = filter_database_by_mz(db_pass_adduct)
    final_db = filter_database_by_rt(db_pass_mz, rt_min=args.rt_min, rt_max=args.rt_max)
    print(f"   最终数据库: {len(final_db)} 条")

    # 同分异构体聚类（MS1 无法区分同质量异构体，先标注再匹配）
    final_db = annotate_isomer_groups(
        final_db, isomer_ppm=args.isomer_ppm, target_list=TARGET_LIST
    )
    n_iso_groups = final_db.loc[final_db["isomer_size"] > 1, "isomer_group"].nunique()
    print(f"   同分异构体组数: {n_iso_groups}")

    # 2. 搜索 mzML 文件
    print("\n3️⃣ 搜索 mzML 文件...")
    extensions = [".mzML", ".mzml", ".mzXML", ".mzxml"]
    file_collections = {"qc": [], "blk": [], "msms": [], "sample": []}

    for root, dirs, files in os.walk(args.work_dir):
        for file in files:
            if any(file.lower().endswith(ext.lower()) for ext in extensions):
                filepath = os.path.join(root, file)
                file_type = classify_file_by_path(filepath, args.work_dir, args.mode)
                if file_type is not None:
                    file_collections[file_type].append(filepath)

    if file_collections["msms"]:
        print(
            f"   ⚠️ 排除 MSMS 目录下文件: {len(file_collections['msms'])} 个（不参与定量）"
        )
    else:
        print(
            "   ℹ️ 未发现独立 MSMS 目录（MS/MS 与 MS1 在同一文件中时，"
            "已用 MSlevel=1 + 极性过滤只用同极性 MS1 谱）"
        )

    print(f"📁 发现文件:")
    print(f"   QC    = {len(file_collections['qc'])}")
    print(f"   BLK   = {len(file_collections['blk'])}")
    print(f"   MSMS  = {len(file_collections['msms'])} (排除，不参与定量)")
    print(f"   SAMPLE= {len(file_collections['sample'])}")

    rt_range = (args.rt_min, args.rt_max)
    pk_kwargs = dict(
        min_scans=args.min_scans,
        mz_bin_tol_ppm=args.mz_bin_tol_ppm,
        rt_gap_min=args.rt_gap_min,
        target_mode=args.mode,
    )

    # 3. QC 样本（提取 + 匹配 + 学习 RT）
    print("\n4️⃣ 提取 QC 样本...")
    qc_matched = pd.DataFrame()
    if file_collections["qc"]:
        qc_peaks = collect_peaks_parallel(
            file_collections["qc"],
            rt_range,
            args.rel_int_threshold,
            args.abs_int_threshold,
            args.n_workers,
            **pk_kwargs,
        )
        if qc_peaks:
            qc_df = pd.DataFrame(qc_peaks)
            if not qc_df.empty:
                qc_matched = match_peaks_to_db_parallel(
                    qc_df,
                    final_db,
                    args.mz_tolerance,
                    args.rt_tolerance,
                    args.n_workers,
                    mz_bias_ppm=args.mz_bias_ppm,
                )
                print(f"✅ QC 匹配: {len(qc_matched)}")
                rt_ref = build_rt_reference(qc_matched)
                final_db = apply_rt_reference(final_db, rt_ref)

    # 4. 目标样本（用带 RT 的数据库匹配）
    print("\n5️⃣ 提取目标样本...")
    target_matched = pd.DataFrame()
    if file_collections["sample"]:
        target_peaks = collect_peaks_parallel(
            file_collections["sample"],
            rt_range,
            args.rel_int_threshold,
            args.abs_int_threshold,
            args.n_workers,
            **pk_kwargs,
        )
        if target_peaks:
            target_df = pd.DataFrame(target_peaks)
            if not target_df.empty:
                target_matched = match_peaks_to_db_parallel(
                    target_df,
                    final_db,
                    args.mz_tolerance,
                    args.rt_tolerance,
                    args.n_workers,
                    mz_bias_ppm=args.mz_bias_ppm,
                )
                print(f"✅ 目标匹配: {len(target_matched)}")

                if not args.no_rt_correction and not qc_matched.empty:
                    print("\n🔄 RT 校正...")
                    target_matched = correct_rt_based_on_qc(target_matched, qc_matched)

    # 4b. QC 样本并入 targets（QC 有独立 MS/MS 文件 → MSI Level 2 依赖 QC 行）
    if args.include_qc_in_targets and not qc_matched.empty:
        print("\n4️⃣b 合并 QC 样本到 targets...")
        if target_matched.empty:
            target_matched = qc_matched.copy()
        else:
            target_matched = pd.concat(
                [target_matched, qc_matched], ignore_index=True, sort=False
            )
        print(f"   合并后: {len(target_matched)} 行（含 {qc_matched['sample'].nunique()} 个 QC 样本）")

    # 5. BLK 样本（溶剂空白）
    print("\n6️⃣ 提取 BLK 样本...")
    blk_matched = pd.DataFrame()
    if file_collections["blk"]:
        blk_peaks = collect_peaks_parallel(
            file_collections["blk"],
            rt_range,
            args.rel_int_threshold,
            args.abs_int_threshold,
            args.n_workers,
            **pk_kwargs,
        )
        if blk_peaks:
            blk_df = pd.DataFrame(blk_peaks)
            if not blk_df.empty:
                blk_matched = match_peaks_to_db_parallel(
                    blk_df,
                    final_db,
                    args.mz_tolerance,
                    args.rt_tolerance,
                    args.n_workers,
                    mz_bias_ppm=args.mz_bias_ppm,
                )
                print(f"✅ BLK 匹配: {len(blk_matched)}")

    # 6. BLK 过滤（溶剂空白）
    print("\n7️⃣ BLK 过滤...")
    if not blk_matched.empty and not target_matched.empty:
        target_matched = filter_by_blk_with_ratio(
            target_matched,
            blk_matched,
            intensity_ratio=args.blk_ratio,
            min_blk_intensity=args.blk_min_intensity,
        )
    else:
        print("   跳过 BLK 过滤")

    # 7. 聚合
    print("\n8️⃣ 化合物聚合...")
    if not target_matched.empty:
        target_matched = aggregate_by_compound(target_matched)
    if not blk_matched.empty:
        blk_matched = aggregate_by_compound(blk_matched)

    # 8. 输出
    print("\n9️⃣ 输出结果...")
    if target_matched.empty:
        print("❌ 无结果")
        output_file = f"targets_{args.mode}_filtered_empty{args.output_suffix}.csv"
        pd.DataFrame().to_csv(output_file, index=False)
    else:
        cols = [
            "sample",
            "group",
            "compound",
            "adduct",
            "intensity",
            "mz",
            "rt",
            "db_mz",
            "db_rt",
            "ppm_error",
            "ppm_error_raw",
            "rt_error",
            "metabolite_type",
            "category",
            "origin",
            "HMDB_ID",
            "KEGGID",
            "isomer_group",
            "isomer_size",
            "isomer_rank",
        ]
        existing = [c for c in cols if c in target_matched.columns]
        target_matched = target_matched[existing]
        target_matched = target_matched.sort_values(["group", "sample", "compound"])

        output_file = f"targets_{args.mode}_filtered{args.output_suffix}.csv"
        target_matched.to_csv(output_file, index=False, encoding="utf-8-sig")

        print(f"\n✅ 完成！")
        print(f"💾 {output_file}")
        print(f"📊 样本数: {target_matched['sample'].nunique()}")
        print(f"📊 组数: {target_matched['group'].nunique()}")
        print(f"📊 化合物数: {target_matched['compound'].nunique()}")

        # QA 统计（供方法学/审稿回复使用）
        qa = {
            "mode": args.mode,
            "mz_tolerance_ppm": args.mz_tolerance,
            "mz_bias_ppm": args.mz_bias_ppm,
            "rt_tolerance_min": args.rt_tolerance,
            "isomer_ppm": args.isomer_ppm,
            "n_samples": int(target_matched["sample"].nunique()),
            "n_qc_samples_included": int(
                target_matched.loc[
                    target_matched["sample"].astype(str).str.contains("QC"), "sample"
                ].nunique()
            ),
            "n_groups": int(target_matched["group"].nunique()),
            "n_compounds": int(target_matched["compound"].nunique()),
            "n_matches": int(len(target_matched)),
            "n_isomer_groups": int(
                target_matched.loc[target_matched["isomer_size"] > 1, "isomer_group"]
                .nunique()
            ),
            "n_isomer_compounds": int(
                target_matched.loc[target_matched["isomer_size"] > 1, "compound"]
                .nunique()
            ),
            "ppm_error_abs_median": float(
                np.nanmedian(np.abs(target_matched["ppm_error"].astype(float)))
            ),
            "ppm_error_abs_p95": float(
                np.nanpercentile(np.abs(target_matched["ppm_error"].astype(float)), 95)
            )
            if len(target_matched)
            else None,
            "ppm_error_raw_median": float(
                np.nanmedian(np.abs(target_matched["ppm_error_raw"].astype(float)))
            )
            if "ppm_error_raw" in target_matched.columns
            else None,
            "targets_hit": sorted(
                set(target_matched["compound"]).intersection(set(TARGET_LIST))
            ),
            "targets_missed": sorted(
                set(TARGET_LIST) - set(target_matched["compound"])
            ),
        }
        qa_file = f"qa_extract_{args.mode}{args.output_suffix}.json"
        with open(qa_file, "w", encoding="utf-8") as f:
            json.dump(qa, f, ensure_ascii=False, indent=2)
        print(f"💾 QA 统计: {qa_file}")

    # 输出 BLK 结果供检查
    if not blk_matched.empty:
        blk_cols = [
            "sample",
            "group",
            "compound",
            "adduct",
            "intensity",
            "mz",
            "rt",
            "db_mz",
            "db_rt",
            "metabolite_type",
            "category",
        ]
        blk_out = blk_matched[[c for c in blk_cols if c in blk_matched.columns]]
        blk_file = f"targets_{args.mode}_blk{args.output_suffix}.csv"
        blk_out.to_csv(blk_file, index=False, encoding="utf-8-sig")
        print(
            f"💾 BLK 空白结果: {blk_file}（{blk_matched['compound'].nunique()} 个化合物）"
        )


if __name__ == "__main__":
    main()
