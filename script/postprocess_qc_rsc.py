#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
合并正负离子模式 targets → feature_table + feature_info

修复（相对旧版）:
  ★ 保留 MS2 验证标注列（msms_*）
  ★ 用 --db 参数 merge MS1 数据库，补充 HMDB_ID / KEGGID / 分子式 / MonoisotopicMass 等
  ★ 多列容错：targets 里没有的列自动跳过
  ★ feature_info 按 Feature_ID + compound_name + 注释 + MS2 证据 完整排列

输入:
  --pos / --neg   targets_{mode}_filtered_annotated.csv
                  （annotate_msms_to_targets.py 的输出，已含 msms_* 列）
  --db            ms1_polar_db_RT_final.csv（MS1 数据库，含 compound_name + HMDB_ID + KEGGID + ...）
  --output-tab    feature_table.csv
  --output-info   feature_info.csv
"""

import pandas as pd
import numpy as np
import argparse
import os


# feature_info 里要保留的 MS2 列
MSMS_COLS = [
    'msms_validated',
    'msms_confidence',
    'msms_evidence',
    'msms_pos_confidence',
    'msms_neg_confidence',
    'msms_n_matched_frags',
    'msms_frag_coverage',
    'msms_best_adduct',
    'msi_level',
    'msi_level_pos',
    'msi_level_neg',
]

# 从 targets 里带过来的其他注释列（如 metabolite_type / category / origin）
EXTRA_INFO_COLS = [
    'metabolite_type',
    'category',
    'origin',
    'adduct',
    'mz',
    'rt',
    'ppm_error',
    'ppm_error_raw',
    'rt_error',
    'isomer_group',
    'isomer_size',
]

# 从 MS1 DB 里 merge 的注释列
DB_INFO_COLS = [
    'HMDB_ID',
    'KEGGID',
    'Molecular_Formula',
    'MonoisotopicMass',
    'smiles',
    'inchikey',
    'origin',
]


def load_db(db_path):
    """加载 MS1 数据库，返回 compound_name → 注释字典。"""
    if db_path is None or not os.path.exists(db_path):
        print(f"⚠️ DB 文件不存在: {db_path}，跳过 DB 注释")
        return None

    encodings = ['utf-8', 'utf-8-sig', 'gbk', 'gb2312', 'latin1']
    db = None
    for enc in encodings:
        try:
            db = pd.read_csv(db_path, encoding=enc)
            print(f"📊 DB 加载 ({enc}): {len(db)} 行, {db.shape[1]} 列")
            break
        except UnicodeDecodeError:
            continue

    if db is None:
        print(f"⚠️ 无法读取 DB: {db_path}，跳过 DB 注释")
        return None

    if 'compound_name' not in db.columns:
        print(f"⚠️ DB 缺少 compound_name 列，跳过 DB 注释")
        return None

    db['compound_name'] = db['compound_name'].astype(str).str.strip()

    # 只保留存在且非空的列
    keep_cols = ['compound_name'] + [c for c in DB_INFO_COLS if c in db.columns]
    # 去重（同一 compound 可能有多条）
    db_sub = db[keep_cols].drop_duplicates('compound_name', keep='first')
    return db_sub


def summarize_dominant(combined_df):
    """Per-compound dominant ion (mode+adduct) by summed intensity.

    Returns DataFrame indexed by compound with:
      mode_dom, adduct_dom, mz, rt, ppm_error, ppm_error_raw, rt_error,
      isomer_group, isomer_size, metabolite_type, category, origin,
      mode_list, n_modes, n_ion_forms
    """
    import numpy as np
    g = combined_df.groupby(['compound', 'mode', 'adduct'], dropna=False)['intensity'].sum().reset_index()
    g = g.sort_values(['compound', 'intensity'], ascending=[True, False])
    dom = g.drop_duplicates('compound', keep='first').set_index('compound')
    out = pd.DataFrame(index=dom.index)
    out['mode_dom'] = dom['mode']
    out['adduct_dom'] = dom['adduct']

    key = combined_df.set_index('compound')
    for col in ['isomer_group', 'isomer_size', 'metabolite_type', 'category', 'origin']:
        if col in key.columns:
            out[col] = key.groupby(level=0)[col].first()
    for col in ['mz', 'rt', 'ppm_error', 'ppm_error_raw', 'rt_error']:
        if col not in key.columns:
            continue
        vals = {}
        for comp, sub in key.groupby(level=0):
            if comp in dom.index:
                dm = dom.loc[comp, 'mode']
                da = dom.loc[comp, 'adduct']
                s = sub[(sub['mode'] == dm) & (sub['adduct'] == da)][col].dropna()
                vals[comp] = float(s.median()) if len(s) else np.nan
        out[col] = pd.Series(vals)
    modes = combined_df.groupby('compound')['mode'].apply(lambda s: '/'.join(sorted(set(map(str, s)))))
    out['mode_list'] = modes
    out['n_modes'] = combined_df.groupby('compound')['mode'].nunique()
    out['n_ion_forms'] = combined_df.groupby('compound')['adduct'].nunique()
    return out


def main():
    parser = argparse.ArgumentParser(description='合并正负离子模式 targets → feature_table + feature_info')
    parser.add_argument('--pos', required=False, default=None,
                        help='阳离子 targets（建议用 *_annotated.csv）')
    parser.add_argument('--neg', required=False, default=None,
                        help='阴离子 targets（建议用 *_annotated.csv）')
    parser.add_argument('--db', required=True,
                        help='MS1 数据库（含 compound_name + HMDB_ID + KEGGID 等）')
    parser.add_argument('--output-tab', required=True)
    parser.add_argument('--output-info', required=True)

    args = parser.parse_args()

    combined_dfs = []

    for mode, file_path in [('pos', args.pos), ('neg', args.neg)]:
        if file_path is None:
            continue

        print(f"\n加载 {mode} 模式: {file_path}")
        if not os.path.exists(file_path):
            print(f"  ⚠️ 文件不存在，跳过")
            continue

        df = pd.read_csv(file_path, encoding='utf-8-sig')
        print(f"  原始: {len(df)} 行, {df['compound'].nunique()} 化合物, {df.shape[1]} 列")

        df['intensity'] = pd.to_numeric(df['intensity'], errors='coerce').fillna(0)
        df = df[df['intensity'] > 0]
        if df.empty:
            print(f"  ⚠️ {mode} 模式无有效数据")
            continue

        df = df.rename(columns={'sample': 'sample_names'})
        df['mode'] = mode
        combined_dfs.append(df)
        print(f"  有效记录: {len(df)}, 化合物: {df['compound'].nunique()}")

    if not combined_dfs:
        print("❌ 无有效数据")
        return

    combined_df = pd.concat(combined_dfs, ignore_index=True)

    # 去重：每样本每化合物保留最大强度（若两种模式都有，取较强的一个）
    idx = combined_df.groupby(['sample_names', 'compound'])['intensity'].idxmax()
    combined_df = combined_df.loc[idx].reset_index(drop=True)

    # 宽表
    pivot_df = combined_df.pivot(index='compound', columns='sample_names', values='intensity')
    pivot_df = pivot_df.fillna(0)

    # Feature_ID
    pivot_df = pivot_df.reset_index()
    pivot_df['Feature_ID'] = 'F_' + (pivot_df.index + 1).astype(str)

    sample_cols = [c for c in pivot_df.columns if c not in ['compound', 'Feature_ID']]
    pivot_df = pivot_df[['Feature_ID', 'compound'] + sample_cols]

    pivot_df.to_csv(args.output_tab, index=False, encoding='utf-8-sig')

    # ---------- 构造 feature_info ----------
    info_df = pivot_df[['Feature_ID', 'compound']].rename(
        columns={'compound': 'compound_name'}
    ).copy()

    # 模式信息
    mode_map = combined_df.groupby('compound')['mode'].first()
    info_df['mode'] = info_df['compound_name'].map(mode_map)

    # 从 targets 带过来的注释列（可能不存在）
    print(f"\n📊 从 targets 提取注释列（按主加合物取中位数）:")
    dom = summarize_dominant(combined_df)
    for col in EXTRA_INFO_COLS:
        src_col = col
        if col in ('mode', 'adduct', 'mz', 'rt', 'ppm_error', 'ppm_error_raw', 'rt_error'):
            src_col = {'mode': 'mode_dom', 'adduct': 'adduct_dom'}.get(col, col)
        if src_col in dom.columns:
            info_df[col] = info_df['compound_name'].map(dom[src_col])
            print(f"   ✅ {col}")
    for col in ['mode_list', 'n_modes', 'n_ion_forms']:
        info_df[col] = info_df['compound_name'].map(dom[col])
    print(f"   ✅ mode_list / n_modes / n_ion_forms")

    # ★ 关键：保留 MS2 验证标注列
    print(f"\n📊 从 targets 提取 MS2 标注列:")
    for col in MSMS_COLS:
        if col in combined_df.columns:
            # 数值列取最大（多模式合并时取"证据更强"的），字符列取 first
            if col == 'msms_validated':
                col_map = combined_df.groupby('compound')[col].max()
            elif col == 'msms_n_matched_frags':
                col_map = combined_df.groupby('compound')[col].max()
            elif col == 'msms_frag_coverage':
                col_map = combined_df.groupby('compound')[col].max()
            elif col == 'msms_confidence':
                # 综合置信度：High > Medium > Low > NoMS2 > NotDetected
                rank = {'High': 3, 'Medium': 2, 'Low': 1, 'NoMS2': 0}
                tmp = combined_df.copy()
                tmp['_rank'] = tmp[col].map(rank).fillna(-1)
                idx2 = tmp.groupby('compound')['_rank'].idxmax()
                col_map = tmp.loc[idx2].set_index('compound')[col]
            elif col == 'msi_level':
                # MSI：取最强证据（Level 2 最优，数字最小）
                rank = {'Level 2': 2, 'Level 3': 3, 'Level 4': 4}
                tmp = combined_df.copy()
                tmp['_rank'] = tmp[col].map(rank).fillna(9)
                idx2 = tmp.groupby('compound')['_rank'].idxmin()
                col_map = tmp.loc[idx2].set_index('compound')[col]
            else:
                col_map = combined_df.groupby('compound')[col].first()
            info_df[col] = info_df['compound_name'].map(col_map)
            print(f"   ✅ {col}")
        else:
            print(f"   ⚠️ {col} 不存在（targets 未标注）")

    # ★ 关键：用 DB merge 补充注释
    print(f"\n📊 从 DB merge 注释:")
    db = load_db(args.db)
    if db is not None:
        info_df = info_df.merge(db, on='compound_name', how='left')
        # 冲突列（如 origin 在 targets 和 DB 都有），优先 targets
        if 'origin_x' in info_df.columns:
            info_df['origin'] = info_df['origin_x'].fillna(info_df['origin_y'])
            info_df = info_df.drop(columns=['origin_x', 'origin_y'])
        # 统计匹配率
        for c in ['HMDB_ID', 'KEGGID']:
            if c in info_df.columns:
                n_matched = info_df[c].notna().sum()
                print(f"   ✅ {c}: {n_matched}/{len(info_df)} 匹配")
            else:
                print(f"   ⚠️ DB 里无 {c} 列")
    else:
        print(f"   ⚠️ 跳过 DB 注释")

    # 整理列顺序
    priority_cols = ['Feature_ID', 'compound_name', 'mode']

    # ★ 证据层级：区分"MS2 碎片匹配" / "仅母离子+RT" / "仅 MS1 质量+RT"
    if {'msms_confidence', 'msms_n_matched_frags'}.issubset(info_df.columns):
        conf = info_df['msms_confidence'].fillna('NoMS2').astype(str)
        nf = pd.to_numeric(info_df['msms_n_matched_frags'], errors='coerce').fillna(0)
        has_ms2 = conf.isin(['High', 'Medium', 'Low'])
        info_df['evidence_tier'] = np.where(
            has_ms2 & (nf >= 1), 'MS2_fragments',
            np.where(has_ms2, 'MS2_precursor_only', 'MS1_mass_RT'))

    info_df = info_df[[c for c in priority_cols if c in info_df.columns] +
                      [c for c in info_df.columns if c not in priority_cols]]

    info_df.to_csv(args.output_info, index=False, encoding='utf-8-sig')

    # ---------- 统计 ----------
    n_total = len(pivot_df)
    n_detected = (pivot_df[sample_cols] > 0).any(axis=1).sum()
    n_nonzero = (pivot_df[sample_cols] > 0).sum().sum()

    print(f"\n{'='*60}")
    print(f"✅ 保存完成:")
    print(f"  feature_table: {args.output_tab}")
    print(f"  feature_info:  {args.output_info}")
    print(f"  总化合物: {n_total}")
    print(f"  检测到: {n_detected} ({100*n_detected/n_total:.1f}%)")
    print(f"  未检测到: {n_total - n_detected} ({100*(n_total-n_detected)/n_total:.1f}%)")
    print(f"  样本数: {len(sample_cols)}")
    print(f"  非零值: {n_nonzero}")
    print(f"  feature_info 列数: {info_df.shape[1]}")

    # MS2 统计
    if 'msms_validated' in info_df.columns:
        n_msms = int((info_df['msms_validated'] == 1).sum())
        print(f"\n  MS2 验证: {n_msms}/{n_total} ({100*n_msms/n_total:.1f}%)")
    if 'msms_confidence' in info_df.columns:
        print(f"  MS2 置信度分布:")
        print(info_df['msms_confidence'].value_counts().to_string())
    if 'msi_level' in info_df.columns:
        print(f"  🔬 MSI confidence level 分布:")
        print(info_df['msi_level'].value_counts().to_string())
        n_l2 = int((info_df['msi_level'] == 'Level 2').sum())
        print(f"  Level 2 (putative, MS2 支持): {n_l2}/{len(info_df)}"
              f" ({100*n_l2/len(info_df):.1f}%)")
    if 'isomer_size' in info_df.columns:
        n_iso = int((info_df['isomer_size'] > 1).sum())
        print(f"  🧬 同分异构体歧义化合物: {n_iso}/{len(info_df)}")


if __name__ == '__main__':
    main()