#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
给 targets_{mode}_filtered.csv 标注 MS2 验证信息

逻辑:
  - 从 targets_pos_msms_summary_final.csv 取阳离子化合物级 MS2 证据
  - 从 targets_neg_msms_summary_final.csv 取阴离子化合物级 MS2 证据
  - 任一模式 High/Medium → msms_validated = 1
  - 全部 NoMS2/Low/NotDetected → msms_validated = 0
  - 输出额外列:
      msms_validated        (0/1)
      msms_confidence       (High/Medium/Low/NoMS2/NotDetected)
      msms_evidence         (dual_mode/pos_only/neg_only/none)
      msms_pos_confidence   阳离子原始 confidence
      msms_neg_confidence   阴离子原始 confidence
      msms_n_matched_frags  匹配碎片数（取两者最大）
      msms_frag_coverage    覆盖率（取两者最大）
      msms_best_adduct      最佳匹配的 MS2 母离子加合物
"""

import argparse
import os
import numpy as np
import pandas as pd


RANK = {'High': 3, 'Medium': 2, 'Low': 1, 'NoMS2': 0}
# 非检测到（NotDetected）不参与综合判级，但如果两者都 NotDetected → NotDetected
CONF_FROM_RANK = {3: 'High', 2: 'Medium', 1: 'Low', 0: 'NoMS2', -1: 'NotDetected'}


def load_summary(path, ion_mode):
    """加载 *_msms_summary_final.csv，返回 compound → 证据字典。文件不存在（单极性数据集）时返回空。"""
    if not path or not os.path.exists(path):
        print(f"📊 {path} ({ion_mode}): 文件不存在，按无该极性证据处理")
        return {}
    df = pd.read_csv(path, encoding='utf-8-sig')
    df['compound'] = df['compound'].astype(str).str.strip()

    def first_or_default(df, col, default=np.nan):
        return df[col].iloc[0] if col in df.columns and len(df) > 0 else default

    result = {}
    for _, r in df.iterrows():
        result[r['compound']] = {
            'ion_mode': ion_mode,
            'confidence': str(r.get('confidence', 'NoMS2')),
            'n_matched_frags': int(r.get('n_matched_frags', 0) or 0),
            'frag_coverage': float(r.get('frag_coverage', 0.0) or 0.0),
            'best_precursor_adduct': str(r.get('best_precursor_adduct', '') or ''),
            'n_samples_high': int(r.get('n_samples_high', 0) or 0),
            'n_samples_tested': int(r.get('n_samples_tested', 0) or 0),
            'msi_level_compound': str(r.get('msi_level_compound', '') or ''),
        }
    print(f"📊 {path} ({ion_mode}): {len(result)} 个化合物")
    return result


def build_compound_annotation(pos_map, neg_map):
    """合并 pos/neg 的证据，生成每化合物的综合标注。"""
    all_compounds = set(pos_map.keys()) | set(neg_map.keys())
    annotations = {}

    for comp in all_compounds:
        p = pos_map.get(comp, {})
        n = neg_map.get(comp, {})

        p_conf = p.get('confidence', 'NotDetected')
        n_conf = n.get('confidence', 'NotDetected')

        # 综合置信度（取最高）
        r_p = RANK.get(p_conf, -1)
        r_n = RANK.get(n_conf, -1)
        overall_rank = max(r_p, r_n)
        overall_conf = CONF_FROM_RANK[overall_rank]

        # 证据类型
        if p_conf != 'NotDetected' and n_conf != 'NotDetected':
            evidence = 'dual_mode'
        elif p_conf != 'NotDetected':
            evidence = 'pos_only'
        elif n_conf != 'NotDetected':
            evidence = 'neg_only'
        else:
            evidence = 'none'

        # validated = 1 当任一模式 High 或 Medium
        validated = int(p_conf in ('High', 'Medium') or n_conf in ('High', 'Medium'))

        # 取匹配碎片数更多的一侧
        n_match_p = p.get('n_matched_frags', 0)
        n_match_n = n.get('n_matched_frags', 0)
        if n_match_p >= n_match_n:
            best_adduct = p.get('best_precursor_adduct', '')
            best_n_match = n_match_p
            best_cov = p.get('frag_coverage', 0.0)
        else:
            best_adduct = n.get('best_precursor_adduct', '')
            best_n_match = n_match_n
            best_cov = n.get('frag_coverage', 0.0)

        # MSI level：取两模式中最强证据（Level 2 最强）
        LVL = {'Level 2': 2, 'Level 3': 3, 'Level 4': 4}
        p_lvl = p.get('msi_level_compound', '')
        n_lvl = n.get('msi_level_compound', '')
        cand = [(LVL.get(x, 9), x) for x in (p_lvl, n_lvl) if x]
        if cand:
            cand.sort(key=lambda t: t[0])
            overall_lvl = cand[0][1]
        else:
            overall_lvl = ''

        annotations[comp] = {
            'msms_validated': validated,
            'msms_confidence': overall_conf,
            'msms_evidence': evidence,
            'msms_pos_confidence': p_conf,
            'msms_neg_confidence': n_conf,
            'msms_n_matched_frags': best_n_match,
            'msms_frag_coverage': round(best_cov, 4),
            'msms_best_adduct': best_adduct,
            'msi_level': overall_lvl,
            'msi_level_pos': p_lvl,
            'msi_level_neg': n_lvl,
        }

    return annotations


def annotate_targets(targets_path, annotations, output_path):
    """给 targets csv 加 8 列 MS2 标注。"""
    if not targets_path or not os.path.exists(targets_path):
        print(f"\n⚠️ targets 文件不存在，跳过: {targets_path}")
        return None
    df = pd.read_csv(targets_path, encoding='utf-8-sig')
    print(f"\n📄 {targets_path}: {len(df)} 行, {df['compound'].nunique()} 化合物")

    df['compound'] = df['compound'].astype(str).str.strip()

    # 默认值（未匹配的化合物）
    defaults = {
        'msms_validated': 0,
        'msms_confidence': 'NotDetected',
        'msms_evidence': 'none',
        'msms_pos_confidence': 'NotDetected',
        'msms_neg_confidence': 'NotDetected',
        'msms_n_matched_frags': 0,
        'msms_frag_coverage': 0.0,
        'msms_best_adduct': '',
        'msi_level': '',
        'msi_level_pos': '',
        'msi_level_neg': '',
    }

    for col, default in defaults.items():
        df[col] = default

    # 应用标注
    for comp, ann in annotations.items():
        mask = df['compound'] == comp
        if mask.any():
            for col, val in ann.items():
                df.loc[mask, col] = val

    # 统计
    n_validated = int((df['msms_validated'] == 1).sum())
    n_compounds_total = df['compound'].nunique()
    n_compounds_validated = df[df['msms_validated'] == 1]['compound'].nunique()
    print(f"   ✅ 已验证行: {n_validated}/{len(df)} ({100*n_validated/len(df):.1f}%)")
    print(f"   ✅ 已验证化合物: {n_compounds_validated}/{n_compounds_total} "
          f"({100*n_compounds_validated/max(n_compounds_total,1):.1f}%)")

    df.to_csv(output_path, index=False, encoding='utf-8-sig')
    print(f"   💾 保存: {output_path}")
    return df


def main():
    parser = argparse.ArgumentParser(description='给 targets CSV 标注 MS2 验证信息')
    parser.add_argument('--pos_targets', default='./targets_pos_filtered.csv',
                        help='阳离子 targets CSV')
    parser.add_argument('--neg_targets', default='./targets_neg_filtered.csv',
                        help='阴离子 targets CSV')
    parser.add_argument('--pos_summary', default='./targets_pos_msms_summary_final.csv',
                        help='阳离子化合物级 MS2 汇总')
    parser.add_argument('--neg_summary', default='./targets_neg_msms_summary_final.csv',
                        help='阴离子化合物级 MS2 汇总')
    parser.add_argument('--pos_output', default='./targets_pos_filtered_annotated.csv',
                        help='阳离子标注后输出')
    parser.add_argument('--neg_output', default='./targets_neg_filtered_annotated.csv',
                        help='阴离子标注后输出')
    args = parser.parse_args()

    print('=' * 60)
    print('1️⃣ 加载 MS2 化合物级汇总')
    print('=' * 60)
    pos_map = load_summary(args.pos_summary, 'pos')
    neg_map = load_summary(args.neg_summary, 'neg')

    print('\n' + '=' * 60)
    print('2️⃣ 合并 pos/neg 证据（取最高置信度）')
    print('=' * 60)
    annotations = build_compound_annotation(pos_map, neg_map)

    print(f'   总化合物: {len(annotations)}')
    conf_counts = {}
    for a in annotations.values():
        conf_counts[a['msms_confidence']] = conf_counts.get(a['msms_confidence'], 0) + 1
    print(f'   综合置信度分布: {conf_counts}')

    evidence_counts = {}
    for a in annotations.values():
        evidence_counts[a['msms_evidence']] = evidence_counts.get(a['msms_evidence'], 0) + 1
    print(f'   证据类型分布: {evidence_counts}')

    n_validated = sum(1 for a in annotations.values() if a['msms_validated'] == 1)
    print(f'   ✅ msms_validated=1 的化合物: {n_validated}')

    print('\n' + '=' * 60)
    print('3️⃣ 标注 targets CSV')
    print('=' * 60)
    annotate_targets(args.pos_targets, annotations, args.pos_output)
    annotate_targets(args.neg_targets, annotations, args.neg_output)

    print('\n✅ 完成！两个 annotated 文件可传给 postprocess_qc_rsc.py')


if __name__ == '__main__':
    main()