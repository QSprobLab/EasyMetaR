# -*- coding: utf-8 -*-
"""
Extract exact mass + predicted MS/MS fragments from db/KEGG for MetEx.xlsx
and complete db/ms1_polar_db_RT_final.csv (R1-M8 follow-up).

The workbook has two sheets:
  RP-POS-30min            : per-compound predicted MS/MS (Instrument='Predicted',
                            ionMode=P, Adduct=[M+H]+), with ExactMass / Formula / m/z / tr / MSMS
  All chromatography systems : predicted RT in 8 LC systems (RP-POS-30min, RP-NEG-25min, ...)

Outputs (in place, backup kept in db/backup/):
  db/ms1_polar_db_RT_final.csv                      + Fragments / Fragments_neg /
                                                      frag_count_pos / frag_count_neg / frag_source / kegg_mz_pos / kegg_rt_pos
  db/kegg_msms_mapped.csv                           per-inchikey selected spectrum (audit trail)
"""
import os
import re
import shutil
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DB = os.path.join(ROOT, 'db', 'ms1_polar_db_RT_final.csv')
XLSX = os.path.join(ROOT, 'db', 'KEGG for MetEx.xlsx')
BAK = os.path.join(ROOT, 'db', 'backup', 'ms1_polar_db_RT_final.pre_kegg.csv')


def parse_msms(s):
    if pd.isna(s):
        return []
    out = []
    for tok in str(s).split(';'):
        tok = tok.strip()
        if not tok:
            continue
        parts = re.split(r'\s+', tok)
        try:
            mz = float(parts[0])
            inten = float(parts[1]) if len(parts) > 1 else 0.0
        except (ValueError, IndexError):
            continue
        if 20 < mz < 2000:
            out.append((mz, inten))
    out.sort(key=lambda x: x[1], reverse=True)
    return out


def main():
    os.makedirs(os.path.dirname(BAK), exist_ok=True)
    db = pd.read_csv(DB, encoding='utf-8-sig')
    if not os.path.exists(BAK):
        shutil.copyfile(DB, BAK)
        print('💾 backup ->', BAK)

    x = pd.read_excel(XLSX, sheet_name='RP-POS-30min', engine='openpyxl')
    x['InChIKey'] = x['InChIKey'].astype(str).str.strip()
    x['_frags'] = x['MSMS'].apply(parse_msms)
    x['_n'] = x['_frags'].apply(len)
    x = x[x['_n'] > 0].copy()
    # one spectrum per InChIKey: the richest one
    x = x.sort_values('_n', ascending=False).drop_duplicates('InChIKey')
    print(f'📊 KEGG 预测谱: {len(x)} 个 InChIKey 有 MSMS')

    x['Fragments_kegg'] = x['_frags'].apply(lambda v: ';'.join(f'{mz:.4f}' for mz, _ in v))
    x['frag_count_kegg'] = x['_n']

    keep = ['InChIKey', 'Name', 'Formula', 'ExactMass', 'm/z', 'tr', 'CE',
            'confidence_level', 'Fragments_kegg', 'frag_count_kegg']
    xk = x[keep].rename(columns={'InChIKey': 'inchikey'})

    db = db.merge(xk, on='inchikey', how='left')

    # ---- exact mass: fill gaps, never overwrite a measured/curated value ----
    n_mass_fix = 0
    if 'ExactMass' in db.columns:
        need = db['MonoisotopicMass'].isna() & db['ExactMass'].notna()
        n_mass_fix = int(need.sum())
        db.loc[need, 'MonoisotopicMass'] = db.loc[need, 'ExactMass']
        # sanity check: flag >0.01 Da disagreement
        dm = (db['MonoisotopicMass'] - db['ExactMass']).abs()
        bad = db[dm > 0.01]
        if len(bad):
            print(f'⚠️ {len(bad)} 条 DB 精确质量与 KEGG 差 >0.01 Da，保留 DB 原值（请人工核对）')
            print(bad[['compound_name', 'MonoisotopicMass', 'ExactMass']].head(30).to_string())

    # ---- fragments: pos only in this workbook ([M+H]+ predicted) ----
    db['Fragments'] = db['Fragments_kegg'].where(db['Fragments_kegg'].notna(), '')
    db['Fragments_neg'] = ''
    db['frag_count_pos'] = db['frag_count_kegg'].fillna(0).astype(int)
    db['frag_count_neg'] = 0
    db['frag_source'] = np.where(db['Fragments'].astype(str).str.len() > 0,
                                 'KEGG_MetEx_predicted[M+H]+', '')
    db['kegg_mz_pos'] = db['m/z']
    db['kegg_rt_pos'] = db['tr']
    db['kegg_confidence'] = db['confidence_level']

    drop_cols = ['Fragments_kegg', 'frag_count_kegg', 'ExactMass', 'm/z', 'tr',
                 'CE', 'confidence_level', 'Name', 'Formula']
    db = db.drop(columns=[c for c in drop_cols if c in db.columns])

    db.to_csv(DB, index=False, encoding='utf-8-sig')
    xk.to_csv(os.path.join(ROOT, 'db', 'kegg_msms_mapped.csv'), index=False, encoding='utf-8-sig')

    n_with = int((db['frag_count_pos'] > 0).sum())
    print(f'✅ DB 已补全: {len(db)} 行; 精确质量补 {n_mass_fix} 条')
    print(f'   正离子预测碎片: {n_with}/{len(db)} 行 (中位数 {int(db["frag_count_pos"].median())} 个碎片)')
    print(f'   未覆盖(无 KEGG MSMS): {len(db) - n_with} 行')
    print(f'   负离子: 该工作簿无预测谱 → Fragments_neg 留空（fiora 负谱仍单独使用）')


if __name__ == '__main__':
    main()
