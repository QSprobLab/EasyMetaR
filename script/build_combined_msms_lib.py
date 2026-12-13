# -*- coding: utf-8 -*-
"""
Build the combined positive-mode MS2 reference library:
  fiora predicted spectra (db/fiora_msms_db_pos.csv)
+ KEGG for MetEx predicted spectra ([M+H]+, extracted into db/ms1_polar_db_RT_final.csv)

Output: db/msms_lib_combined_pos.csv  (columns expected by validate_by_msms.py)
"""
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DB = os.path.join(ROOT, 'db', 'ms1_polar_db_RT_final.csv')
OUT = os.path.join(ROOT, 'db', 'msms_lib_combined_pos.csv')
FIORA = os.path.join(ROOT, 'db', 'fiora_msms_db_pos.csv')


def read_any(path):
    for enc in ('utf-8-sig', 'utf-8', 'gbk', 'gb18030', 'latin1'):
        try:
            return pd.read_csv(path, encoding=enc)
        except UnicodeDecodeError:
            continue
    raise ValueError(path)


def main():
    fiora = read_any(FIORA)
    fiora['lib_source'] = 'fiora_predicted'
    print('fiora pos:', fiora.shape, list(fiora.columns))

    db = pd.read_csv(DB, encoding='utf-8-sig')
    k = db[db['frag_count_pos'].fillna(0) > 0].copy()
    kegg = pd.DataFrame({
        'compound': k['compound_name'],
        'InChIKey': k['inchikey'],
        'adduct': '[M+H]+',
        'precursor_mz': k['kegg_mz_pos'].fillna(k['MonoisotopicMass'] + 1.007276),
        'Fragments': k['Fragments'],
        'frag_count': k['frag_count_pos'],
        'tr': float('nan'),
        'is_predicted': 1,
        'instrument': 'KEGG_MetEx_predicted',
        'confidence_level': k.get('kegg_confidence', 3),
        'lib_source': 'KEGG_MetEx_predicted',
    })
    print('kegg pos:', kegg.shape)

    common = [c for c in fiora.columns if c in kegg.columns]
    out = pd.concat([fiora[common], kegg[common]], ignore_index=True)
    out = out[out['Fragments'].fillna('').astype(str).str.strip().ne('')]
    out.to_csv(OUT, index=False, encoding='utf-8-sig')
    print(f'✅ {OUT}: {len(out)} 行 ({out["lib_source"].value_counts().to_dict()})')
    print('   unique compounds:', out['compound'].nunique())


if __name__ == '__main__':
    main()
