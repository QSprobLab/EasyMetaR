#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""血清 QC 的 DDA MS2 → 化合物 RT 锚点

背景：小鼠血清生物学样本只有 MS1（无 MS2），QC 样本有 MS2 但 MS1 谱极稀疏
（每张 MS1 仅 ~21 个峰），无法像 PP 数据集那样用 QC 色谱峰学习 RT 参考。
因此改用 QC 的 MS2 谱：母离子精确质量匹配数据库候选 + 碎片匹配库，
得到"化合物 → 血清体系保留时间"锚点，写回数据库 RT 列后做 RT 约束匹配。

用法：
  python script/serum_rt_anchors.py --qc_dir D:/test/pxz/paper/serum/pos/QC \
      --db db/ms1_polar_db_RT_final.csv --lib db/msms_lib_combined_pos.csv \
      --out db/serum_rt_anchors.csv
"""
import os
import re
import sys
import argparse
import importlib.util

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PP_ROOT = os.path.dirname(HERE)
SCRIPT_DIR = os.path.join(PP_ROOT, "script")


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


EX = _load("extract_targets", os.path.join(SCRIPT_DIR, "extract_targets_pra_allmsms.py"))
VAL = _load("validate_by_msms", os.path.join(SCRIPT_DIR, "validate_by_msms.py"))


def parse_spectrum_meta(filepath):
    """正则解析 mzML：spectrum index → (ms_level, rt_sec, precursor_mz)。

    Agilent→mzXML→mzML 的数据 pymzml 读不出 precursor（precursors 只返回谱 ID），
    但 XML 里有 MS:1000744 selected ion m/z，故直接对文本做块解析。
    """
    text = open(filepath, "r", encoding="utf-8", errors="ignore").read()
    meta = {}
    for m in re.finditer(r'<spectrum\s+index="(\d+)"(.*?)</spectrum>', text, re.S):
        idx = int(m.group(1))
        blk = m.group(2)

        def _val(acc):
            mm = re.search(r'accession="' + re.escape(acc) + r'"[^>]*value="([^"]+)"', blk)
            return float(mm.group(1)) if mm else None

        meta[idx] = (_val("MS:1000511"), _val("MS:1000016"), _val("MS:1000744"))
    return meta


def read_ms2_spectra(filepath):
    """读取 mzML 中的 MS2 谱：(rt_min, precursor_mz, mz_arr, int_arr)。"""
    import re as _re
    import pymzml
    meta = parse_spectrum_meta(filepath)
    out = []
    run = pymzml.run.Reader(filepath)
    for i, sp in enumerate(run):
        try:
            if str(sp.ms_level) != "2":
                continue
        except Exception:
            continue
        info = meta.get(i) or meta.get(getattr(sp, "index", None))
        if info is None:
            continue
        _lvl, rt_sec, prec = info
        if prec is None or rt_sec is None:
            continue
        try:
            peaks = sp.peaks("centroided")
        except Exception:
            try:
                peaks = sp.centroidedPeaks
            except Exception:
                continue
        if peaks is None or len(peaks) == 0:
            continue
        out.append((rt_sec / 60.0, prec,
                    np.asarray(peaks[:, 0], float), np.asarray(peaks[:, 1], float)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qc_dir", default=None,
                    help="QC 的 mzML 目录（与 --mgf_dir 二选一）")
    ap.add_argument("--mgf_dir", default=None,
                    help="QC 的 MGF 目录（ProteoWizard 导出，优先于 mzML；空文件自动跳过）")
    ap.add_argument("--db", required=True)
    ap.add_argument("--lib", default=os.path.join(PP_ROOT, "db", "msms_lib_combined_pos.csv"))
    ap.add_argument("--out", default=os.path.join(PP_ROOT, "db", "serum_rt_anchors.csv"))
    ap.add_argument("--precursor_ppm", type=float, default=15.0)
    ap.add_argument("--frag_tol_ppm", type=float, default=20.0)
    ap.add_argument("--min_frags", type=int, default=2)
    ap.add_argument("--min_cov", type=float, default=0.5)
    ap.add_argument("--min_peaks", type=int, default=3)
    args = ap.parse_args()

    db = pd.read_csv(args.db, encoding="utf-8-sig")
    db = db.dropna(subset=["MonoisotopicMass"])
    adducts = EX.ADDUCTS_POS if hasattr(EX, "ADDUCTS_POS") else ["[M+H]+"]

    # 候选表：每化合物 × 加合物 的理论母离子 m/z
    cand = []
    for _, r in db.iterrows():
        for ad in adducts:
            try:
                mz = VAL.neutral_to_mz(float(r["MonoisotopicMass"]), ad)
            except Exception:
                continue
            if mz is None or not np.isfinite(mz):
                continue
            cand.append((str(r["compound_name"]), ad, float(mz)))
    cand = pd.DataFrame(cand, columns=["compound", "adduct", "prec_mz"])
    print(f"候选: {len(cand)} 条（{db['compound_name'].nunique()} 化合物 × {len(adducts)} 加合物）")

    lib_df = VAL.load_db_fragments(args.lib, mode="pos")
    # load_db_fragments 返回 DataFrame（列 compound/frag_list/...），转成 {化合物: 碎片列表}
    lib = {}
    for _, lr in lib_df.iterrows():
        key = str(lr["compound"]).strip()
        frags = list(lr["frag_list"]) if lr["frag_list"] is not None else []
        if not frags:
            continue
        if key not in lib or len(frags) > len(lib[key]):
            lib[key] = frags
    print(f"碎片库: {len(lib)} 化合物（平均 {np.mean([len(v) for v in lib.values()]):.1f} 个碎片）")

    recs = []
    if args.mgf_dir:
        files = [os.path.join(args.mgf_dir, f) for f in sorted(os.listdir(args.mgf_dir))
                 if f.lower().endswith(".mgf")]
        reader = None
    else:
        files = [os.path.join(args.qc_dir, f) for f in sorted(os.listdir(args.qc_dir))
                 if f.lower().endswith((".mzml", ".mzxml"))]
        reader = read_ms2_spectra
    for fp in files:
        size = os.path.getsize(fp)
        print(f"读取 {os.path.basename(fp)} ({size/1e6:.1f} MB) ...")
        if size == 0:
            print("  ⚠️ 空文件（0 字节），跳过")
            continue
        if reader is None:
            specs = [(rt, prec, mzs, ints)
                     for rt, prec, mzs, ints, _ce in VAL._iter_ms2_mgf(fp, "pos")]
        else:
            specs = reader(fp)
        print(f"  MS2 谱: {len(specs)}")
        for rt, prec, mzs, ints in specs:
            if len(mzs) < args.min_peaks:
                continue
            ppm = np.abs((cand["prec_mz"].values - prec) / prec * 1e6)
            hit = np.where(ppm <= args.precursor_ppm)[0]
            for idx in hit:
                comp = cand.at[idx, "compound"]
                ad = cand.at[idx, "adduct"]
                frags = lib.get(comp)
                if not frags:
                    continue
                matched, _idx, cov = VAL.match_fragments(frags, mzs, ints, frag_tol_ppm=args.frag_tol_ppm)
                n = len(matched)
                if n >= args.min_frags and cov >= args.min_cov:
                    recs.append(dict(compound=comp, adduct=ad, rt=rt,
                                     ppm=float(prec - cand.at[idx, "prec_mz"]) / cand.at[idx, "prec_mz"] * 1e6,
                                     n_frag=n, coverage=cov,
                                     file=os.path.splitext(os.path.basename(fp))[0]))
    if not recs:
        print("⚠️ 没有任何 MS2 锚点")
        return
    df = pd.DataFrame(recs)
    print(f"\n命中 MS2 谱-候选对: {len(df)}；唯一化合物: {df['compound'].nunique()}")
    print(f"母离子 ppm 偏差: 中位数={df['ppm'].median():+.2f}, 中位绝对={df['ppm'].abs().median():.2f}, "
          f"p5={df['ppm'].quantile(.05):+.2f}, p95={df['ppm'].quantile(.95):+.2f}")

    # 每化合物：取支持数最多的加合物，RT 取中位数
    agg_rows = []
    for comp, g in df.groupby("compound"):
        best_ad = g["adduct"].value_counts().idxmax()
        gg = g[g["adduct"] == best_ad]
        agg_rows.append(dict(
            compound=comp, adduct=best_ad,
            rt_anchor=float(np.median(gg["rt"])),
            n_support=len(gg),
            coverage=float(gg["coverage"].mean()),
            rt_spread=float(gg["rt"].max() - gg["rt"].min()) if len(gg) > 1 else 0.0,
            ppm_median=float(gg["ppm"].median()),
            n_files=gg["file"].nunique(),
            files=";".join(sorted(gg["file"].unique())[:3]),
        ))
    out = pd.DataFrame(agg_rows).sort_values("rt_anchor")
    out = out[out["rt_spread"] <= 1.0].reset_index(drop=True)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    out.to_csv(args.out, index=False, encoding="utf-8-sig")
    print(f"💾 锚点: {args.out}  ({len(out)} 化合物, RT {out['rt_anchor'].min():.2f}-{out['rt_anchor'].max():.2f} min)")
    print(f"   支持数分布: " + ", ".join(f"{k}:{v}" for k, v in out["n_support"].value_counts().sort_index().items()))
    print(f"   加合物分布: " + ", ".join(f"{k}:{v}" for k, v in out["adduct"].value_counts().items()))


if __name__ == "__main__":
    main()
