"""02_compute_cys_features.py — 从 AlphaFold 模型计算半胱氨酸位点的结构/微环境特征。

两段式，避免重复计算：
  段 A（快，纯 freesasa + 几何）：sasa、相对 SASA、pLDDT、埋深、局部密度、相对位置
  段 B（慢，PROPKA3 子进程）：pKa；每个蛋白的结果缓存到 derived/pka_cache.jsonl，
        重启只补没算过的蛋白

输出：04-data/derived/cys_structural_features.csv
运行：python 05-analysis/02_compute_cys_features.py [--workers 12] [--skip-pka]

修正记录（2026-11-21）：
  - freesasa 的 residueAreas() 键是 str(resseq)，且 ResidueArea 无 .total，需 apolar+polar
  - propka3 的 pKa 汇总行必须含 '%'，格式 `CYS 63 A 10.47 50 % ...`
"""
import argparse
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

import freesasa
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
AFDIR = os.path.join(ROOT, "04-data", "raw", "alphafold")
DER = os.path.join(ROOT, "04-data", "derived")
CACHE = os.path.join(DER, "pka_cache.jsonl")
MAX_ASA_CYS = 140.0

freesasa.setVerbosity(freesasa.silent)
_parser = PDBParser(QUIET=True)

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

PKA_RE = re.compile(r"\s*CYS\s+(\d+)\s+(\w)?\s*(-?\d+\.\d+)")


def find_propka():
    for name in ("propka3", "propka"):
        p = shutil.which(name)
        if p:
            return p
    try:
        import propka  # noqa: F401
        return f"{sys.executable} -m propka"
    except Exception:
        return None


PROPKA = find_propka()


def _cys_list(pdb_path):
    acc = os.path.splitext(os.path.basename(pdb_path))[0]
    model = _parser.get_structure(acc, pdb_path)[0]
    cas = [(ch.id, res.id[1], res) for ch in model for res in ch if "CA" in res]
    cys = [(ch, rn, res) for ch, rn, res in cas if res.get_resname() == "CYS"]
    return acc, cas, cys


def geometry(pdb_path):
    """段 A：不需要 propka 的全部特征。"""
    acc, cas, cys = _cys_list(pdb_path)
    coords = np.array([res["CA"].coord for _, _, res in cas])
    centroid = coords.mean(axis=0)
    try:
        st = freesasa.Structure(pdb_path)
        areas = freesasa.calc(st).residueAreas()
    except Exception:
        areas = {}
    rows = []
    for ch, rn, res in cys:
        ca = res["CA"].coord
        d = np.linalg.norm(coords - ca, axis=1)
        a = areas.get(ch, {}).get(str(rn))
        sasa = (a.apolar + a.polar) if a is not None else np.nan
        rows.append({
            "uniprot": acc, "resnum": int(rn), "chain": ch, "n_res": len(cas),
            "sasa_abs": round(float(sasa), 2) if np.isfinite(sasa) else np.nan,
            "sasa_rel": round(float(sasa) / MAX_ASA_CYS, 4) if np.isfinite(sasa) else np.nan,
            "plddt": round(float(res["CA"].get_bfactor()), 1),
            "depth": round(float(np.linalg.norm(ca - centroid)), 2),
            "n_neighbors": int(((d > 0) & (d <= 8.0)).sum()),
            "rel_pos": round(int(rn) / max(1, len(cas)), 4),
        })
    return rows


def propka_pka(pdb_path):
    """段 B：返回 (acc, {resnum: pKa})。"""
    acc = os.path.splitext(os.path.basename(pdb_path))[0]
    if not PROPKA:
        return acc, {}
    tmp = tempfile.mkdtemp(prefix="pka_")
    try:
        dst = os.path.join(tmp, "x.pdb")
        shutil.copyfile(pdb_path, dst)
        cmd = PROPKA.split() + ["x.pdb"] if " " in PROPKA else [PROPKA, "x.pdb"]
        subprocess.run(cmd, capture_output=True, text=True, timeout=900, cwd=tmp)
        pk = os.path.join(tmp, "x.pka")
        out = {}
        if os.path.exists(pk):
            with open(pk) as f:
                for line in f:
                    if "%" not in line:
                        continue
                    m = PKA_RE.match(line)
                    if m:
                        try:
                            out[int(m.group(1))] = float(m.group(3))
                        except ValueError:
                            continue
        return acc, out
    except Exception:
        return acc, {}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def load_cache():
    done = {}
    if os.path.exists(CACHE):
        with open(CACHE) as f:
            for line in f:
                try:
                    o = json.loads(line)
                    done[o["uniprot"]] = {int(k): v for k, v in o["pka"].items()}
                except Exception:
                    continue
    return done


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--skip-pka", action="store_true")
    a = ap.parse_args()
    files = sorted(glob.glob(os.path.join(AFDIR, "*.pdb")))
    print(f"[A/geometry] {len(files)} structures, workers={a.workers}", flush=True)

    rows = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for i, r in enumerate(ex.map(geometry, files, chunksize=2), 1):
            rows.extend(r)
            if i % 200 == 0:
                print(f"[A] {i}/{len(files)}", flush=True)
    df = pd.DataFrame(rows).drop_duplicates(subset=["uniprot", "resnum", "chain"])
    print(f"[A] {len(df):,} Cys sites, sasa cover={df['sasa_abs'].notna().mean()*100:.1f}%", flush=True)

    if a.skip_pka:
        df["pka"] = np.nan
        df["pka_missing"] = 1
    else:
        cache = load_cache()
        todo = [f for f in files if os.path.splitext(os.path.basename(f))[0] not in cache]
        print(f"[B/pKa] cached={len(cache)} todo={len(todo)} propka={PROPKA}", flush=True)
        if todo:
            with open(CACHE, "a") as cf, ProcessPoolExecutor(max_workers=a.workers) as ex:
                for i, (acc, got) in enumerate(ex.map(propka_pka, todo, chunksize=2), 1):
                    cache[acc] = got
                    cf.write(json.dumps({"uniprot": acc,
                                         "pka": {str(k): v for k, v in got.items()}}) + "\n")
                    cf.flush()
                    if i % 100 == 0:
                        print(f"[B] {i}/{len(todo)}", flush=True)
        pka_map = {}
        for acc, got in cache.items():
            for rn, v in got.items():
                pka_map[(acc, rn)] = v
        df["pka"] = [pka_map.get((u, r), np.nan)
                     for u, r in zip(df["uniprot"], df["resnum"])]
        df["pka_missing"] = df["pka"].isna().astype(int)

    out = os.path.join(DER, "cys_structural_features.csv")
    df.to_csv(out, index=False)
    print(f"[done] {len(df):,} sites, {df['uniprot'].nunique():,} proteins -> {os.path.relpath(out, ROOT)}")
    print(f"[done] sasa={df['sasa_abs'].notna().mean()*100:.1f}%  "
          f"pka={df['pka'].notna().mean()*100:.1f}%")


if __name__ == "__main__":
    main()
