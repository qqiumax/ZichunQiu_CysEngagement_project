"""01_fetch_structures.py — 下载 L3 分析所需蛋白的 AlphaFold 模型。

只下 L3（≥2 位点、≥1 engaged）涉及的蛋白，按覆盖排序，默认取前 N（1500 覆盖 92% 的格）。
URL 规则：AF-{acc}-F1-model_v6.pdb（2026 当前版本）；404 时回退到 AlphaFold API 取 pdbUrl。

输出：04-data/raw/alphafold/{acc}.pdb  + _download_log.tsv
运行：python 05-analysis/01_fetch_structures.py [--top N] [--workers 8]
"""
import argparse
import csv
import os
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
OUT = os.path.join(ROOT, "04-data", "raw", "alphafold")
os.makedirs(OUT, exist_ok=True)

BASE = "https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb"
API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
UA = {"User-Agent": "research-agent/1.0"}


def _get(url, timeout=60):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def fetch(acc):
    dst = os.path.join(OUT, f"{acc}.pdb")
    if os.path.exists(dst) and os.path.getsize(dst) > 1000:
        return acc, "cached", os.path.getsize(dst)
    try:
        data = _get(BASE.format(acc=acc))
        src = "v6"
    except urllib.error.HTTPError:
        # 回退：问 API 要当前 pdbUrl
        try:
            import json
            meta = json.loads(_get(API.format(acc=acc)))
            if not meta:
                return acc, "not_in_afdb", 0
            data = _get(meta[0]["pdbUrl"])
            src = "api"
        except Exception as e:
            return acc, f"fail:{type(e).__name__}", 0
    except Exception as e:
        return acc, f"fail:{type(e).__name__}", 0
    with open(dst, "wb") as f:
        f.write(data)
    return acc, src, len(data)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=1500)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()

    need = pd.read_csv(os.path.join(DER, "proteins_for_struct.csv"))
    need.columns = ["uniprot", "n_cells"]
    need = need.sort_values("n_cells", ascending=False).head(a.top)
    accs = need["uniprot"].dropna().astype(str).tolist()
    print(f"[fetch] {len(accs)} proteins, workers={a.workers}", flush=True)

    t0 = time.time()
    done = 0
    log = []
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(fetch, acc): acc for acc in accs}
        for fut in as_completed(futs):
            acc, status, size = fut.result()
            log.append((acc, status, size))
            done += 1
            if done % 100 == 0 or done == len(accs):
                ok = sum(1 for _, s, _ in log if s in ("v6", "api", "cached"))
                print(f"[fetch] {done}/{len(accs)}  ok={ok}  "
                      f"elapsed={time.time()-t0:.0f}s", flush=True)

    with open(os.path.join(OUT, "_download_log.tsv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["uniprot", "status", "bytes"])
        w.writerows(log)
    ok = sum(1 for _, s, _ in log if s in ("v6", "api", "cached"))
    print(f"[done] ok={ok}/{len(accs)}  -> {os.path.relpath(OUT, ROOT)}", flush=True)


if __name__ == "__main__":
    main()
