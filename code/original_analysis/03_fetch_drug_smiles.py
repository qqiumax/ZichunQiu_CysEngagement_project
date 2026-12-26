"""03_fetch_drug_smiles.py — 由药名取 SMILES（PubChem PUG-REST），为弹头归类准备结构。

要点：
  - 源表药名有脏值（`Diroximel Fumarete`、`Monomethyl  fumarate` 双空格、`α-Amyl cinnamaldehyde`
    非 ASCII、`TAS 120/Futibatinib` 斜杠别名、`11e` 被格式串成 `G12C K-Ras hydrochloride Canertinib`）
  - 因此先规范化，再用 OVERRIDES 兜住已知的坏名，最后回退到逐个查询
  - 输出：04-data/derived/drug_structures.csv（code, drug_name_raw, query_name, cid, smiles, source）

运行：python 05-analysis/03_fetch_drug_smiles.py
"""
import csv
import json
import os
import time
import urllib.parse
import urllib.request

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DER = os.path.join(ROOT, "04-data", "derived")
UA = {"User-Agent": "research-agent/1.0 (academic use)"}
PUBCHEM = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}"
           "/property/SMILES,ConnectivitySMILES/JSON")

# 源表里无法直接解析的名字 -> 正确药名
OVERRIDES = {
    "G12C K-Ras hydrochloride Canertinib": "Canertinib",   # 11e 被串行
    "Diroximel Fumarete": "Diroximel fumarate",
    "α-Amyl cinnamaldehyde": "alpha-Amylcinnamaldehyde",
    "TAS 120": "Futibatinib",
    "CO-1686": "Rociletinib",
    "AZD 9291": "Osimertinib",
    "PF-299804": "Dacomitinib",
    "AVL-292": "Spebrutinib",
}


def normalize(name):
    n = name.strip().replace("\u00a0", " ")
    n = " ".join(n.split())
    if n in OVERRIDES:
        return OVERRIDES[n]
    if "/" in n:                      # "TAS 120/Futibatinib" -> 取后者（正式名）
        parts = [p.strip() for p in n.split("/") if p.strip()]
        for p in parts:
            if p in OVERRIDES:
                return OVERRIDES[p]
        n = parts[-1]
    return n


def query(name):
    q = urllib.parse.quote(name)
    url = PUBCHEM.format(q=q)
    req = urllib.request.Request(url, headers=UA)
    try:
        with urllib.request.urlopen(req, timeout=40) as r:
            js = json.loads(r.read())
        props = js["PropertyTable"]["Properties"][0]
        smi = props.get("SMILES") or props.get("ConnectivitySMILES")
        return props.get("CID"), smi, "pubchem"
    except Exception:
        return None, None, "fail"


def main():
    cmap = pd.read_csv(os.path.join(DER, "tian2025_drug_code_map.csv"))
    rows = []
    for i, r in enumerate(cmap.itertuples(), 1):
        raw = r.drug_name
        q = normalize(raw)
        cid, smi, src = query(q)
        if not smi and q != raw:                      # 规范化名失败 -> 再试原名
            cid, smi, src = query(" ".join(raw.split()))
        rows.append({"code": r.code, "drug_name_raw": raw, "query_name": q,
                     "cid": cid, "smiles": smi, "source": src})
        if i % 10 == 0 or i == len(cmap):
            ok = sum(1 for x in rows if x["smiles"])
            print(f"[smiles] {i}/{len(cmap)} ok={ok}", flush=True)
        time.sleep(0.25)                              # 对 PubChem 客气一点

    out = os.path.join(DER, "drug_structures.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    ok = sum(1 for x in rows if x["smiles"])
    print(f"[smiles] done ok={ok}/{len(rows)} -> {os.path.relpath(out, ROOT)}")
    miss = [x["drug_name_raw"] for x in rows if not x["smiles"]]
    if miss:
        print("[smiles] 未解析:", miss)


if __name__ == "__main__":
    main()
