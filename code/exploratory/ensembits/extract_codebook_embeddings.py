# -*- coding: utf-8 -*-
"""Export frozen ENSEMBITS codebook vectors for similarity analyses.

These are tokenizer latent centroids, not supervised engagement embeddings.
No labels are used and the checkpoint is not modified.
"""
import json, sys, warnings
from pathlib import Path
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import torch
HERE=Path(__file__).resolve().parent
CODE=Path(r"D:\workspace\research\.dsh-verify\Ensembits_release")
MODEL=CODE/"ckpt"/"bioemu_cath_misato_lam10"
sys.path.insert(0,str(CODE))
from ensembits.featurize import load_model
device="cuda:0" if torch.cuda.is_available() else "cpu"
ens=load_model(str(MODEL),device=device)

rows=[]; meta={}
for level,vq in enumerate(ens.model.vq_levels):
    w=vq._effective_codebook().detach().cpu().numpy().astype(np.float32)
    np.save(HERE/f"codebook_L{level}_vectors.npy",w)
    norms=np.linalg.norm(w,axis=1)
    meta[f"L{level}"]={"shape":list(w.shape),"norms_min":float(norms.min()),"norms_median":float(np.median(norms)),"norms_max":float(norms.max()),"exact_zero_rows":int((norms==0).sum())}
print(json.dumps(meta,indent=2))
(HERE/"codebook_embedding_provenance.json").write_text(json.dumps({"checkpoint":"bioemu_cath_misato_lam10","levels":meta,"interpretation":"Latent codebook centroids. Euclidean or cosine similarity is a tokenizer-space diagnostic, not a validated chemical distance."},indent=2),encoding="utf-8")
