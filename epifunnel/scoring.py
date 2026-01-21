from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import json

import pandas as pd

from .colabfold_io import find_rank1_model1_scores, load_scores_json, mean, split_plddt_by_chains

def score_peptide_scan(colabfold_out: str | Path, meta_csv: str | Path, out_csv: str | Path) -> pd.DataFrame:
    """Score a ColabFold scFv:peptide scan run.

    Expects:
      - meta_csv produced by epifunnel prep (contains chain_lengths per query_id)
      - colabfold_out directory produced by colabfold_batch
    """
    colabfold_out = Path(colabfold_out)
    meta = pd.read_csv(meta_csv)
    rows = []
    for _, r in meta.iterrows():
        qid = str(r["window_id"])
        chain_lengths = json.loads(r["chain_lengths_json"]) if "chain_lengths_json" in r else r.get("chain_lengths")
        if isinstance(chain_lengths, str):
            try:
                chain_lengths = json.loads(chain_lengths)
            except Exception:
                # last resort: parse like '[123, 15]'
                chain_lengths = [int(x) for x in chain_lengths.strip('[]').split(',') if x.strip()]
        chain_lengths = list(map(int, chain_lengths))
        scores_path = find_rank1_model1_scores(colabfold_out, qid)
        if not scores_path:
            rows.append({**r.to_dict(), "found": False})
            continue
        s = load_scores_json(scores_path)
        chains = split_plddt_by_chains(s.plddt, chain_lengths)
        peptide_plddt = chains[-1]
        rows.append({
            **r.to_dict(),
            "found": True,
            "scores_json": str(scores_path),
            "ptm": s.ptm,
            "iptm": s.iptm,
            "plddt_mean_all": mean(s.plddt),
            "plddt_mean_peptide": mean(peptide_plddt),
            "plddt_min_peptide": min(peptide_plddt) if peptide_plddt else None,
        })
    df = pd.DataFrame(rows)
    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)
    return df

def aggregate_per_residue_max(df_scores: pd.DataFrame, antigen_len: int) -> pd.DataFrame:
    """Compute per-residue max peptide pLDDT (PAbFold 'Simple Max' style).

    Requires columns:
      - start_1based, end_1based
      - plddt_mean_peptide OR per-residue pLDDT (not available in this minimal scorer)

    This is a placeholder implementation that uses per-peptide mean as a proxy.
    For a faithful PAbFold reproduction, you should parse per-residue pLDDT of the peptide
    and propagate those to the antigen coordinates.
    """
    max_score = [None] * antigen_len
    for _, r in df_scores.iterrows():
        if not r.get("found", False):
            continue
        s = int(r["start_1based"]) - 1
        e = int(r["end_1based"]) - 1
        val = float(r.get("plddt_mean_peptide", 0.0))
        for i in range(s, e+1):
            cur = max_score[i]
            max_score[i] = val if cur is None else max(cur, val)
    return pd.DataFrame({"pos_1based": list(range(1, antigen_len+1)), "proxy_max_plddt": max_score})
