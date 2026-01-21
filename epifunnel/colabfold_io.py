from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Tuple, Any, List
import json
import glob

@dataclass
class ColabFoldModelScore:
    query_id: str
    scores_json: Path
    plddt: List[float]
    ptm: Optional[float] = None
    iptm: Optional[float] = None

def _safe_float(x: Any) -> Optional[float]:
    try:
        return float(x)
    except Exception:
        return None

def load_scores_json(path: str | Path) -> ColabFoldModelScore:
    path = Path(path)
    data = json.loads(path.read_text())
    # ColabFold score JSON typically includes plddt and sometimes ptm/iptm
    plddt = data.get("plddt")
    if plddt is None:
        raise ValueError(f"No 'plddt' field in {path}")
    ptm = _safe_float(data.get("ptm"))
    iptm = _safe_float(data.get("iptm"))
    # infer query_id from filename: <id>_unrelaxed_rank_1_model_1_scores.json
    name = path.name
    query_id = name.split("_unrelaxed_rank_")[0]
    return ColabFoldModelScore(query_id=query_id, scores_json=path, plddt=list(map(float, plddt)), ptm=ptm, iptm=iptm)

def find_rank1_model1_scores(out_dir: str | Path, query_id: str) -> Optional[Path]:
    out_dir = Path(out_dir)
    # most common pattern
    patterns = [
        str(out_dir / f"{query_id}_unrelaxed_rank_1_model_1_scores.json"),
        str(out_dir / f"{query_id}*_unrelaxed_rank_1_model_1_scores.json"),
        str(out_dir / f"{query_id}*_scores.json"),
    ]
    for pat in patterns:
        hits = sorted(glob.glob(pat))
        if hits:
            return Path(hits[0])
    return None

def mean(xs: List[float]) -> float:
    return sum(xs) / max(1, len(xs))

def split_plddt_by_chains(plddt: List[float], chain_lengths: List[int]) -> List[List[float]]:
    if sum(chain_lengths) != len(plddt):
        raise ValueError(f"Length mismatch: sum(chain_lengths)={sum(chain_lengths)} vs len(plddt)={len(plddt)}")
    out: List[List[float]] = []
    i = 0
    for L in chain_lengths:
        out.append(plddt[i:i+L])
        i += L
    return out
