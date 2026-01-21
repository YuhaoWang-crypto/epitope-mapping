from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, List, Optional, Sequence, Tuple

@dataclass(frozen=True)
class PeptideWindow:
    window_id: str
    start_1based: int
    end_1based: int
    peptide: str

def sliding_windows(seq: str, length: int, stride: int) -> List[Tuple[int,int,str]]:
    """Return list of (start_1based, end_1based, peptide)."""
    seq = seq.upper()
    if length <= 0 or stride <= 0:
        raise ValueError("length and stride must be positive")
    if len(seq) < length:
        return []
    out: List[Tuple[int,int,str]] = []
    for start0 in range(0, len(seq) - length + 1, stride):
        pep = seq[start0:start0+length]
        out.append((start0+1, start0+length, pep))
    return out

def restrict_windows(windows: List[Tuple[int,int,str]], allowed_regions: Optional[Sequence[Tuple[int,int]]] = None) -> List[Tuple[int,int,str]]:
    """Keep windows that overlap with any allowed region (1-based inclusive)."""
    if not allowed_regions:
        return windows
    kept: List[Tuple[int,int,str]] = []
    for s,e,pep in windows:
        for rs,re in allowed_regions:
            if not (e < rs or s > re):
                kept.append((s,e,pep))
                break
    return kept

def build_scFv_peptide_fasta_entries(
    scfv_seq: str,
    windows: List[Tuple[int,int,str]],
    prefix: str = "pep",
) -> Tuple[List[Tuple[str,str]], List[dict]]:
    """Create FASTA entries for ColabFold multimer: 'scFv:PEPTIDE'.

    Returns:
      - fasta_records: list of (id, sequence)
      - meta: list of dicts with window_id, start/end, peptide_len, chain_lengths
    """
    scfv_seq = scfv_seq.strip().upper()
    fasta_records: List[Tuple[str,str]] = []
    meta: List[dict] = []
    scfv_len = len(scfv_seq)
    for i,(s,e,pep) in enumerate(windows, start=1):
        wid = f"{prefix}_{i:05d}_{s}_{e}"
        fasta_records.append((wid, f"{scfv_seq}:{pep}"))
        meta.append({
            "window_id": wid,
            "start_1based": s,
            "end_1based": e,
            "peptide": pep,
            "peptide_len": len(pep),
            "chain_lengths": [scfv_len, len(pep)],
        })
    return fasta_records, meta
