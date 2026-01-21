from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Sequence, Tuple

import re

AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYBXZJUO\-\.\*]+$", re.IGNORECASE)

def read_fasta(path: str | Path) -> Dict[str, str]:
    """Read a FASTA file into an id->sequence dict.

    Notes:
      - Concatenates multi-line sequences.
      - Strips spaces.
      - Keeps the first token after '>' as the record id.
    """
    path = Path(path)
    records: Dict[str, List[str]] = {}
    current_id: str | None = None
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            current_id = line[1:].strip().split()[0]
            if current_id in records:
                raise ValueError(f"Duplicate FASTA id: {current_id}")
            records[current_id] = []
        else:
            if current_id is None:
                raise ValueError("FASTA does not start with a header line (>)")
            records[current_id].append(line.replace(" ", ""))
    out = {k: "".join(v).upper() for k,v in records.items()}
    if not out:
        raise ValueError(f"No FASTA records found in {path}")
    return out

def write_fasta(records: Iterable[Tuple[str,str]], path: str | Path, line_width: int = 80) -> None:
    path = Path(path)
    lines: List[str] = []
    for rid, seq in records:
        rid = str(rid).strip().replace(" ", "_")
        seq = str(seq).strip().upper()
        lines.append(f">{rid}")
        for i in range(0, len(seq), line_width):
            lines.append(seq[i:i+line_width])
    path.write_text("\n".join(lines) + "\n")

def is_valid_aa_sequence(seq: str) -> bool:
    seq = seq.strip().upper()
    return bool(seq) and AA_RE.match(seq) is not None

def find_n_glyco_motifs(seq: str) -> List[Tuple[int,str]]:
    """Find N-linked glycosylation motifs N-X-[ST], where X != P.
    Returns list of (1-based position of N, motif_tripeptide).
    """
    seq = seq.upper()
    hits: List[Tuple[int,str]] = []
    for i in range(0, len(seq)-2):
        tri = seq[i:i+3]
        if tri[0] == 'N' and tri[1] != 'P' and tri[2] in ('S','T'):
            hits.append((i+1, tri))
    return hits

def sanitize_id(s: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", s.strip())
    return s[:200] if len(s) > 200 else s
