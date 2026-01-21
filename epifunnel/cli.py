from __future__ import annotations

import argparse
from pathlib import Path
import json
import subprocess
import sys
from typing import List, Tuple

import pandas as pd

from .utils import read_fasta, write_fasta, find_n_glyco_motifs, sanitize_id, is_valid_aa_sequence
from .peptides import sliding_windows, restrict_windows, build_scFv_peptide_fasta_entries
from .scoring import score_peptide_scan

def _cmd(*parts: str) -> str:
    return " ".join(parts)

def cmd_prep(args: argparse.Namespace) -> None:
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)

    antigen = read_fasta(args.antigen)
    if len(antigen) != 1:
        raise SystemExit("Antigen FASTA must contain exactly 1 record")
    antigen_id, antigen_seq = next(iter(antigen.items()))
    if not is_valid_aa_sequence(antigen_seq):
        raise SystemExit("Antigen sequence contains invalid characters")

    antibody = read_fasta(args.antibody)
    if len(antibody) != 1:
        raise SystemExit("Antibody/scFv FASTA must contain exactly 1 record")
    ab_id, scfv_seq = next(iter(antibody.items()))
    if not is_valid_aa_sequence(scfv_seq):
        raise SystemExit("Antibody/scFv sequence contains invalid characters")

    # optional allowed regions file: TSV with start end per line
    allowed_regions = None
    if args.allowed_regions:
        allowed_regions = []
        for line in Path(args.allowed_regions).read_text().splitlines():
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            s,e = line.split()[:2]
            allowed_regions.append((int(s), int(e)))

    windows = sliding_windows(antigen_seq, length=args.length, stride=args.stride)
    windows = restrict_windows(windows, allowed_regions)

    fasta_records, meta = build_scFv_peptide_fasta_entries(scfv_seq, windows, prefix=sanitize_id(args.prefix))

    # write outputs
    write_fasta([(antigen_id, antigen_seq)], out/"antigen.fasta")
    write_fasta([(ab_id, scfv_seq)], out/"antibody_scfv.fasta")
    write_fasta(fasta_records, out/"levelB_peptides.fasta")

    meta_df = pd.DataFrame(meta)
    meta_df["chain_lengths_json"] = meta_df["chain_lengths"].apply(json.dumps)
    meta_df.to_csv(out/"levelB_peptides_meta.csv", index=False)

    # annotations
    ngly = find_n_glyco_motifs(antigen_seq)
    ann = {
        "antigen_id": antigen_id,
        "antigen_len": len(antigen_seq),
        "antibody_id": ab_id,
        "scfv_len": len(scfv_seq),
        "ngly_motifs": [{"pos_1based": p, "motif": m} for p,m in ngly],
        "n_windows": len(meta),
        "window_length": args.length,
        "window_stride": args.stride,
        "allowed_regions": allowed_regions,
    }
    (out/"annotations.json").write_text(json.dumps(ann, indent=2), "utf-8")

    print(f"Prepared {len(meta)} peptide windows in {out}")
    print(f"Next: run ColabFold on {out/'levelB_peptides.fasta'}")

def cmd_run_colabfold(args: argparse.Namespace) -> None:
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)

    cmd = [
        args.colabfold_batch,
        str(Path(args.fasta).resolve()),
        str(out),
    ]
    # pass-through common options
    if args.model_type:
        cmd += ["--model-type", args.model_type]
    if args.msa_mode:
        cmd += ["--msa-mode", args.msa_mode]
    if args.num_models:
        cmd += ["--num-models", str(args.num_models)]
    if args.num_recycle:
        cmd += ["--num-recycle", str(args.num_recycle)]
    if args.random_seed is not None:
        cmd += ["--random-seed", str(args.random_seed)]
    if args.rank:
        cmd += ["--rank", args.rank]
    if args.cpu:
        cmd += ["--cpu"]
    if args.overwrite:
        cmd += ["--overwrite-existing-results"]
    print("Running:", " ".join(cmd))
    subprocess.run(cmd, check=True)

def cmd_score_colabfold(args: argparse.Namespace) -> None:
    df = score_peptide_scan(args.colabfold_out, args.meta_csv, args.out_csv)
    # rank by peptide pLDDT mean (simple)
    if "plddt_mean_peptide" in df.columns:
        df_ranked = df[df["found"]].sort_values("plddt_mean_peptide", ascending=False)
        df_ranked.to_csv(Path(args.out_csv).with_suffix(".ranked.csv"), index=False)
    print(f"Wrote scores to {args.out_csv}")

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="epifunnel", description="Funnel pipeline helpers for linear epitope mapping")
    sp = p.add_subparsers(dest="cmd", required=True)

    p_prep = sp.add_parser("prep", help="Generate scFv:peptide FASTA for ColabFold scanning")
    p_prep.add_argument("--antigen", required=True, help="Antigen FASTA (single record)")
    p_prep.add_argument("--antibody", required=True, help="Antibody scFv FASTA (single record)")
    p_prep.add_argument("--out", required=True, help="Output run directory")
    p_prep.add_argument("--length", type=int, default=15, help="Peptide window length (aa)")
    p_prep.add_argument("--stride", type=int, default=5, help="Sliding window stride (aa)")
    p_prep.add_argument("--prefix", default="pep", help="Prefix for peptide window ids")
    p_prep.add_argument("--allowed-regions", default=None, help="Optional TSV of allowed regions (start end, 1-based inclusive)")
    p_prep.set_defaults(func=cmd_prep)

    p_cf = sp.add_parser("run-colabfold", help="Run colabfold_batch on a FASTA file")
    p_cf.add_argument("--fasta", required=True, help="Input FASTA")
    p_cf.add_argument("--out", required=True, help="ColabFold output directory")
    p_cf.add_argument("--colabfold-batch", default="colabfold_batch", help="Path to colabfold_batch executable")
    p_cf.add_argument("--model-type", default="auto", help="ColabFold --model-type (auto/AlphaFold2-ptm/AlphaFold2-multimer-v2/...)")
    p_cf.add_argument("--msa-mode", default="single_sequence", help="ColabFold --msa-mode (single_sequence/mmseqs2_uniref_env/...)")
    p_cf.add_argument("--num-models", type=int, default=5)
    p_cf.add_argument("--num-recycle", type=int, default=3)
    p_cf.add_argument("--random-seed", type=int, default=None)
    p_cf.add_argument("--rank", default="auto")
    p_cf.add_argument("--cpu", action="store_true")
    p_cf.add_argument("--overwrite", action="store_true")
    p_cf.set_defaults(func=cmd_run_colabfold)

    p_sc = sp.add_parser("score-colabfold", help="Parse ColabFold outputs and compute window-level scores")
    p_sc.add_argument("--colabfold-out", required=True, help="ColabFold output directory")
    p_sc.add_argument("--meta-csv", required=True, help="Meta CSV produced by epifunnel prep")
    p_sc.add_argument("--out-csv", required=True, help="Output CSV path")
    p_sc.set_defaults(func=cmd_score_colabfold)

    return p

def main(argv: List[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    args.func(args)

if __name__ == "__main__":
    main()
