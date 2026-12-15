#!/usr/bin/env python
"""PPLM PPI batch scorer: score many (seqA, seqB) pairs with one model load.

The per-pair scoring is identical to ``run_pplm-ppi.py``: a PPLM 650M forward
pass on the concatenated A+B sequence, then the 8 MLP heads (4 mean-feature +
4 max-feature, each averaged over A/B orderings), averaged into a single
interaction score.

Usage (inside the PPLM conda env):

    python ppi_batch.py score pairs.json outdir [--n_gpus N] [--gpu_ids 0,1]
                                [--dry_run]
    python ppi_batch.py worker shard.json outdir --gpu_id G   (internal)

pairs.json:
    [{"a": "<record_id>", "b": "<record_id>",
      "seq_a": "M...", "seq_b": "M..."}, ...]

outdir/ppi_scores.json:
    [{"a": "<record_id>", "b": "<record_id>", "score": 0.93}, ...]

Workers are spawned as subprocesses (CUDA does not survive fork); each loads
the PPLM 650M model once and scores its round-robin shard of pairs.
``--dry_run`` skips the model entirely and writes deterministic 0.5 scores
(offline testing / plumbing checks).
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

# ppi_batch.py lives in pifbif/plugins/pplm/; the PPLM repo is in source/PPLM.
PPLM_ROOT = Path(__file__).resolve().parent / "source" / "PPLM"
WEIGHTS = PPLM_ROOT / "weights"


def _features(model, converter, seq_a: str, seq_b: str, device):
    """PPLM features for one pair (mirrors run_pplm-ppi.get_pplm_features)."""
    import torch

    with torch.no_grad():
        _, _, seqA_tokens = converter([("seqA", seq_a)])
        _, _, seqB_tokens = converter([("seqB", seq_b)])
        tokens = torch.cat([seqA_tokens, seqB_tokens], dim=-1).to(device)

        n = len(seq_a) + 2 + len(seq_b) + 2
        inter_chain_mask = torch.ones((n, n), device=device)
        inter_chain_mask[: len(seq_a) + 2, : len(seq_a) + 2] = 0
        inter_chain_mask[len(seq_a) + 2 :, len(seq_a) + 2 :] = 0

        out = model(
            tokens, inter_chain_mask, repr_layers=[33],
            need_head_weights=True, return_contacts=False,
        )

        embed_A = out["representations"][33][0, 1 : (len(seq_a) + 1), :]
        embed_B = out["representations"][33][0, -(len(seq_b) + 1) : -1, :]

        attn_AA = out["attentions"].squeeze()[:, :, 1 : (len(seq_a) + 1), 1 : (len(seq_a) + 1)].reshape(33 * 20, len(seq_a), len(seq_a))
        attn_AB = out["attentions"].squeeze()[:, :, 1 : (len(seq_a) + 1), -(len(seq_b) + 1) : -1].reshape(33 * 20, len(seq_a), len(seq_b))
        attn_BA = out["attentions"].squeeze()[:, :, -(len(seq_b) + 1) : -1, 1 : (len(seq_a) + 1)].reshape(33 * 20, len(seq_b), len(seq_a))
        attn_BB = out["attentions"].squeeze()[:, :, -(len(seq_b) + 1) : -1, -(len(seq_b) + 1) : -1].reshape(33 * 20, len(seq_b), len(seq_b))
        inter_attn = (attn_AB + attn_BA.transpose(1, 2)) / 2

        return (
            inter_attn.mean(dim=[1, 2]),
            attn_AA.mean(dim=[1, 2]),
            attn_BB.mean(dim=[1, 2]),
            embed_A.mean(dim=[0]),
            embed_B.mean(dim=[0]),
            torch.amax(inter_attn, dim=(1, 2)),
            torch.amax(attn_AA, dim=(1, 2)),
            torch.amax(attn_BB, dim=(1, 2)),
            torch.amax(embed_A, dim=0),
            torch.amax(embed_B, dim=0),
        )


def _predict(head, model_weights, feats, device) -> float:
    """8-head MLP prediction averaged into one score (run_pplm-ppi.main)."""
    import torch

    with torch.no_grad():
        predictions_list = []
        for model_weight in model_weights["mean"]:
            head.load_state_dict(model_weight)
            p = head(feats[0], feats[1], feats[2], feats[3], feats[4])
            p_ = head(feats[0], feats[2], feats[1], feats[4], feats[3])
            predictions_list.append((p + p_) / 2)
        for model_weight in model_weights["max"]:
            head.load_state_dict(model_weight)
            p = head(feats[5], feats[6], feats[7], feats[8], feats[9])
            p_ = head(feats[5], feats[7], feats[6], feats[9], feats[8])
            predictions_list.append((p + p_) / 2)
        predictions = torch.stack(predictions_list)
        return float(torch.mean(predictions, dim=0).squeeze().cpu().numpy())


def _worker(shard_path: Path, outdir: Path, gpu_id: int) -> None:
    """Load the PPLM models once and score the shard's pairs."""
    sys.path.insert(0, str(PPLM_ROOT))
    import torch
    from pplm import PPLM, Alphabet
    from pplm_ppi import PPLM_PPI

    device = f"cuda:{gpu_id}" if torch.cuda.is_available() else "cpu"
    print(f"[ppi_batch] worker gpu={gpu_id} device={device} shard={shard_path.name}")

    # PPLM 650M backbone (loaded once).
    alphabet = Alphabet.from_architecture()
    converter = alphabet.get_batch_converter()
    model_data = torch.load(str(WEIGHTS / "pplm_t33_650M.pt"), map_location="cpu")
    backbone = PPLM(
        num_layers=model_data["param"]["encoder_layers"],
        embed_dim=model_data["param"]["encoder_embed_dim"],
        attention_heads=model_data["param"]["encoder_attention_heads"],
        token_dropout=False,
        alphabet=alphabet,
    )
    backbone.to(device)
    backbone.load_state_dict(model_data["model"], strict=False)

    # 8 MLP heads (loaded once).
    model_weights = torch.load(str(WEIGHTS / "ppi_models.pkl"), map_location=device)
    head = PPLM_PPI()
    head.to(device)

    pairs = json.loads(shard_path.read_text())
    results = []
    for i, pair in enumerate(pairs, start=1):
        feats = _features(backbone, converter, pair["seq_a"], pair["seq_b"], device)
        score = _predict(head, model_weights, feats, device)
        results.append({"a": pair["a"], "b": pair["b"], "score": score})
        if i % 100 == 0 or i == len(pairs):
            print(f"[ppi_batch] worker gpu={gpu_id} {i}/{len(pairs)} pairs done")

    (outdir / f"shard_{gpu_id}.json").write_text(json.dumps(results))


def _score(args) -> int:
    pairs = json.loads(Path(args.pairs_json).read_text())
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    scores_path = outdir / "ppi_scores.json"

    if args.dry_run:
        results = [{"a": p["a"], "b": p["b"], "score": 0.5} for p in pairs]
        scores_path.write_text(json.dumps(results, indent=2))
        print(f"[ppi_batch] dry_run: {len(results)} pairs -> {scores_path}")
        return 0

    n_gpus = max(1, int(args.n_gpus))
    gpu_ids = [int(g) for g in str(args.gpu_ids).split(",") if g != ""]
    if len(gpu_ids) < n_gpus:
        gpu_ids = (gpu_ids or [0]) + list(range(len(gpu_ids or [0]), n_gpus))
    gpu_ids = gpu_ids[:n_gpus]

    if not pairs:
        scores_path.write_text("[]")
        print("[ppi_batch] no pairs to score")
        return 0

    # Round-robin shard so GPU load is balanced by sequence length variance.
    shards = [pairs[i::n_gpus] for i in range(n_gpus)]
    procs = []
    for i, shard in enumerate(shards):
        if not shard:
            continue
        shard_path = outdir / f"shard_input_{i}.json"
        shard_path.write_text(json.dumps(shard))
        procs.append(subprocess.Popen(
            [sys.executable, str(Path(__file__).resolve()), "worker",
             str(shard_path), str(outdir), "--gpu_id", str(gpu_ids[i])],
        ))
    failed = [p.wait() for p in procs]
    if any(rc != 0 for rc in failed):
        print(f"[ppi_batch] worker(s) failed: rc={failed}", file=sys.stderr)
        return 1

    results = []
    for i in range(n_gpus):
        shard_out = outdir / f"shard_{gpu_ids[i]}.json"
        if shard_out.exists():
            results.extend(json.loads(shard_out.read_text()))
    scores_path.write_text(json.dumps(results, indent=2))
    print(f"[ppi_batch] {len(results)} pairs scored -> {scores_path}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="PPLM PPI batch scorer")
    sub = parser.add_subparsers(dest="mode", required=True)

    p_score = sub.add_parser("score", help="score all pairs (spawns GPU workers)")
    p_score.add_argument("pairs_json")
    p_score.add_argument("outdir")
    p_score.add_argument("--n_gpus", type=int, default=1)
    p_score.add_argument("--gpu_ids", default="0", help="comma-separated, e.g. 0,1")
    p_score.add_argument("--dry_run", action="store_true",
                         help="skip the model; write deterministic 0.5 scores")

    p_worker = sub.add_parser("worker", help=argparse.SUPPRESS)
    p_worker.add_argument("shard_json")
    p_worker.add_argument("outdir")
    p_worker.add_argument("--gpu_id", type=int, default=0)

    args = parser.parse_args()
    if args.mode == "worker":
        _worker(Path(args.shard_json), Path(args.outdir), args.gpu_id)
        return 0
    return _score(args)


if __name__ == "__main__":
    sys.exit(main())
