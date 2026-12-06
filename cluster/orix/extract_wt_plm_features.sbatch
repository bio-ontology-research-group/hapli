#!/usr/bin/env bash
#SBATCH --job-name=hapli-wt-plm
#SBATCH --partition=pi-hohndor
#SBATCH --qos=pi-hohndor
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --gres=gpu:1
#SBATCH --time=00:20:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/optd_wt_plm_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/optd_wt_plm_%j.err
#
# Extracts WT residue embeddings + pairwise contact/allosteric attention coupling maps
# for all ~188 unique Tier 1 WT proteins (Tsuboyama + Human AFDB v6) from BOTH:
#   1. ESM-2 650M (`esm2_t33_650M_UR50D`, MIT) -> H_esm [L,1280], contact_prob [L,L],
#      symmetrized attn_last4 [L,L] & attn_mid (layers 16-24) [L,L]
#   2. ProSST-2048 (3D-tokenized disentangled attention) -> H_prosst [L,768],
#      symmetrized attn_last4 [L,L]
# Runs in ~20 seconds on ORIX H200 and writes 1 compact `.npz` bank (1 inode).

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"
export TORCH_HOME="/mnt/data/u/${USER}/esm2"
export HF_HOME="$HOME/.cache/huggingface"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/option_d"
mkdir -p "${OUT_DIR}" "${WORK}/logs"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"
nvidia-smi --query-gpu=name,memory.total --format=csv

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${BUNDLE}/tier1_prosst_tokens.json" \
    "${OUT_DIR}/wt_plm_bank.npz" \
    "${OUT_DIR}/wt_plm_index.json" <<'PY'
import json, sys, time
from pathlib import Path

import esm
import numpy as np
import torch
from transformers import AutoModelForMaskedLM, AutoTokenizer

tok_json, out_npz_s, out_idx_s = sys.argv[1:4]
prosst_tokens = json.loads(Path(tok_json).read_text())
# Skip unused >1024-aa Tsuboyama-mirror full-length human AFDB entries (all Tsuboyama domains <= 100 aa;
# all 5 independent Human Functional proteins <= 770 aa). Prevents OOM in ESM-2 attention APC!
keys = sorted(k for k, v in prosst_tokens.items() if 0 < len(v["seq"]) <= 1024)
print(f"Extracting WT PLM embeddings & attention couplings for {len(keys)}/{len(prosst_tokens)} unique WT proteins (L <= 1024)...")

device = torch.device("cuda")
t0 = time.time()

# 1. ESM-2 650M (MIT) — WT embeddings + trained contact head + mid/late attention couplings
print("Loading esm2_t33_650M_UR50D onto H200...")
esm_model, esm_alphabet = esm.pretrained.esm2_t33_650M_UR50D()
esm_model = esm_model.to(device).eval()
batch_conv = esm_alphabet.get_batch_converter()

arrays = {}
key_to_id = {}

with torch.no_grad():
    for i, k in enumerate(keys):
        seq = prosst_tokens[k]["seq"]
        L = len(seq)
        key_to_id[k] = i
        _, _, toks = batch_conv([(k, seq)])
        toks = toks.to(device)
        res = esm_model(toks, repr_layers=[33], return_contacts=True)
        h = res["representations"][33][0, 1 : L + 1, :].float().cpu().numpy().astype(np.float16)
        contacts = res["contacts"][0, :L, :L].float().cpu().numpy().astype(np.float16)
        # attentions: [1, 33, 20, L+2, L+2]
        att = res["attentions"][0, :, :, 1 : L + 1, 1 : L + 1].float()
        a_last4 = att[29:33].mean(dim=(0, 1))
        a_last4 = (0.5 * (a_last4 + a_last4.T)).cpu().numpy().astype(np.float16)
        a_mid = att[15:24].mean(dim=(0, 1))
        a_mid = (0.5 * (a_mid + a_mid.T)).cpu().numpy().astype(np.float16)

        arrays[f"esm_h_{i}"] = h
        arrays[f"esm_c_{i}"] = contacts
        arrays[f"esm_al_{i}"] = a_last4
        arrays[f"esm_am_{i}"] = a_mid
        del res, att, a_last4, a_mid
        if (i + 1) % 25 == 0:
            torch.cuda.empty_cache()

del esm_model
torch.cuda.empty_cache()
print(f"ESM-2 650M WT extraction done in {time.time()-t0:.1f}s")

# 2. ProSST-2048 — 3D-conditioned WT embeddings + disentangled late attention couplings
t1 = time.time()
print("Loading AI4Protein/ProSST-2048 (local cache) onto GPU...")
p_tok = AutoTokenizer.from_pretrained("AI4Protein/ProSST-2048", trust_remote_code=True, local_files_only=True)
p_mod = AutoModelForMaskedLM.from_pretrained(
    "AI4Protein/ProSST-2048", trust_remote_code=True, local_files_only=True
)
p_mod.cls.predictions.decoder.weight = p_mod.prosst.embeddings.word_embeddings.weight
p_mod = p_mod.to(device=device, dtype=torch.bfloat16).eval()

vocab = p_tok.get_vocab()
CLS_ID, EOS_ID, UNK_ID = int(p_tok.cls_token_id), int(p_tok.eos_token_id), int(p_tok.unk_token_id)

with torch.no_grad():
    for i, k in enumerate(keys):
        seq = prosst_tokens[k]["seq"]
        sst = prosst_tokens[k]["sst"]
        L = len(seq)
        inp = torch.tensor([[CLS_ID] + [int(vocab.get(ch, UNK_ID)) for ch in seq] + [EOS_ID]], dtype=torch.long, device=device)
        ss_ids = torch.tensor([[1] + [int(s) + 3 for s in sst] + [2]], dtype=torch.long, device=device)
        attn_m = torch.ones_like(inp)
        out = p_mod(
            input_ids=inp,
            attention_mask=attn_m,
            ss_input_ids=ss_ids,
            output_hidden_states=True,
            output_attentions=True,
        )
        hp = out.hidden_states[-1][0, 1 : L + 1, :].float().cpu().numpy().astype(np.float16)
        arrays[f"prosst_h_{i}"] = hp
        if out.attentions:
            # Take mean across last 4 layers & all heads, slice interior residues [1:L+1, 1:L+1]
            pa_list = [a[0, :, 1 : L + 1, 1 : L + 1].float().mean(dim=0) for a in out.attentions[-4:]]
            pa_m = torch.stack(pa_list, dim=0).mean(dim=0)
            pa_m = (0.5 * (pa_m + pa_m.T)).cpu().numpy().astype(np.float16)
        else:
            pa_m = np.zeros((L, L), dtype=np.float16)
        arrays[f"prosst_al_{i}"] = pa_m

print(f"ProSST-2048 WT extraction done in {time.time()-t1:.1f}s")

out_npz = Path(out_npz_s)
tmp_npz = out_npz.with_suffix(".tmp.npz")
np.savez_compressed(tmp_npz, **arrays)
tmp_npz.replace(out_npz)
Path(out_idx_s).write_text(json.dumps(key_to_id, indent=2))
print(f"Saved WT PLM bank -> {out_npz} ({out_npz.stat().st_size/1e6:.2f} MB) for {len(keys)} proteins in {time.time()-t0:.1f}s total")
PY
echo "[$(date -Is)] WT PLM EXTRACTION COMPLETE"
