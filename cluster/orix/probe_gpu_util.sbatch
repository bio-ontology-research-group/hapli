#!/usr/bin/env bash
#SBATCH --job-name=hapli-gpu-probe
#SBATCH --partition=pi-hohndor
#SBATCH --qos=pi-hohndor
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --gres=gpu:1
#SBATCH --time=00:15:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/probe_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/probe_%j.err
#
# Mandatory ORIX >=75% GPU Utilization Gate!
# Runs a packed bf16 ESM-2 650M (Option C) + HapliNet (Option D) throughput dry-run
# on an H200 while logging `nvidia-smi` every 5 seconds. Long Option C / Option D jobs
# MUST only be submitted once this probe confirms median GPU utilization >= 75%.

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export HF_HOME="/mnt/data/u/${USER}/cache/huggingface"
export TORCH_HOME="/mnt/data/u/${USER}/esm2"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
mkdir -p "${WORK}/logs"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv

# Run packed bf16 HapliNet + ESM-2 650M throughput probe (sampler starts right after model load)
PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${WORK}/logs/probe_${SLURM_JOB_ID}_util.csv" <<'PY'
import subprocess, sys, time
import torch
import esm
from hapli.model.haplinet import HapliNet, HapliNetConfig, compute_multitask_loss

util_csv = sys.argv[1]
assert torch.cuda.is_available(), "CUDA not available on GPU worker!"
device = torch.device("cuda")
print(f"PyTorch {torch.__version__} | CUDA {torch.version.cuda} | GPU: {torch.cuda.get_device_name(0)}")

# 1. Verify Option D HapliNet training step in bf16
cfg = HapliNetConfig()
net = HapliNet(cfg).to(device)
opt = torch.optim.AdamW(net.parameters(), lr=3e-4, fused=True)
B = 4096
plm = torch.randn(B, cfg.d_plm, device=device)
sc = torch.randn(B, cfg.d_struct_scalars, device=device); sc[:, -1] = 2.0
bz = torch.randn(B, cfg.d_borzoi, device=device)
rg = torch.randn(B, cfg.d_reg_scalars, device=device); rg[:, -1] = 1.0
tp = torch.randn(B, cfg.d_unit_topo, device=device)
batch = {
    "ddg_target": torch.randn(B, device=device), "ddg_mask": torch.ones(B, device=device),
    "dddg_target": torch.randn(B, device=device), "dddg_mask": torch.ones(B, device=device),
    "fitness_target": torch.randn(B, device=device), "fitness_mask": torch.ones(B, device=device),
    "path_target": torch.randint(0, 2, (B,), device=device).float(), "path_mask": torch.ones(B, device=device),
}
for _ in range(10):
    opt.zero_grad(set_to_none=True)
    with torch.amp.autocast("cuda", dtype=torch.bfloat16):
        out = net(plm, sc, bz, rg, tp)
        loss, _ = compute_multitask_loss(out, batch)
    loss.backward()
    opt.step()
torch.cuda.synchronize()
print(f"Option D HapliNet bf16 train step OK (loss={loss.item():.4f})")
del net, opt, plm, sc, bz, rg, tp, batch
torch.cuda.empty_cache()

# 2. Load pre-cached ESM-2 650M and measure sustained Option C packed bf16 GPU utilization
t_load = time.time()
model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
model = model.to(device=device, dtype=torch.bfloat16).eval()
print(f"Loaded ESM-2 650M to H200 in {time.time() - t_load:.1f}s")

tokens = torch.randint(4, 24, (64, 512), device=device, dtype=torch.long)
tokens[:, 0] = alphabet.cls_idx
tokens[:, -1] = alphabet.eos_idx

# Warmup
with torch.inference_mode():
    _ = model(tokens)
torch.cuda.synchronize()

# Start nvidia-smi utilization sampler strictly during compute window
mon = subprocess.Popen(
    ["nvidia-smi", "--query-gpu=timestamp,index,utilization.gpu,memory.used", "--format=csv", "-l", "5"],
    stdout=open(util_csv, "w"),
)
try:
    t0 = time.time()
    batches = 0
    with torch.inference_mode():
        while time.time() - t0 < 60.0:
            _ = model(tokens)
            batches += 1
    torch.cuda.synchronize()
    dt = time.time() - t0
    print(f"Option C ESM-2 650M probe complete: {batches} batches ({batches * 64 / dt:.1f} seqs/s, {batches * 64 * 512 / dt:,.0f} tok/s)")
finally:
    mon.terminate()
    mon.wait(timeout=5)
PY

echo "=== GPU Utilization Summary ==="
cat "${WORK}/logs/probe_${SLURM_JOB_ID}_util.csv"
