# Fusion benchmarks

Sweep multiview-stitcher fusion settings (CPU vs GPU, workers, output/input chunks)
on a fixed benchmark input, using the workflow's own `mvstitcher_fusion.py`.

1. **Input** (once per subject): run the pipeline up to registration on one node and
   save a one-channel z-slab of the flatfield-corrected tiles + affines:
   ```bash
   PATH=<gpu pixi env>/bin:$PATH sbatch prepare_inputs.sbatch REPO SAMPLES_TSV SUBJECT ACQ OUT [CHANNEL Z0 NZ]
   ```
2. **Sweep**: each job copies the input to node-local `/tmp`, runs every config in
   `configs_*.json` in a fresh process, compares each output with the first config's
   (max abs difference on sampled blocks) and appends to a CSV:
   ```bash
   PATH=<gpu env>/bin:$PATH sbatch --gres=gpu:1 sweep.sbatch REPO INPUT configs_gpu.json results_gpu.csv [KEEP_REF]
   PATH=<default env>/bin:$PATH sbatch sweep.sbatch REPO INPUT configs_cpu.json results_cpu.csv [KEEP_REF]
   ```
   Columns: wall time, Mvox/s, GPU utilisation/memory (nvidia-smi every 10 s), main
   process max RSS and CPU %, blocks, median batch time.

Output chunks should stay multiples of the Imaris chunk shape (32, 128, 128).
