# DictyCount: beginner guide

DictyCount predicts the number of morphologically intact Dictyostelium cells in a phase-contrast microscopy image. It returns a number, not a segmentation mask. The supplied scripts are the actual final training and single-image inference scripts.

## 1. What you need

- A 64-bit Python environment with the packages in `requirements.txt`.
- For prediction: the trained `DICtyCount_FineTuned_ResNet18_16Tiles_Std.pt` checkpoint, included in the `models` directory. No separate model download is required.
- A single-channel 2424 × 2424 phase-contrast image, preferably an original 16-bit TIFF, or the compatible ND2 acquisition. Do not use an RGB overlay or fluorescence channel.
- CPU prediction is supported. Training requires an NVIDIA GPU with CUDA available to PyTorch; the recorded run used an RTX 4070 Ti SUPER with 16 GB VRAM.

An independent Python installation is needed; the thesis folder itself is not a Python environment. Open a terminal in this `neural_network` directory. On Windows, use `py -3` for the first command if `python` is unavailable.

```powershell
python -m venv .venv
.venv\Scripts\python.exe -m pip install --upgrade pip
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe -c "import torch; print('CUDA available:', torch.cuda.is_available())"
```

The dependency list is not a historical version lock. For GPU training, install a compatible CUDA-enabled PyTorch/torchvision pair using the official [PyTorch installation selector](https://pytorch.org/get-started/locally/); a CPU-only PyTorch installation cannot train this script. CPU inference does not require CUDA. On macOS/Linux, use `.venv/bin/python` instead of `.venv\Scripts\python.exe`.

## 2. Predict one image

The `models` directory already contains the trained checkpoint. Extract the complete ZIP and retain this directory structure. Replace the example image path with your own path. Quotes allow paths containing spaces.

```powershell
.venv\Scripts\python.exe PREDICT_EINZELBILD.py --image "C:\data\phase.tif" --model "models\DICtyCount_FineTuned_ResNet18_16Tiles_Std.pt" --cpu
```

Remove `--cpu` to use CUDA if available; otherwise inference automatically uses the CPU. An ND2 example:

```powershell
.venv\Scripts\python.exe PREDICT_EINZELBILD.py --nd2 "C:\data\Silica+PET_3h.nd2" --series 3 --timepoint 5 --model "models\DICtyCount_FineTuned_ResNet18_16Tiles_Std.pt"
```

The terminal prints JSON. `count_prediction` is the continuous non-negative estimate; `rounded` is a rounded count. It also prints the input path, model path and (for ND2) position/frame identifiers. Redirect output to a file with `> prediction.json` if desired. These are predictions, not new manual counts.

| Inference parameter | Meaning | Default |
|---|---|---|
| `--image` | Path to one grayscale image; mutually exclusive with `--nd2` | Required unless `--nd2` is used |
| `--nd2` | Path to ND2 acquisition; reads channel 0 | Required unless `--image` is used |
| `--series` | ND2 position, one-based | 1 |
| `--timepoint` | ND2 timepoint, one-based | 1 |
| `--model` | Checkpoint file; specify explicitly for this package | Original training output location |
| `--cpu` | Force CPU inference | Off; CUDA used when available |

Only load a checkpoint supplied with this project or from a trusted source: the original loader uses `torch.load(..., weights_only=False)`.

## 3. Reproduce training

Training is optional if you only want predictions. The original acquisition is approximately 79 GB. It is not included here. Keep at least 8 GiB free for generated results in addition to the ND2 file; the image-view cache is approximately 2.7 GB. Training downloads the ImageNet ResNet-18 weights on first use if not cached.

The original code uses a fixed folder layout. Create an experiment folder with `Silica+PET_3h.nd2`, then a `CellCounting` subfolder containing `results.csv`, and a `CNN_FineTuning_20260519` subfolder inside `CellCounting`. Copy `dicty_finetune.py`, `PREDICT_EINZELBILD.py` and `kammer_split_fix.csv` from this package into that last folder. Copy `training_inputs/results.csv` to `CellCounting/results.csv`. Run the following commands from `CNN_FineTuning_20260519`, using your environment's Python executable:

```powershell
python dicty_finetune.py --synthetic-test
python dicty_finetune.py --preflight
python dicty_finetune.py --run --seeds 2 --max-epochs 24 --patience 6 --microbatch 4
```

Proceed to `--run` only if preflight succeeds. With no explicit microbatch override, the script uses the preflight-selected value. The recorded run used 4. Smaller supported values are 2 and 1. The original data and split are protected by SHA-256 checks, expected image dimensions and expected split sizes. Do not bypass these checks to train an unrelated dataset: that requires deliberately adapting the dataset validation and split configuration.

| Training parameter | Meaning | Default / recorded run |
|---|---|---|
| `--synthetic-test` | Offline CPU architecture/gradient/preprocessing check; does not train the dataset | Off |
| `--preflight` | Check real input, GPU forward/backward pass, disk and checkpoint operations | Run first |
| `--run` | Build/reuse cache, fit baseline and fine-tune; then export predictions | Explicit action |
| `--seeds` | Number of consecutive seeds starting at 20260519; allowed 1–3 | 2 |
| `--max-epochs` | Maximum training epochs per seed; allowed 1–80 | 24 |
| `--patience` | Epochs without validation improvement before stopping | 6 |
| `--microbatch` | Images per GPU forward/backward microbatch; 1, 2 or 4; 0 uses preflight | Default 0; recorded 4 |

The split contains 2,208 training images, 506 validation images and 505 exploratory test images, from disjoint chambers. `results.csv` retains original machine-readable column names because the training code requires them: `series` = chamber, `timepoint` = one-based frame, `partikeltyp` = particle type, `lebende_zellen` = intact-cell count. These compatibility inputs are separate from the English publication tables.

## 4. Fixed model settings

| Setting | Value and purpose |
|---|---|
| Input channel | ND2 channel 0, phase contrast |
| Contrast scaling | Per-image first/99th percentiles, clipped to uint8 |
| Views | Whole image plus a 4 × 4 tile grid, each resized to 224 × 224 |
| Backbone | ImageNet-initialized ResNet-18 |
| Feature vector | Whole-image embedding, tile embedding mean and SD; 1,536 features |
| Trainable weights | ResNet layer4 and linear head; earlier layers and BatchNorm statistics frozen |
| Initialization | Ridge baseline with standardized features; alpha selected on validation data from 0.1, 1, 10, 100, 1,000, 10,000, 30,000, 100,000, 300,000, 1,000,000 |
| Optimizer | AdamW; layer4 learning rate 0.00002; head learning rate 0.0003; weight decay 0.0001 |
| Loss | Count-weighted SmoothL1, beta 4 cells; weights 1–1.5 |
| Effective batch | 8 images via gradient accumulation |
| Precision | FP16 automatic mixed precision on CUDA |
| Learning-rate schedule | ReduceLROnPlateau, factor 0.5, patience 2, minimum 0.0000001 |
| Model selection | Minimum validation MAE across epochs and seeds |
| Recorded selected model | Seed 20260520, epoch 23, validation MAE 1.0929008152 cells/image |

The network does not ingest a native 2424-pixel image directly: it sees the 17 resized views. Its validation concerns chambers from one experiment. Performance on another microscope, cell density or experiment requires independent checking.

## 5. Outputs and troubleshooting

Results are written to `ergebnisse` beside the training script. The stable checkpoint is `ergebnisse/modelle/DICtyCount_FineTuned_ResNet18_16Tiles_Std.pt`; predictions are written to `vorhersagen_alle_3219.csv` and `vorhersagen_test_505.csv`, with metrics, logs and training curves. Repeating the same command reuses compatible cached views and resumes from completed checkpoints. Changing settings within an existing run is not a fresh experiment; use a separate output directory/run layout.

- **Model not found:** provide the actual checkpoint via `--model`. A JSON summary or prediction CSV is not a model.
- **Wrong image size/RGB error:** use the original 2424 × 2424 single-channel phase-contrast image. Resizing an unrelated image does not establish model validity.
- **CUDA unavailable:** CPU inference works with `--cpu`; training needs a working CUDA-enabled PyTorch installation and NVIDIA driver.
- **Missing source/hash mismatch:** restore the original ND2, labels and split at the specified layout. The script intentionally rejects different source versions.
- **Out of GPU memory:** rerun preflight and use microbatch 2 or 1. Training also includes OOM recovery.
- **Environment errors:** confirm that installation and execution use the same Python executable.

The historical pipeline and recorded metrics were inspected; this publication package has not rerun GPU training or checkpoint inference.
