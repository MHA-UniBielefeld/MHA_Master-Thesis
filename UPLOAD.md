# Upload MHA_Master to GitHub

Create a public repository named `MHA_Master`. Extract this ZIP and upload its contents so that `README.md`, `data/`, `scripts/` and `neural_network/` are at the repository root. Uploading the ZIP alone does not make the documentation browsable as repository files.

The ZIP includes the trained checkpoint at `neural_network/models/DICtyCount_FineTuned_ResNet18_16Tiles_Std.pt`. Keep this path when extracting or uploading the package. No separate model download is needed. Use Git or GitHub Desktop to upload the complete extracted repository, including the model; alternatively, distribute the complete ZIP as a release asset. `SHA256SUMS.txt` records the included files for integrity checks.

The included original scripts document the analyses; some require historical inputs and the original project layout. The final CSV tables can be read directly. See the main README for reproduction scope and the neural-network README for installation and use.
