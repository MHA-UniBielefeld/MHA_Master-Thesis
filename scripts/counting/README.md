# Image-level counting workflows

- [PET time course (6 h)](pet_48h/README.md): Python mask/distance-transform detector.
- [TrackMate (3 h)](trackmate/README.md): main particle readout, Fiji Groovy script.
- [Fiji (3 h)](fiji/README.md): alternative particle count and fluorescence mask area.
- [Cell-counting benchmark](benchmark/README.md): original Cellpose, Random Forest and classical detector workflow.
- [DictyCount](../../neural_network/README.md): final CNN training and inference.

Original code is retained; historical script defaults and paths may require adaptation. Raw ND2s are external inputs. For existing count exports and their audit, see `data/microfluidics_silica_pet/source/README.md`.
