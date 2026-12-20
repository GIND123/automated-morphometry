# Third molar to nerve canal: open 3-D morphometry

[![ci](https://github.com/GIND123/automated-morphometry/actions/workflows/ci.yml/badge.svg)](https://github.com/GIND123/automated-morphometry/actions/workflows/ci.yml)

How close is the mandibular third molar to the inferior alveolar canal, and how much does the word "contact" depend on the threshold someone picked? This repository measures the distance in public CBCT label maps, reproducibly and without training a model, and tests how stable the contact label is.

**Status, 20 December 2026.** The code, tests, phantom study and pilot are finished. The study itself has not been run: the expert masks of [ToothFairy3](https://ditto.ing.unimore.it/toothfairy3) need a free login. All patient-derived numbers below come from published **network predictions** on the same scans and are not study results.

## What we know so far

| | |
|---|---|
| Annotated third molars in ToothFairy3 | 579, in 354 of 527 volumes |
| Error caused by the voxel grid alone | Binary masks read 0.1 mm too short on average; 27 % of near-threshold sites get the wrong label at 0.3 mm. Anti-aliasing cuts that to 1 % |
| Pilot contact prevalence (network masks, 457 molars) | 25 % at 0 mm, 34 % at 0.3 mm, 50 % at 1.0 mm, 65 % at 2.0 mm. Between 0.3 and 2.0 mm, 31 % of molars change label |
| Pilot, canal wall moved by ± 1 voxel | Prevalence at 0.3 mm moves by 15–24 percentage points |
| Pilot, two networks on the same scans | Median difference 0.1 mm; 4 % of labels differ at 0.3 mm, 10–12 % at 0 mm |

![Contact prevalence against threshold, pilot](results/pilot/resenc_l/figures/prevalence_curve.png)

Details: [pilot report](docs/PILOT_REPORT.md).

## Read this first

| Document | Content |
|---|---|
| [PLAN](docs/PLAN.md) | What is being built, work packages, risks, next steps |
| [PROTOCOL_REVIEW](docs/PROTOCOL_REVIEW.md) | Twelve findings on the concept note, three of which need a decision |
| [PROTOCOL](docs/PROTOCOL.md) | Operational definitions and analyses |
| [METHODS](docs/METHODS.md) | Algorithms and the evidence that they work |
| [DATASET](docs/DATASET.md) | Download, releases, label ids, annotation procedure, orientation |
| [LITERATURE](docs/LITERATURE.md) | Definitions of contact, comparison figures, prior art |
| [DATA_DICTIONARY](docs/DATA_DICTIONARY.md) | Every output column |
| [STROBE](docs/STROBE.md) | Reporting checklist |

## Install

Python 3.11 or later. No GPU.

```bash
git clone https://github.com/GIND123/automated-morphometry
cd automated-morphometry
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -e ".[dev,notebooks]"
pytest
```

## Run

**Study** (needs the download described in [DATASET](docs/DATASET.md#getting-the-data)):

```bash
m3miac measure --config configs/primary.yaml    # label maps -> results/primary/tables/sites.csv
m3miac analyse --config configs/primary.yaml    # -> study tables and summary.json
m3miac figures --config configs/primary.yaml
m3miac qc      --config configs/primary.yaml --n 60    # contact sheets and reading form for a clinician
```

**Pilot** (public, no login, about 400 MB):

```bash
m3miac download-pilot
m3miac census
m3miac measure --config configs/pilot_resenc_l.yaml    # likewise resenc_m and unet
m3miac analyse --config configs/pilot_resenc_l.yaml
m3miac compare results/pilot/resenc_l results/pilot/resenc_m results/pilot/unet --out results/pilot/agreement
```

**Phantoms** (no data): `m3miac phantom`

One volume takes 5–10 s per worker, and each worker needs about 0.5–1 GB of memory. The default is at most six workers.

To try a different definition of contact, use [the geometry table notebook](notebooks/02_explore_geometry_table.ipynb). It needs no images. [The other notebook](notebooks/01_one_site_step_by_step.ipynb) follows one simulated tooth through the pipeline.

## Layout

```
src/m3miac/     package: orientation, tooth, canal, distance, course, eligibility, perturbation, statistics
configs/        one YAML per run; defaults in src/m3miac/config.py
tests/          phantoms with known geometry, mirrored and permuted arrays, the full command sequence
docs/           plan, protocol, review, methods, literature
notebooks/      executed examples
results/        census, phantom study, pilot (model masks), later primary
data/           your downloads; never committed
```

## Limits

- One dataset from one provider, with no age, sex or reason for the scan per volume. Prevalence describes these scans, not a patient population.
- The reference masks are network output refined by clinicians. No scan was annotated twice, so reader variation is assumed or approximated, not measured.
- Distances say nothing about the canal's cortical outline or about nerve injury. This is research software, not a clinical tool.
- The crown–root boundary and the immature-root criterion are derived rules and have not been checked by a clinician yet.

## Citing

Cite this repository through [CITATION.cff](CITATION.cff). The dataset's terms require its papers as well:

1. Lumetti L, et al. ToothFairy3: Scaling CBCT Maxillofacial Segmentation to 77 Classes with U-Mamba2. MICCAI 2026. [doi:10.1007/978-3-032-38082-1_61](https://doi.org/10.1007/978-3-032-38082-1_61)
2. Bolelli F, et al. Multi-structure segmentation in CBCT volumes: the ToothFairy2 challenge. Med Image Anal 2026;112:104095. [doi:10.1016/j.media.2026.104095](https://doi.org/10.1016/j.media.2026.104095)
3. Bolelli F, et al. Segmenting Maxillofacial Structures in CBCT Volumes. CVPR 2025. [doi:10.1109/CVPR52734.2025.00494](https://doi.org/10.1109/CVPR52734.2025.00494)
4. Lumetti L, et al. Enhancing Patch-Based Learning for the Segmentation of the Mandibular Canal. IEEE Access 2024;12:79014–79024. [doi:10.1109/ACCESS.2024.3408629](https://doi.org/10.1109/ACCESS.2024.3408629)

The pilot uses predictions from [MIC-DKFZ/nnUNet_toothfairy3](https://huggingface.co/MIC-DKFZ/nnUNet_toothfairy3) ([nnU-Net](https://doi.org/10.1038/s41592-020-01008-z)).

## Licence

Code: [MIT](LICENSE). Tables and figures derived from ToothFairy3 or its predictions: [CC BY-NC-SA 4.0](DATA_LICENSE.md).
