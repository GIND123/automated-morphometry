# Dataset

Everything here was checked on 2026-12-20 against the [dataset page](https://ditto.ing.unimore.it/toothfairy3), the [challenge page](https://toothfairy3.grand-challenge.org/dataset/), the dataset papers and the files that are public. The expert masks themselves need a login and have **not** been read yet; what that leaves open is listed at the end.

## Getting the data

1. Register at [ditto.ing.unimore.it](https://ditto.ing.unimore.it/toothfairy3) (free) and download ToothFairy3, release **v02**.
2. Unpack it so that the masks are in `data/raw/ToothFairy3/labelsTr/*.nii.gz`. The images are not needed for any measurement.
3. Run `m3miac measure --config configs/primary.yaml`.

`data/` is ignored by git. Do not commit masks or scans. Unofficial copies of ToothFairy data exist on model-hosting sites; they were not used because neither their release nor their integrity can be verified.

## Facts

| | |
|---|---|
| Volumes | 527: Set A 412 (`P…`), Set B 63 (`F…`), Set C 52 (`S…`) |
| Voxel | 0.3 mm isotropic, Hounsfield units, NIfTI |
| Classes | 77, extended FDI numbering |
| Licence | CC BY-NC-SA 4.0 |
| Scanner | The dataset page says all public volumes come from one NewTom/NTVGiMK4 device (Affidea). The MIC-DKFZ model card says Set C comes from a different scanner. Unresolved; results are reported by set. |
| Demographics | Aggregate only (ToothFairy2 training data: 58.5 % female, scans 2019–2024). No per-scan age or sex, so no adjustment is possible. |
| Challenge test set | Withheld |

### Labels used

| Structure | Official id | MIC-DKFZ id |
|---|---|---|
| Mandible | 1 | 1 |
| Left / right inferior alveolar canal | 3 / 4 | 3 / 4 |
| Bridge, crown, implant | 8, 9, 10 | 8, 9, 10 |
| Third molars 38 / 48 | 38 / 48 | 34 / 42 |
| Their pulps | 138 / 148 | 69 / 77 |

Both encodings are defined in [labels.py](../src/m3miac/labels.py). There is no "root" label and no label for metal artefact or incomplete root formation; see [PROTOCOL.md](PROTOCOL.md) for how each is derived.

## Releases

| Release | Volumes | Change |
|---|---|---|
| v00 | 532 | Set A has 417 scans |
| v01 | 527 | Five duplicate Set A scans removed: P120, P121, P262, P263, P378 |
| v02 (current) | 527 | Images re-oriented (LAS header, origin 0,0,0); **left/right label names corrected**; tooth labels fixed in six cases; supernumerary tooth and pulp (labels 60 and 160) named, found only in S0048 |

Cite the release in the paper. Results from v00 and v02 are not interchangeable.

**Duplicates.** The page does not say which scans the removed ones duplicate. Comparing volume shape and reference voxel counts gives P120 ↔ P116, P121 ↔ P117, P262 ↔ P260, P263 ↔ P261 and P378 ↔ P377. Any run on a v00 copy drops the five automatically (`drop_duplicates`).

## How the annotation was made

The note calls the labels "expert-annotated". The dataset papers describe something more specific ([CVPR 2025](https://doi.org/10.1109/CVPR52734.2025.00494), [ToothFairy2](https://doi.org/10.1016/j.media.2026.104095)):

- An nnU-Net pre-segmented the scans. Clinicians then refined the result on 2-D slices.
- One annotator worked on each training scan and a second clinician validated it. **No scan has two independent annotations**, so inter-observer error cannot be estimated from this dataset.
- Labels other than the jaws were smoothed with a concave α-shape. That can close narrow furcations and gaps, so root counts from these masks are a lower bound.

## Census of third molars

The MIC-DKFZ release includes `summary.json`, which lists the number of *reference* voxels per class and case. That is enough to count the annotated molars without the masks (`m3miac census`).

| | Volumes | Third molars | Volumes with ≥ 1 | Bilateral | 38 | 48 |
|---|---|---|---|---|---|---|
| All (v02 case list) | 527 | **579** | **354** | 225 | 282 | 297 |
| Set A | 412 | 453 | 276 | 177 | 220 | 233 |
| Set B | 63 | 73 | 47 | 26 | 37 | 36 |
| Set C | 52 | 53 | 31 | 22 | 25 | 28 |

Full table: [census_summary.csv](../results/census/census_summary.csv).

- These are the molars available **before** exclusions.
- The counts come from v00 labels restricted to the v02 case list. The six tooth-label fixes in v02 could change them by a few teeth.
- Both canals are labelled in all 527 volumes. Using nnU-Net to pseudo-label a "missing" canal, as the note allows, is therefore unnecessary.

## Orientation and side

The header of the pre-v02 masks cannot be trusted for direction. In the 532 MIC-DKFZ predictions, which inherit the original geometry:

- The header says the third axis runs superiorly (codes `LPS`). In 460 of 460 volumes with teeth in both jaws, the upper teeth lie at the *smaller* index, so the axis actually runs inferiorly.
- The canal labelled "left" lies on the header's right side in 532 of 532 volumes.

The organisers' v02 changelog says left/right names were corrected, and the [ToothFairy4 page](https://ditto.ing.unimore.it/toothfairy4) warns about volume orientation when reusing ToothFairy3 labels.

The pipeline therefore takes "superior", "anterior" and "buccal" from the anatomy (tooth and canal positions) and only audits the header. Distances do not depend on any of this. The *side* column is the side as labelled; whether 38 is the patient's left can be settled only on the v02 files.

## Public model masks used for the pilot

[MIC-DKFZ/nnUNet_toothfairy3](https://huggingface.co/MIC-DKFZ/nnUNet_toothfairy3), revision `ef35bd4739a4e2e90130355b6f9b1a559016b7a3`, CC BY-NC-SA 4.0. It contains cross-validation predictions of three networks for all 532 scans. Each scan was predicted by a network that did not train on it. `m3miac download-pilot` fetches about 400 MB and verifies checksums.

They are used to exercise the code and to measure how much two delineations of the same scan disagree. They are never pooled with, or reported as, expert annotation.

## Open until the v02 masks are on disk

- Number of third molars after the six label fixes.
- Whether side names match anatomical side.
- Whether the v02 masks are stored in the same orientation as the images.
- Whether label 60 in S0048 lies next to a third molar.

`results/primary/tables/audit.csv` answers the second and third on the first run.
