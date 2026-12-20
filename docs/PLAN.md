# Project plan

## What is being built

An open, deterministic measurement of how close the mandibular third molar lies to the inferior alveolar canal in public CBCT label maps, and an answer to one question: **how much does the label "contact" depend on choices that papers rarely report?**

Four products:

1. **A measurement package**, `m3miac`. Label map in, one row per third molar out. No training and no GPU.
2. **A per-tooth geometry table** for ToothFairy3: distances, course, apposition, root count, eligibility and uncertainty.
3. **An analysis** of contact prevalence against threshold, distance estimator and wall position.
4. **A paper and an archived release** with a DOI.

## What it is not

- No segmentation model is trained. Published network masks are used only to test the code and to measure disagreement between delineations.
- No nerve-injury risk is predicted. The dataset has no outcomes.
- Cortical interruption is not assessed. It needs grey values and a reader.

## Design principles

| Principle | In practice |
|---|---|
| Report the distance, derive the label | Every label can be recomputed from `sites.csv` |
| Drop nothing silently | Excluded sites keep their row, flags and measurements |
| Trust anatomy, audit headers | Directions come from teeth and canals |
| Know the instrument first | Grid error measured on phantoms before any scan |
| Keep model and expert masks apart | `label_source` in every table, separate output folders |
| Settle choices before seeing results | Decisions frozen in [PROTOCOL.md](PROTOCOL.md#decisions-to-freeze) |

## Work packages

| WP | Content | Status |
|---|---|---|
| 0 | Review of the note, dataset facts, literature | Done: [PROTOCOL_REVIEW.md](PROTOCOL_REVIEW.md), [DATASET.md](DATASET.md), [LITERATURE.md](LITERATURE.md) |
| 1 | Measurement package and tests | Done |
| 2 | Phantom study of grid error | Done: [results/phantom](../results/phantom) |
| 3 | Census of annotated third molars | Done: 579 molars in 354 of 527 volumes |
| 4 | Pilot on network masks, 527 scans × 3 networks | Done: [PILOT_REPORT.md](PILOT_REPORT.md) |
| 5 | **Decisions and protocol freeze** | Open: investigator |
| 6 | **Download of ToothFairy3 v02** (login needed) | Open: investigator |
| 7 | Orientation audit and primary run | Ready to run |
| 8 | **Clinical reading of QC sheets** | Open: needs an oral radiologist or surgeon |
| 9 | Network against expert masks | Ready to run after WP 7 |
| 10 | Paper, STROBE checklist, DOI | Draft checklist: [STROBE.md](STROBE.md) |

WP 5 comes before WP 7. WP 8 can change a rule, in which case WP 7 is repeated and the change logged.

## From download to results

```bash
m3miac measure --config configs/primary.yaml        # about 12 minutes with 6 workers
m3miac analyse --config configs/primary.yaml
m3miac figures --config configs/primary.yaml
m3miac qc      --config configs/primary.yaml --n 60
m3miac compare results/primary results/pilot/resenc_l results/pilot/resenc_m --out results/agreement_expert
```

Then, in order:

1. Open `audit.csv`. `header_superior_ok` and `label38_on_header_left` should be constant over volumes. If v02 fixed the header, both are true.
2. Compare the number of rows in `sites.csv` with 579. A difference of a few teeth is expected from the v02 label fixes; more than that needs an explanation.
3. Read the QC sheets before looking at any prevalence.
4. Read the tables.

## Risks

| Risk | Effect | Response |
|---|---|---|
| Expert masks differ from network masks in smoothness or gaps | More fragments, other exclusion rates | Flags are stored; thresholds are settings |
| Root cut wrong in some teeth | Little effect on distance, more on root count and immature-root flag | QC reading; `d_tooth_mm` does not depend on it |
| Proxies for immature roots exclude too many teeth | Smaller, older sample | Report results with and without this exclusion |
| Reviewers ask for true inter-reader error | Cannot come from this dataset | Second annotation of 20–30 sites by two readers, as an optional addition |
| Someone publishes a similar sweep first | Novelty | Register the protocol (for example on OSF) at the freeze |
| Licence of the derived table | Release blocked | CC BY-NC-SA 4.0 for data, MIT for code |

## Possible extensions

- Second reader on a subsample, which would replace the assumed wall noise with a measured one.
- Cortical thickness of the canal from the images, linking distance to the "white line" definitions.
- The same pipeline on PMCanalSeg or a later ToothFairy release as external replication.
