# Literature

What published work means by "contact", what this study can be compared with, and what has already been done. Compiled 2026-12-20 from web, PubMed Central, Crossref and alphaXiv searches. It is a targeted review, not a systematic one: there was no protocol, no second screener and no search of subscription databases. BibTeX: [references.bib](references.bib).

Papers marked † were read in full text. The others were read as abstracts or through a review.

## How "contact" is defined

| Study | Definition | Distance cut-off |
|---|---|---|
| [Hu 2026](https://doi.org/10.1186/s12903-026-08690-z) † | None, proximity, or contact/overlap. Contact is a cortical interruption *whatever the measured distance* | 0–2 mm proximity, > 2 mm none |
| [Kim 2026](https://doi.org/10.1093/dmfr/twag010) (via Khalil 2026) | Five types: reaches the canal centre, presses on the surface, touches, separate < 2 mm, separate ≥ 2 mm | 2 mm |
| [Esmaeilyfard 2026](https://doi.org/10.1186/s12903-026-09012-z) † | 0 mm with loss of cortex; ≤ 1 mm; > 1 mm | 0 and 1 mm |
| [Kazimierczak 2024](https://doi.org/10.3390/jcm13123605) † | Reader distance below each of three cut-offs | 0, 0.5 and 1.0 mm |
| [Zhang 2026](https://doi.org/10.1186/s12880-026-02730-4) † | Penetration, contact, non-contact | None (visual) |
| [Urechescu 2025](https://doi.org/10.3390/medicina61071291) † | No contact, contact with complete or defective white line, penetration | None (visual) |
| [Yasin 2025](https://doi.org/10.1007/s00784-025-06285-6) † | Not, nearly, or in contact, by intact cortex | None (visual) |
| [Liu 2022](https://doi.org/10.1007/s00784-021-04082-5) | Three types | None (visual) |
| [Ünal 2024](https://doi.org/10.1007/s11282-024-00793-z) | Binary | None (visual) |
| [Wang 2015](https://doi.org/10.1186/s12880-015-0101-0) † | Contact or not, with a separate class by position | None (visual) |
| [Rubak 2026](https://arxiv.org/abs/2603.11850) | Overlap on panoramic images | Two-dimensional |

Three different things share one name: a distance, the state of the canal's cortex, and overlap on a projection. This repository can address only the first. Cortical interruption depends on image grey values and is not in the masks.

## Published figures to compare with

| Study | Sample | Contact or equivalent |
|---|---|---|
| Wang 2015 | 137 molars | 27 % contact |
| Urechescu 2025 | 253 molars | 34 % (22.1 % defective line, 10.7 % complete line, 1.2 % penetration) |
| [Srivastava 2022](https://doi.org/10.3390/jpm12111784) | 98 third molars | 38 % "direct communication" of third-molar apices |
| Rubak 2026 (panoramic) | Several labelers | 12.3–40.6 % by labeler, 34.3 % pooled |

Populations, definitions and modalities differ, so a match or a mismatch with this dataset proves nothing by itself. The spread *between labelers* in Rubak 2026, over threefold, is the closest published parallel to this study's hypothesis.

**Canal position.**

| Study | Inferior | Buccal | Lingual | Inter-radicular |
|---|---|---|---|---|
| Urechescu 2025 (n = 253) | 70.8 % | 17.4 % | 8.3 % | 3.6 % |
| Wang 2015 (n = 137) | 78.8 % | 8.8 % | 11.7 % | 0.7 % |

[Barnes 2024](https://doi.org/10.12688/f1000research.154985.1) and [Chun 2023](https://doi.org/10.1186/s12903-023-03496-9) classify position automatically, Chun from signed distance maps.

## Measurement error in earlier work

| Study | Result |
|---|---|
| [Lyu 2025](https://doi.org/10.1186/s12903-025-06539-5) † | Marching cubes and nearest vertices, the note's estimator. Mean error 0.19 mm in 40 cases; voxels 0.1 × 0.1 × 0.4 mm |
| Hu 2026 † | AI against expert: bias 0.06 mm, limits of agreement −0.63 to 0.75 mm, mean absolute error 0.28 mm; readers κ 0.879 |
| Zhang 2026 † | Readers: ICC 0.864 for distance but 0.709 for the relationship class |
| [Ni 2024](https://doi.org/10.1016/j.jdent.2024.104931) | Canal surface error 0.04–0.05 mm on average; 95th-percentile Hausdorff distance 0.29–0.33 mm |
| [PMCanalSeg 2026](https://doi.org/10.1038/s41597-026-06620-w) † | Readers: mandibular canal Dice 0.98 ± 0.01 on ten scans |

In Zhang 2026 the same readers agree better on the distance than on the class. That supports reporting the distance.

## Closest prior art

**Kazimierczak 2024** scored a commercial tool (CephX) against readers at 0, 0.5 and 1.0 mm and found accuracy of 76.8 %, 75.0 % and 60.7 %. The paper concludes that accuracy depends on the chosen threshold. This is the same idea applied to the evaluation of one tool, with three thresholds and a private sample.

**Khalil 2026** ([systematic review](https://doi.org/10.3389/froh.2026.1974347)) † finds that the field "depends overwhelmingly on private datasets", and its tables show that relationship classes differ from study to study.

No study was found that sweeps the threshold continuously, separates grid error from annotation error, or releases a per-tooth distance table from public scans. With the search limits above, write "to our knowledge".

## Why proximity matters

- [Rood and Shehab 1990](https://doi.org/10.1016/0266-4356(90)90005-6): the panoramic signs still used to judge nerve risk.
- [Ghaeminia 2009](https://doi.org/10.1016/j.ijom.2009.06.007): position of the impacted third molar relative to the canal, CBCT against panoramic imaging.

This dataset has no surgical outcomes. Nothing here says which distance is dangerous.

## Dataset and method sources

| Topic | Reference |
|---|---|
| ToothFairy3 dataset (cite) | [Lumetti 2026](https://doi.org/10.1007/978-3-032-38082-1_61) |
| Annotation procedure (cite) | [Bolelli 2025, CVPR](https://doi.org/10.1109/CVPR52734.2025.00494); [Bolelli 2026](https://doi.org/10.1016/j.media.2026.104095) |
| First ToothFairy challenge | [Bolelli 2025, TMI](https://doi.org/10.1109/TMI.2024.3523096) |
| Canal annotation (cite) | [Lumetti 2024](https://doi.org/10.1109/ACCESS.2024.3408629) |
| nnU-Net | [Isensee 2021](https://doi.org/10.1038/s41592-020-01008-z) |
| Marching cubes | [Lorensen and Cline 1987](https://doi.org/10.1145/37402.37422) |
| Pulp chamber and cervix | [Krasner 2004](https://doi.org/10.1097/00004770-200401000-00002); [Deutsch 2004](https://doi.org/10.1097/00004770-200406000-00003) |
| Limits of agreement | [Bland and Altman 1986](https://doi.org/10.1016/s0140-6736(86)90837-8) |
| Reporting | [STROBE](https://doi.org/10.1371/journal.pmed.0040296) |
