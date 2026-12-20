# Methods in detail

How each number is computed, where the code is, and what shows that it works.

## Pipeline

```mermaid
flowchart LR
  A[Label map] --> B[Orientation from anatomy]
  B --> C[Site: tooth, canal, region]
  C --> D[Tooth axis, cervix, roots]
  C --> E[Canal centreline]
  D --> F[Distances and course]
  E --> F
  F --> G[Eligibility flags]
  C --> H[Wall shifts and random noise]
  G --> I[sites.csv]
  H --> J[shifts.csv, noise.csv]
  I --> K[Tables and figures]
  J --> K
```

Measuring needs the label maps and takes about 5–10 s per volume. Everything after `sites.csv` runs in seconds and needs no images.

## Orientation ([orientation.py](../src/m3miac/orientation.py), [frame.py](../src/m3miac/frame.py))

The header supplies the voxel size and which array axis is which. Directions come from majority votes, and votes for and against are written to `audit.csv`:

- **superior**: upper teeth above lower teeth (counted three times); premolars and molars, third molars included, above the canal at the same antero-posterior level; maxilla and maxillary sinuses above the mandible;
- **anterior**: incisors and canines in front of molars in each quadrant (premolars if needed); the dentition in front of the pharynx (counted twice).

Labels under 2000 voxels (54 mm³) are ignored as fragments. When no cue is available the header is used and the audit shows a 0–0 vote. In the network pilot that happened only in volumes without a third molar.

The local frame at each molar has three axes:

- **superior**: normal of the plane through the lower teeth other than third molars, if at least three per side are present and the plane tilts under 30°; otherwise the volume axis;
- **mesial**: line through the premolars and molars of the same side, made perpendicular to superior;
- **buccal**: perpendicular to both, pointing away from the opposite canal.

## Tooth ([tooth.py](../src/m3miac/tooth.py))

1. Tooth and pulp are merged and the largest component is kept.
2. The long axis is the first principal axis. Four cues vote on which end is the crown: taper, end sections, position of the pulp, and the superior direction. Horizontal and inverted teeth need no special case.
3. The tooth is resampled along its axis at 0.3 mm. The **cervix** is the level of the largest pulp section between 25 % and 60 % of the length. Without pulp, the steepest loss of cross-section is used, then 42 % of the length. `cervix_source` says which.
4. **Root** is the part beyond the cervix. Roots are counted as separate sections of at least 1.5 mm² over at least 1.5 mm. The annotation was smoothed, so fused and closely spaced roots may be counted as one.

## Distances ([surface.py](../src/m3miac/surface.py), [distance.py](../src/m3miac/distance.py))

Surfaces are marching cubes at level 0.5. A nearest-neighbour query over vertices, as in the note, can only overestimate the distance between two triangulated surfaces. The exact minimum is found by testing vertex–face and edge–edge pairs for every triangle pair that could still beat the vertex result.

| Column | Estimator |
|---|---|
| `d_root_mm` | Exact, binary masks |
| `d_root_vertex_mm` | Vertex to vertex, binary masks (concept note) |
| `d_root_smooth_mm` | Exact, after Gaussian smoothing of both masks with σ = 0.7 voxel |
| `d_root_voxel_mm` | Voxel centres minus one voxel |

Smoothing recovers sub-voxel position from the local shape of the mask. Its drawback is slight rounding of thin or pointed structures, such as a sharp apex.

## Canal ([canal.py](../src/m3miac/canal.py), [course.py](../src/m3miac/course.py))

The centreline is the path between the two farthest ends of the canal that stays deepest inside it, smoothed and resampled every 0.3 mm. Every wall vertex is assigned to its nearest centreline sample. Apposition length counts the samples whose wall comes within the threshold of the root.

The course angle lies in the buccolingual plane: 0° is straight down, +90° buccal, −90° lingual. Four definitions are stored, and the class shares are recomputed for sector half-angles of 30°, 45° and 60°:

| Column | From | To | "Down" means |
|---|---|---|---|
| `course_angle_deg` (primary) | Root voxels within 0.6 mm of the nearest one | Nearest centreline point | Occlusal-plane normal |
| `course_vector_angle_deg` (concept note) | Closest root surface point | Closest canal surface point | Occlusal-plane normal |
| `course_section_angle_deg` | Centroid of the root within ± 1 mm of that centreline point | Same | Occlusal-plane normal |
| `course_tooth_angle_deg` | As primary | As primary | The tooth's crown-to-root axis |

The vector rule is undefined when the surfaces touch. The tooth-axis rule is undefined when the tooth lies more than 60° from upright towards mesial or distal, since its axis then has almost no buccolingual component. "Inter-radicular" overrides all four: at least two roots and at least 1.5 mm of centreline inside their convex hull.

## Field of view ([eligibility.py](../src/m3miac/eligibility.py))

If the canal leaves through face F, its unseen part lies beyond F. Every point there is at least the gap between tooth and F away from the tooth. The smallest such gap is `canal_clearance_mm`, a guaranteed lower bound for anything unseen.

## Perturbation ([perturb.py](../src/m3miac/perturb.py))

- **Uniform shift.** The wall moves by k voxels through a Euclidean distance transform. Where the canal is cut by the region's edge, it is not eroded at the cut.
- **Random displacement.** The wall moves by a Gaussian random field with the given SD and a correlation length of 2 mm. The new distance is min over x of (distance to root + displaced distance to canal). Subtracting the same quantity without noise cancels its grid error. The result is a contact probability for each site and threshold.

SDs of 0.1 to 0.3 mm are assumptions that span one third of a voxel to one voxel. They are not estimates for this dataset, which has no repeated annotation.

## Statistics ([stats.py](../src/m3miac/stats.py), [thresholds.py](../src/m3miac/thresholds.py))

Whole volumes are resampled, so both molars of a volume stay together. The same resamples are used at every threshold, so intervals along the curve are comparable.

## Evidence that it works

| Claim | Check |
|---|---|
| Mesh distance is exact | Compared with brute force and analytic cases, [test_surface.py](../tests/test_surface.py) |
| Grid error is known | 1400 voxelised phantoms, [discretisation_summary.csv](../results/phantom/discretisation_summary.csv) |
| Whole pipeline recovers a designed jaw | Gap, tooth length, roots, course, [test_pipeline.py](../tests/test_pipeline.py) |
| Array layout and header do not matter | Six flips, permutations and headers, same file |
| Buccal and lingual are not swapped | Canal moved to either side, in mirrored arrays, same file |
| Dilation equals a threshold shift | Same file |
| Runs on real anatomy | 527 network masks per model, [PILOT_REPORT.md](PILOT_REPORT.md) |
| Root cut and eligibility agree with a clinician | **Not done yet**; `m3miac qc` prepares it |

## Reproducibility

- Seeds are fixed (20261220), and noise is seeded per site, so results do not depend on the number of workers.
- CSV files use fixed precision and line endings.
- `manifest.json` holds the configuration, package versions, code commit and a hash of every input file.
- A volume that fails is reported and listed in the manifest; the others continue.
