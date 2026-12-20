# Data dictionary

Columns of the tables written by `m3miac measure`. Distances are in mm, angles in degrees, volumes in mm³. A test fails if a column is missing from this page.

## `sites.csv`: one row per labelled third molar

### Identity

| Column | Meaning |
|---|---|
| `site_id` | Case and tooth, for example `P_001_38` |
| `case` | Volume; the cluster in every analysis |
| `set` | Acquisition set A, B or C |
| `side` | FDI number, 38 or 48, as labelled |
| `label_source` | `expert`, or `model:<name>` for network masks |
| `removed_duplicate` | Scan that v01 removed as a duplicate |

### Eligibility

| Column | Meaning |
|---|---|
| `eligible` | True when no exclusion applies |
| `exclusion` | First applicable reason; empty when eligible |
| `flag_tooth_fragment` | Over 5 % of the tooth lies outside its largest component |
| `flag_root_truncated` | Root touches the edge of the volume |
| `flag_canal_truncated_near_tooth` | The unseen canal could change a contact label up to 2.0 mm |
| `flag_immature_root` | Short root or wide apical pulp |
| `flag_hardware_at_site` | Crown, bridge or implant within 5 mm |
| `crown_truncated` | Only the crown touches the edge; does not exclude |
| `canal_faces_touched` | Number of volume faces the canal reaches |
| `canal_clearance_mm` | Lower bound on the distance from the tooth to any unseen canal; infinite if none |
| `distance_certified` | The distance is the true minimum, not only an upper bound |

### Distances to the canal

| Column | Meaning |
|---|---|
| `d_root_mm` | Root, exact distance between binary surfaces |
| `d_root_vertex_mm` | Root, vertex to vertex (concept note) |
| `d_root_smooth_mm` | Root, exact distance between anti-aliased surfaces |
| `d_root_voxel_mm` | Root, voxel centres minus one voxel |
| `d_tooth_mm` | Whole tooth |
| `d_crown_mm` | Crown |
| `d_apex_mm` | Nearest root apex |
| `closest_root_level` | Where on the root the closest point lies: 0 cervix, 1 apex |

### Closest approach and course

| Column | Meaning |
|---|---|
| `gap_buccal_mm`, `gap_mesial_mm`, `gap_superior_mm` | Vector from root to canal; superior is negative when the canal is below |
| `gap_horizontal_mm` | Length of its horizontal part |
| `interposed_bone` | Share of the gap labelled as mandible; empty below one voxel |
| `course` | `inferior`, `buccal`, `lingual` or `interradicular` |
| `course_angle_deg` | Angle used for `course`: 0 down, + buccal, − lingual |
| `course_vector_angle_deg` | Same from the closest-approach vector; empty in contact |
| `course_section_angle_deg` | Same from the centroid of the root section |
| `course_tooth_angle_deg` | `course_angle_deg` measured from the tooth's own axis instead of the occlusal-plane normal; empty when the tooth lies flat |
| `canal_in_hull_mm` | Centreline length inside the convex hull of the roots |
| `apposition_0.3mm`, `apposition_0.5mm`, `apposition_1mm`, `apposition_2mm` | Canal length lying within that distance of the root |

### Tooth

| Column | Meaning |
|---|---|
| `n_roots` | Separate roots, 1 to 4 |
| `furcation_mm` | Crown tip to the level where the roots separate; empty for one root |
| `tooth_length_mm` | Length along the long axis |
| `cervix_mm` | Crown tip to the crown–root boundary |
| `cervix_source` | `pulp`, `taper` or `fallback` |
| `root_crown_ratio` | Root length divided by crown height |
| `apical_pulp_mm2` | Pulp section 2 mm from the apex |
| `pulp_apex_gap_mm` | Apex to the nearest labelled pulp |
| `axis_votes_for`, `axis_votes_against` | Cues supporting and opposing the chosen crown end |
| `elongation` | Ratio of the two largest principal spreads |
| `root_buccal_tilt_deg` | Crown-to-root axis in the buccolingual plane: 0 straight down, + root pointing buccally; empty when the tooth lies flat |
| `angulation_deg` | Long axis in the mesiodistal plane: 0 upright, + crown tilted mesially |
| `tooth_mm3` | Volume with pulp |
| `tooth_secondary_fraction` | Share outside the largest component |

### Canal and bookkeeping

| Column | Meaning |
|---|---|
| `canal_mm3` | Volume in the whole scan |
| `canal_components` | Separate pieces |
| `canal_length_roi_mm` | Centreline length in the analysed region |
| `canal_pairing_ok` | The canal of the same side is the nearer one |
| `hardware_mm` | Closest approach to nearest crown, bridge or implant voxel; infinite if none |
| `superior_source`, `mesial_source` | Whether each axis came from teeth or from the volume |

## `shifts.csv`: wall moved by whole voxels

| Column | Meaning |
|---|---|
| `site_id`, `case` | As above |
| `target` | `canal` or `tooth` |
| `voxels` | −3 to +3; positive grows the structure |
| `d_root_mm` | Distance after the shift; empty if the structure vanished |

## `noise.csv`: random wall displacement

| Column | Meaning |
|---|---|
| `site_id`, `case` | As above |
| `noise_sd_mm` | SD of the displacement |
| `replicates` | Number of draws |
| `d_mean_mm`, `d_sd_mm` | Mean and SD of the distance |
| `p_contact_0mm`, `p_contact_0.3mm`, `p_contact_0.5mm`, `p_contact_1mm`, `p_contact_2mm` | Share of draws in contact at that threshold |

## `audit.csv`: one row per volume

| Column | Meaning |
|---|---|
| `case`, `set` | As above |
| `shape`, `spacing_mm`, `header_codes` | From the file |
| `superior_votes_for`, `superior_votes_against` | Anatomical evidence for the chosen superior direction |
| `anterior_votes_for`, `anterior_votes_against` | The same for anterior |
| `header_superior_ok`, `header_anterior_ok` | Header agrees with the anatomy |
| `label38_on_header_left` | The canal labelled left lies on the header's left |

Analysis tables are described by their own headers and in [PROTOCOL.md](PROTOCOL.md#analyses).
