# episcaf results CSV — the output schema

One row per design, with the structure-prediction metrics and the composite score, so a run can be
ranked and filtered. `docs/results.html` reads whatever columns are present — it shows the ones it
recognizes in a fixed order and sorts/filters on them — so a producer only writes the columns it has.

Two producers write this file, with slightly different names for the same quantities, and the viewer
treats them as aliases:

- **The live platform** (RFD4 engine, `episcaf_service/rfd4/campaign.py`) writes `final_results.csv`,
  published as `retained.csv`: AF2/ColabFold metrics plus the composite.
- **The research pipeline** (`stage05`, RFdiffusion3 → ProteinMPNN → AlphaFold3) writes the DP3/DP4
  metrics CSVs under the AF3-era names.

The alias pairs the viewer collapses (platform name ⇄ research name): `epitope_rmsd` ⇄
`epitope_chunk_rmsd`, `overall_pae` ⇄ `mean_pae`, `af_clashes` ⇄ `af3_n_clash_res`, `aom_s_p1_free` ⇄
`s_p1_free`. Where both are present the platform name wins.

## Identity
| column | meaning |
|---|---|
| `design_id` | unique design id (platform: the RFD4 design id; research: `<target>__contig<c>__seed<s>__rep<r>`) |
| `sequence` | the designed protein sequence |
| `id` / `target` | (research) the epitope/target this design presents |
| `epitope` | (research) epitope spec (`A:298-307;B:37-47`) |
| `source` | (research) how the epitope was chosen: `growpatch`, `antibody` (known Ab contact), `known` |
| `contig_id`, `seed`, `rep` | (research) the generation coordinates |

## Fidelity — does it present the epitope in its native geometry?
| column | meaning | good |
|---|---|---|
| `epitope_rmsd` (`epitope_chunk_rmsd`) | epitope backbone RMSD to the native (Å); on the platform, the predicted model aligned onto the native epitope frame | ≤ 1 |
| `overall_rmsd` | whole-window backbone RMSD (Å); on the platform, the AF2 model vs the RFD4 design | ≤ 2 |

## Confidence — the structure-prediction step (platform: AF2/ColabFold; research: AlphaFold3)
| column | meaning | good |
|---|---|---|
| `overall_pae` (`mean_pae`) | mean predicted aligned error (Å) | < 5 |
| `epitope_pae` | PAE within the epitope | low |
| `scaffold_pae` | PAE within the scaffold | low |
| `ptm` | predicted TM-score | high |
| `plddt` | mean pLDDT, if present | high |

## Accessibility / clash — can an antibody reach the epitope?
| column | meaning | good |
|---|---|---|
| `af_clashes` (`af3_n_clash_res`) | scaffold residues clashing with the antibody on the native frame — the real Fab when one is known or auto-detected, with the §3.3 shadow rule applied | 0 |
| `af_clashes_strict` | the same count without the shadow rule | 0 |
| `backbone_clashes` | clashing residues on the RFD4 backbone — the pre-filter count, before folding | low |
| `aom_s_p1_free` (`s_p1_free`) | no-antibody accessibility (AOMclash): raw carved occupancy on the predicted structure, lower = more accessible. Feeds the composite in place of the clash count when there is no antibody | lower within the run |
| `aomclash_pred` | legacy AOMclash column name; the current scorer writes `aom_s_p1_free` / `s_p1_free`. Calibration cannot be inferred from the column name. | low |
| `cylinder_native_aware`, `cylinder_ca_clashes`, `native_in_cylinder` | legacy cylinder surrogate — kept for before/after, superseded by AOMclash |

## Score / selection
| column | meaning |
|---|---|
| `composite` | the weighted score. Platform dials: `episcaf_service/rfd4/config.py` (Brandon's composite). Research dials: `episcaf_analysis/presets.py` |
| `binding_pred` | (research) predicted experimental-binding probability from the DP4 logistic model (L2-regularized logistic regression on ~15 features; ROC-AUC ≈ 0.82). Optional; the Results **rank-by** dropdown ranks by it when present. |
| `rank_in_group` | (research) rank within the target/epitope |
| `is_pass` | status reported by the input file. The viewer also computes its own four-filter screen from the metrics below. |

The four-filter in-silico pass the viewer computes (`results.html`): `epitope_rmsd ≤ 1`,
`overall_rmsd ≤ 2`, `overall_pae < 5`, `af_clashes == 0` — each read through its alias. A design missing
any of the four reads as "n/a", never a pass; the composite ranks within the passes.
