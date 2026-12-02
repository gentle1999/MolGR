# Dataset benchmark protocol

Seven methods each reconstruct the same **560,384 structures**. For each structure, reconstruction has a **10-second** deadline. Comparison against the reference graph has a separate **5-second** deadline. Match rates are reported per dataset. [Results and summary data](../../docs/benchmarks/results.md) · [Reproduction commands](README.md) · [简体中文](protocol.zh-CN.md)

## Datasets

| Dataset | Eligible input | Structures |
| --- | --- | ---: |
| [GEOM-QM9](https://doi.org/10.7910/DVN/JNGTDF) | Small organic molecules, one conformer per parent | 133,123 |
| [GEOM-Drugs](https://doi.org/10.7910/DVN/JNGTDF) | Drug-like molecules, one conformer per sampled parent | 100,000 |
| [BorylXAT-DB](https://doi.org/10.5281/zenodo.21330198) | Deduplicated components of boryl radical halogen-atom-transfer reactions | 8,898 |
| [tmQMg-Corrected](https://github.com/gentle1999/tmQMg-Corrected) | Singlet transition-metal complexes with Lewis references | 72,040 |
| [BDE](https://doi.org/10.6084/m9.figshare.12158646.v1) | Carbon-containing doublet radical fragments | 246,323 |

These counts are the scoring denominators. Only inputs with a `valid` reference enter the reconstruction queue. Errors and timeouts stay in the method’s denominator. Inputs with unresolved spin or excluded references are counted separately for coverage. [Check the denominators (CSV)](../../docs/benchmarks/results.csv)

## Reference graphs and conformer selection {#reference-policy}

### GEOM-QM9 and GEOM-Drugs

**Use the selected conformer’s graph.** A conformer may have dissociated and its connectivity can differ from the parent. Scoring uses the conformer’s supplied RDKit graph (`rd_mol`). Results are grouped by parent SMILES. GEOM used xyz2mol to assign these graphs, which matters when interpreting match rates for related methods. [GEOM example](https://github.com/learningmatter-mit/geom/blob/master/tutorials/02_loading_rdkit_mols.ipynb)

**Sample one conformer per parent.** Both datasets use seed `20261125`. The dataset name, seed, and archive path determine a hash. Rejection sampling selects a conformer uniformly for each chosen parent.

- **QM9.** Visit every parent in archive order and retain the selected conformer’s reference status. Of 133,232 conformers sampled, 133,123 are eligible.
- **Drugs.** Rank distinct pickle paths in `summary_drugs.json` by seeded SHA-256. Skip missing files, empty conformer lists, and ineligible selected references until 100,000 parents qualify.

**Charge and spin.** Use the source charge. Infer singlet or doublet multiplicity for zero or one formal radical electron respectively. For multiple radical electrons, coupling is unknown and multiplicity is unresolved.

<details class="rule" markdown="1">
<summary>Retrieve a conformer using the input manifest</summary>

Both manifests are gzipped CSV files in database order. Filter for `reference_status=valid`, open the pickle named by `archive_member` in the pinned archive, and read `entry["conformers"][conformer_index]["rd_mol"]`. [QM9 manifest](manifests/geom-qm9.csv.gz) · [Drugs manifest](manifests/geom-drugs.csv.gz)

| Field | Meaning |
| --- | --- |
| `archive_parent_index` | Zero-based index counting regular subset `.pickle` files in physical tar order. |
| `conformer_index` | Zero-based position in the published parent’s `conformers` list. |
| `case_id` | One-based input ID in SQLite. |
| `source_geom_id` | Publisher’s `geom_id` for the conformer. |
| `sample_rank` (Drugs only) | One-based rank before eligibility checks and parent deduplication. Skipped entries leave gaps. |

Each selected conformer retains its original coordinates, energy, degeneracy, source ID, and statistical weight. A reference query atom specifying one exact element can be normalized to an ordinary atom for scoring. The source and scoring graphs have separate hashes.

</details>

### BorylXAT-DB

**Reconstruct each component separately.** Zenodo v2 provides four independently optimized components per reaction in `BorylXAT-DB.db`. The reactants are the boryl radical complex (`complex_r`) and chlorinated substrate (`Cl`). Products are the chloroboron complex (`complex_p`) and carbon radical (`c_radical`). Use each component’s last `GS_OPT` frame and count each structure key once.

**Derive references from the reaction mapping.** Trace the chlorine transferred from carbon to boron in the atom-mapped reaction SMILES. Identify the component fragment and check every atom, including explicit hydrogens. Coordinates retain source atom order. Graph comparison allows atom permutations. Missing or contradictory reaction annotations are recorded as unresolved.

### tmQMg-Corrected

Release `v2026-11-23` supplies reference eligibility, input multiplicity, and native Lewis reference graphs. The published multiplicity accounts for possible spin coupling. Of 74,547 inputs, 72,040 enter scoring. The 2,507 release exclusions are reported separately. [Pinned release and exclusion counts](README.md#tmqmg-corrected)

### BDE

**Select doublet fragments from optimized structures.** In the SDF published by St. John et al., retain carbon-containing records with one radical electron in the bond table and summed atomic spin densities (`AtomSpins`) within 0.0001 of one. The filter excludes closed-shell parents and carbon-free fragments.

**Take inputs and reference from the same SDF record.** The adapter reads coordinates with all hydrogens explicit, the SDF total formal charge, and doublet multiplicity. Each method receives the inputs its interface accepts. Scoring uses the stored bond table.

## Reconstruction methods

Each method receives the same elements and coordinates. The table lists additional inputs and the graph submitted for scoring. The two MolGR backends are scored separately. The xyz2mol_tm adapter selects one entry point per input by element. [Adapters](../smiles_xyz_benchmark/methods)

| Method | Additional input | Reconstruction and output |
| --- | --- | --- |
| [MolGR C++ / Python](https://github.com/gentle1999/MolGR/commit/b6b93d6087d57333d6f0843da453b7f9143cede4) | Total charge, multiplicity | Joint search over metal assignments and ligand graphs, returning an RDKit molecule. |
| [RDKit DetermineBonds](https://www.rdkit.org/docs/source/rdkit.Chem.rdDetermineBonds.html) | Total charge, fragment assignment mode | Uses the xyz2mol-based C++ implementation for connectivity and bond orders. A partial graph retained after an exception also enters scoring. |
| [Open Babel](https://openbabel.org/docs/FileFormats/XYZ_cartesian_coordinates_format.html) | Elements and coordinates only | The XYZ reader perceives bonds. The adapter converts the result to RDKit. |
| [cell2mol v2](https://github.com/lcmd-epfl/cell2mol/tree/v2) | Total charge | The molecular XYZ entry point `get_molecule()` assigns charges, bonds, and ligand radicals. The adapter converts the result to RDKit. |
| [xyzgraph](https://github.com/aligfellow/xyzgraph) | Total charge, multiplicity | The cheminf path (`quick=False`) infers connectivity and produces an attributed graph, which is converted to RDKit. |
| [xyz2mol_tm](https://github.com/jensengroup/xyz2mol_tm) | Total charge, plus fragment mode on the generic path | For elements on the upstream transition-metal list, extended Hückel calculations estimate ligand charges before bond-order assignment. Other inputs use generic xyz2mol. Both return RDKit molecules. |

<details class="rule" markdown="1">
<summary>Radical assignment, explicit hydrogens, and interface limits</summary>

- **Neutral open-shell inputs** use radical assignment. RDKit sets `allowChargedFragments=False` and generic xyz2mol_tm sets `allow_charged_fragments=False`. Closed-shell or net-charged inputs use upstream formal-charge assignment. xyz2mol_tm uses per-call valence tables so radical-mode adjustments for C, N, and O apply only to the current molecule.
- **Explicit hydrogens** are present in XYZ. The xyzgraph conversion disables implicit hydrogen addition.
- **Multiplicity** cannot be passed to cell2mol’s `get_molecule()` or xyz2mol_tm’s Hückel entry point `get_tmc_mol()`. The latter returns coordination bonds and loses coordinates in its upstream round trip.

Standalone xyz2mol and xyzgraph’s xTB path have no separate benchmark rows. [Upstream xyz2mol](https://github.com/jensengroup/xyz2mol)

</details>

## Scoring and timing

**What counts as a match?** Graph comparison allows resonance and ignores stereo labels and metal coordination edges by default. Native RDKit reference graphs are stored with SHA-256 hashes. Display SMILES serve only as labels. The generic importer checks elemental composition, source charge, electron parity, and formal radical counts for consistency. Rebuild older schema-1 databases before use.

**What is timed?** Reconstruction includes adapter conversions and postprocessing. A reconstruction timeout contributes 10 seconds. Reference comparison is timed separately, with the following resonance search settings. Regions, mappings and retries share the combined limit of `2 × max_resonance` generated states.

| Dataset or use | `max_resonance` | Combined state limit | Comparison deadline |
| --- | ---: | ---: | ---: |
| Both GEOM sets, BorylXAT-DB, BDE | 5,000 | 10,000 | 5 s |
| tmQMg-Corrected, five-dataset comparison | 100,000 | 200,000 | 5 s |
| tmQMg-Corrected, standalone release defaults | 100,000 | 200,000 | 60 s |

## Aggregation

The frozen figure reports **matched structures divided by eligible structures** per dataset. Mismatches, missing graphs, timeouts, and inconclusive comparisons stay in the denominator. Report source exclusions alongside the match rate.

For parents with multiple eligible conformers, the general summarizer distinguishes three quantities.

| Metric | Calculation |
| --- | --- |
| Mean per-parent match rate (primary summary metric) | Calculate each parent’s conformer match fraction, then average across parents with equal weight. |
| Fraction of parents with all conformers matched | Parents with every eligible conformer matched divided by parents with an eligible conformer. |
| Per-conformer match rate | Matched conformers divided by eligible conformers, weighting every conformer equally. |

By default the summarizer reports completed runs. Use `--allow-partial` to inspect progress with the full eligible denominator and an incomplete flag. Pilot runs are labeled separately.
