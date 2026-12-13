# MolGR algorithm architecture

[Explanation](../README.md#explanation) · [简体中文](ALGORITHM_ARCHITECTURE.zh-CN.md)

MolGR reconstructs an RDKit molecule from XYZ, charge and spin multiplicity. For complexes, each metal assignment sets the remaining charge and unpaired-electron targets for the ligands. Metal-free inputs start at panel b.

[![Full MolGR architecture. Panel a shows the complete workflow. Panel b expands ligand search, with seed preparation in c and resonance search in d.](ALGORITHM_ARCHITECTURE.svg)](ALGORITHM_ARCHITECTURE.svg)

[Vector PDF](ALGORITHM_ARCHITECTURE.pdf) · [300 dpi PNG](ALGORITHM_ARCHITECTURE.png) · [Editable Draw.io file](ALGORITHM_ARCHITECTURE.drawio)

## Architecture overview

- **a · Metal scoring** — Metal states with the same ligand targets `(q, r)` share one search per layer. Score each metal–ligand combination before selecting the layer winner. [Scoring rules](search-rules.md#metal-candidate-scoring)
- **b · Layered search** — Each seed keeps all valid candidates from its first successful layer. The red retry path applies only if every layer fails for that seed. [Retry order](search-rules.md#resonance-recovery)
- **c · Ligand preparation** — Metal coordinates can break ties. If both carboxylate oxygens qualify, the one nearer the metal takes the negative charge. [Preparation rules](search-rules.md#ligand-preparation)
- **d · Resonance search** — Move electrons along conjugated bonds and remove duplicates. Rank only graphs satisfying the charge, unpaired-electron and local geometry constraints.

[Model and scope](../explanation/reconstruction-model.md) · [Search and ranking rules](search-rules.md) · [Backend validation](../development/backend-validation.md) · [Figure sources and generation](../assets/README.md#benchmark-and-algorithm-figures)
