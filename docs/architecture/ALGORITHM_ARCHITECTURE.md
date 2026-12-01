# MolGR algorithm architecture

[Explanation](../README.md#explanation) · [简体中文](ALGORITHM_ARCHITECTURE.zh-CN.md)

MolGR reconstructs an RDKit molecule from XYZ coordinates, total charge, and spin multiplicity. For metal-free inputs it searches the molecular graph directly. For a metal complex it first tries electronic states for the metals. Each assignment sets the ligand charge and unpaired-electron targets. MolGR then compares the resulting metal–ligand combinations.

[![Full MolGR architecture. Panel a shows the complete workflow. Panel b expands ligand search, with seed preparation in c and resonance search in d.](ALGORITHM_ARCHITECTURE.svg)](ALGORITHM_ARCHITECTURE.svg)

[Vector PDF](ALGORITHM_ARCHITECTURE.pdf) · [300 dpi PNG](ALGORITHM_ARCHITECTURE.png) · [Editable Draw.io file](ALGORITHM_ARCHITECTURE.drawio)

## Architecture overview

- **a · Which metal state wins?** Within a layer, metal assignments with the same ligand targets `(q, r)` share one ligand search. Each assignment is still scored with its ligand candidates. Selection follows scoring of the whole layer. [Metal candidate scoring](search-rules.md#metal-candidate-scoring)
- **b · When does the search stop?** Each ligand seed keeps every valid candidate from its first successful layer. The red retry path runs only if all primary layers are empty. Other seeds continue independently. [Recovery order](search-rules.md#resonance-recovery)
- **c · The amber step in b.** Ligand preparation can still use the metal coordinates. When two carboxylate oxygens tie on the chemical criteria and satisfy the geometry checks, the oxygen closer to the metal receives the negative charge. [Ligand preparation](search-rules.md#ligand-preparation)
- **d · The blue step in b.** Moving electrons along conjugated bonds explores alternative bond orders and charge assignments. After deduplication, candidates must satisfy the charge, unpaired-electron, and local geometry checks to enter ranking.

[Model and scope](../explanation/reconstruction-model.md) · [Search and ranking rules](search-rules.md) · [Backend validation](../development/backend-validation.md) · [Figure sources and generation](../assets/README.md#benchmark-and-algorithm-figures)
