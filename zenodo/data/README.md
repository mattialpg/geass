# NP Atlas data underlying manuscript statistics

Input: `input/NPAtlas_filtered.csv`, a previously filtered and standardised
NP Atlas dataset. The manuscript identifies NP Atlas v2024_09 and a final
analysis population of 36,387 structures. Confirm this number against
the supplied file before final deposit. Upstream NP Atlas raw downloads
are not duplicated here.

Archived derived results are in `processed/NPA_fragmentation/`:

- `NPA_fragments.parquet`: fragmentation results in table form.
- `NPA_fragments_map4.csv`: annotation/similarity results.
- `NPA_nodes.csv`: unit-level node information used for coverage statistics.
- `NPA_graphs_map4.jsonl`: archived graph data in the **legacy** analysis
  format; this is not the new Geass JSONL result schema.

`../analysis/NPA_visualisation/NPA_npclassifier.csv` supplies the stored
NPClassifier pathway-level analysis data.

Derived records are retained independently of the current package version
because a fresh run with modified reaction rules or annotation resources
may not reproduce the historical numbers exactly.
