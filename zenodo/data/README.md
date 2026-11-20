# Data used for manuscript reproduction

The retained filtered NP Atlas input is `input/NPAtlas_filtered.csv`
(36,387 molecules). Fragmentation and annotation summaries are derived
from the archived `processed/NPA_fragmentation/` files:

- `NPA_fragments_map4.csv`: per-molecule fragment identities, MAP4
  similarity scores and annotation status. Main input to the NP Atlas
  notebook.
- `NPA_fragments.parquet`: earlier tabular fragmentation output.
- `NPA_nodes.csv`: unit-level annotation and fingerprint results.
- `NPA_graphs_map4.jsonl`: graphs in the **historical**, not current,
  Geass result-JSONL schema.
- `processed/NPA_npclassifier.csv`: stored pathway-class assignments
  (originally generated using NPClassifier).

The preserved `NPA_fragments_map4.csv` implies 22,160 fragmented molecules,
which differs from the final manuscript's count of 24,872. Do not describe
these data as fully matching the article until the underlying analysis is
reconciled. The archive deliberately retains original outputs unchanged.
