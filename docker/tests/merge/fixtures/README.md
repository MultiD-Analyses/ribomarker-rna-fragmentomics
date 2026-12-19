# Fixtures of the merge tests (release 0.4.1)

Three real run folders of level A (synthetic reads, paired-end), made in 2026-12 by the developers' test runs:

| folder | samples | test run |
|---|---|---|
| `b1/levelA_pe` | S1, S2 | `A_pe_b1` |
| `b2/levelA_pe` | S3, S4 | `A_pe_b2` |
| `all/levelA_pe` | S1, S2, S3, S4 | `A_pe_all` |

All three carry the same run id (`levelA_pe`), as the test runs give them. The tests rename copies where they need distinct ids.

Trimmed to keep them small (about 570 KB):

- no per-sample files (`alignments/`, `bedgraph*/`, `trimmed/`, logs, the HTML report);
- `qc/qc_metrics.json` keeps only `schema_version`, `run_id`, `mode`, `pipeline_version`, `provenance` and `warnings`;
- `qc/run_config.yaml` removed (merge reads `run_config.yaml` in the run folder);
- **a stand-in `prov.reference_build`** (`{"build": "test-fixture", ...}`) added to `qc_metrics.json`. Level A's mini
  references have no MANIFEST, and merge refuses batches without one (M6). The stand-in lets the tests reach the
  other rules; it identifies no real reference build;
- the absolute paths in `run_config.yaml` and `levelA_pe-trimstats.csv` begin with `/data/project/` in place of
  the folder on the developer's computer (merge compares them only between batches, never opens them).

Everything else is as the pipeline wrote it, including the `1981.0`-style lengths of the batches.
