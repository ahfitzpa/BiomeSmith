# Contributing

BiomeSmith is a modular Python package for preparing empirical biome recipes and read-simulator inputs. Code changes should remain concise, portable across Linux and HPC environments and free of unnecessary dependencies.

## Conventions

- Keep each module in `src/biomesmith/` focused on a single task with explicit inputs and outputs.
- Use noun names for variables and verb names for functions (`biome_lineage`, `study_count`, `fetch_filtered_studies`, `write_studies_tsv`), in line with PEP 8 `snake_case`.
- Pass file paths, thresholds, accessions and API keys through CLI flags, YAML recipes or environment variables (`.env`, gitignored) rather than hard-coding them.
- Stream large FASTA, TSV and XML files line by line rather than loading entire archives into memory.
- Add comments to explain biological assumptions, API quirks or edge cases rather than restating syntax.
- Validate inputs early and check HTTP responses (`raise_for_status()`) so failures are explicit.
- Keep large genomic files, caches and run outputs out of version control (see `.gitignore`). Any optional statistical or plotting scripts in R belong in `scripts/` using `data.table`, `ggplot2` and an explicit `set.seed()`.

## Checks before submitting

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
biomesmith validate recipes/examples/wastewater_influent.yaml
biomesmith validate recipes/examples/shellfish_digestive_tissue.yaml
```

Every module should carry fast offline unit tests using mocked transports or small fixtures rather than live network calls.
