# Expression Analysis Toolkit (SECB3203 Assignment 2)

## Group

- Group ID: G03
- Members: Nur Syafiqah binti Abdul Malek (A24CS0167), Guo Kexin (X26EC0009), Nur Athirah binti Abasa (A24CS0158), Abdul Rasyid bin Abd Ghani (A24CS0030)

## What this project does

This toolkit cleans dirty gene-expression tables using five fixed rules: standardising sample IDs and condition labels, converting gene columns to numeric, deduplicating repeated samples by fewest missing values, dropping negative values and invalid conditions, and filling remaining missing values with each gene's median. It wraps the cleaned table in a validated `ExpressionDataset` object that checks inputs in its constructor, copies data in and out, and never modifies its internal table. The pipeline merges sample metadata, summarises groups, normalises a count matrix with NumPy (CPM, log2, z-score), filters low-count genes, ranks genes by log2 fold change and Welch's t-statistic (NumPy only), and writes six CSV files to `results/`.

## Set up

```bash
python -m venv .venv
# Windows PowerShell:
.venv\Scripts\Activate.ps1
# macOS / Linux:
# source .venv/bin/activate
pip install -r requirements.txt
```

## Run

Run the full pipeline with:

```bash
python src/a2_expression.py data results
```

This prints the cleaning log and gene filter count, and writes six files to `results/`:

- `results/cleaned_expression.csv` — the cleaned expression table
- `results/group_summary.csv` — mean, sample standard deviation (`ddof=1`), and count per gene grouped by `condition`
- `results/group_summary_batch.csv` — mean, sample standard deviation (`ddof=1`), and count per gene grouped by `batch` (merged with `sample_metadata.csv`)
- `results/ranking_expression.csv` — top genes ranked by `|t_stat|` from the cleaned expression table
- `results/ranking_counts.csv` — top genes ranked by `|t_stat|` from the filtered counts matrix after `cpm()` and `log2()`
- `results/counts_zscore.csv` — z-score normalised counts (`ddof=0`) after filtering, CPM, and log2 transformation

## Test and lint

```bash
python -m pytest
ruff check src
```

## Our parameters

Our pseudocount, min_cpm, min_samples and top_n are defined in data/params.json:

- pseudocount: 2.0
- min_cpm: 10000
- min_samples: 6
- top_n: 7

They are read by main() and passed to the methods; they are not typed directly into the methods.

## Design

`ExpressionDataset` never changes its data because it validates inputs in its constructor, stores a deep copy of the table, and returns copies from `table`, `cleaning_log`, and `matrix()` so external edits cannot mutate the object. The transformation methods `cpm()`, `log2()`, `zscore()`, and `filter_genes()` each return a new `ExpressionDataset` and leave the original unchanged. NumPy handles vectorised matrix operations (`cpm`, `log2`, `zscore`, `filter_genes`, and Welch's t-statistic in `rank_genes`) without loops over values, while pandas handles table cleaning, metadata merging, `groupby` summaries, and CSV export.

## Results and interpretation

See [docs/interpretation.md](docs/interpretation.md) for the full analysis.
The top gene in the filtered counts ranking is `gene_12`
(log2 fold change = 1.6579, Welch t = 30.8746), which shows higher treated
expression in these synthetic data; this ranking is not a significance claim.

## Limitations

- **Synthetic teaching data only:** All tables in `data/` are synthetic coursework data, not real experimental results, so no biological or causal claims can be made.
- **Small sample size:** The counts matrix has only 4 control samples (`S01`–`S04`) and 4 treated samples (`S05`–`S08`), so group means and fold changes are less stable and represent weak evidence on their own.
- **No p-values or multiple-testing correction:** Rankings use log2 fold change and Welch's t-statistic only; no p-values or false-discovery-rate (FDR) corrections are computed.

## Who did what

| Member | Main contributions | Commits |
|---|---|---|
| Nur Syafiqah binti Abdul Malek (A24CS0167) | Coordinated the group, implemented data cleaning and the ExpressionDataset class (T1), and contributed to testing and code quality | 8 |
| Guo Kexin (X26EC0009) | Implemented `rank_genes()`; added ranking tests; wrote `docs/interpretation.md` and contribution notes | 3 |
| Nur Athirah binti Abasa (A24CS0158) | Implemented `with_metadata()`, `group_summary()`, `to_csv()` and `export_ranking()`; wrote tests for them in `tests/test_a2_expression.py`; maintained `AI_USE_LOG.md`; ran `ruff check src` | 10 |
| Abdul Rasyid bin Abd Ghani (A24CS0030) | Implemented `counts_to_dataset()`, `cpm()`, `log2()`, `zscore()` and `filter_genes()`; added unit tests for normalisation, filtering, and immutability in `tests/test_a2_expression.py`; drafted and completed `README.md` sections | 5 |

## AI use

See [AI_USE_LOG.md](AI_USE_LOG.md): AI was used to assist with code implementations (such as normalisation, filtering, and tests) and README drafting, and every suggestion was verified by running `python -m pytest` and `ruff check src`.