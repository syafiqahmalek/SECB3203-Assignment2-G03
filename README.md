# Expression Analysis Toolkit (SECB3203 Assignment 2)

> Replace the text in this template. The README must let a stranger install, run and test the
> project with the exact commands below. All data are synthetic teaching data, not experimental data.

## Group

- Group ID: G03
- Members: <full name (matric)>, Nur Athirah Abasa (A24CS0158), Abdul Rasyid Bin Abd Gani (A24CS0030)

## What this project does

<Three or four sentences: what the toolkit cleans, what ExpressionDataset guarantees, what the pipeline writes.>

## Set up

```
python -m venv .venv
<activate command for your system>
pip install -r requirements.txt
```

## Run

<Write the exact command. The course command is: python src/a2_expression.py data results>
<List the files that appear in results/ and say what each one contains.>

## Test and lint

```
python -m pytest
ruff check src
```

## Our parameters

Our pseudocount, min_cpm, min_samples and top_n are in data/params.json (<write the values here>).
They are read by main() and passed to the methods; they are not typed into the methods.

## Design

<Two or three sentences: why ExpressionDataset never changes its data, which methods return a new object, and
which parts use NumPy and which use pandas.>

## Results and interpretation

See [docs/interpretation.md](docs/interpretation.md) for the full analysis.
The top gene in the filtered counts ranking is `gene_12`
(log2 fold change = 1.6579, Welch t = 30.8746), which shows higher treated
expression in these synthetic data; this ranking is not a significance claim.

## Limitations

<At least two honest limitations, for example: four samples per group, synthetic data, no p-values.>

## Who did what

| Member | Main contributions | Commits |
|---|---|---|
| Guo Kexin (X26EC0009) | Implemented `rank_genes()`; added ranking tests; wrote `docs/interpretation.md` and contribution notes | 1 |
| Nur Athirah binti Abasa (A24CS0158) | Implemented `with_metadata()`, `group_summary()`, `to_csv()` and `export_ranking()`; wrote tests for them in `tests/test_a2_expression.py`; maintained `AI_USE_LOG.md`; ran `ruff check src` | <number> |
|Abdul Rasyid bin Abd Ghani (A24CS0030)|Implemented counts_to_dataset(), cpm(), log2(), zscore() and filter_genes(); added unit tests for normalisation, filtering, and immutability in tests/test_a2_expression.py; drafted and completed README.md sections | <number> |
## AI use

<One sentence: see AI_USE_LOG.md. Say what AI was used for and how you checked it.>
-AI was used to assist with code implementations (such as normalisation, filtering, and tests) and every suggestion was verified by running python -m pytest
-