"""Assignment 2 - expression analysis toolkit (synthetic teaching data only).

Clean a dirty expression table, wrap it in a validated ExpressionDataset, merge metadata,
summarise groups, normalise counts with NumPy and rank genes by log2 fold change and a
Welch t-statistic (NumPy only). Nothing here is a real experiment.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

GENE_PREFIX = "gene_"
CONDITIONS = ("control", "treated")
SCALES = ("raw", "cpm", "log2", "zscore")
SIGNED_SCALES = ("log2", "zscore")
CPM_FACTOR = 1_000_000
CLI_ARGUMENTS = 2


def gene_columns(df: pd.DataFrame) -> list[str]:
    """Names of the gene columns (they start with GENE_PREFIX), in table order."""
    return [
        column for column in df.columns
        if isinstance(column, str) and column.startswith(GENE_PREFIX)
    ]


def clean_expression(raw: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    """Return (cleaned copy, log). The input is never modified.

    Rules, in this order:
      1. sample ids: strip and upper-case; condition labels: strip and lower-case.
      2. gene columns are converted to numbers (text such as 'NA' becomes missing).
      3. a repeated sample id keeps the row with the fewest missing gene values
         (the first such row on a tie).
      4. rows with a negative gene value or a condition other than control or treated are dropped.
      5. remaining missing gene values are filled with that gene's median.
    Rows stay in file order. The log has the keys rows_in, rows_out, duplicates_removed,
    invalid_removed and missing_filled (all ints).
    """
    cleaned = raw.copy(deep=True)
    rows_in = len(cleaned)

    # 1. standardise sample IDs and condition labels
    cleaned["sample"] = (cleaned["sample"].astype("string").str.strip().str.upper())
    cleaned["condition"] = (cleaned["condition"].astype("string").str.strip().str.lower())

    # 2. convert gene columns to numeric values
    genes = gene_columns(cleaned)
    cleaned[genes] = cleaned[genes].apply(pd.to_numeric, errors="coerce")

    # 3. keep the row with the fewest missing gene values per sample
    missing_counts = cleaned[genes].isna().sum(axis=1)

    position_column = "_t1_original_position"
    while position_column in cleaned.columns:
        position_column += "_"

    missing_column = "_t1_missing_count"
    while missing_column in cleaned.columns or missing_column == position_column:
        missing_column += "_"

    cleaned[position_column] = np.arange(len(cleaned))
    cleaned[missing_column] = missing_counts.to_numpy()

    cleaned = cleaned.sort_values(
        [missing_column, position_column],
        kind="stable",
    )
    cleaned = cleaned.drop_duplicates(subset="sample", keep="first")
    cleaned = cleaned.sort_values(position_column, kind="stable")

    duplicates_removed = rows_in - len(cleaned)

    cleaned = cleaned.drop(columns=[missing_column, position_column])

    # 4. remove invalid conditions and rows with negative gene values
    invalid_rows = (~cleaned["condition"].isin(CONDITIONS)| cleaned[genes].lt(0).any(axis=1))
    invalid_removed = int(invalid_rows.sum())
    cleaned = cleaned.loc[~invalid_rows].copy()

    # 5. fill missing gene values with each gene's median
    missing_filled = int(cleaned[genes].isna().sum().sum())
    cleaned[genes] = cleaned[genes].fillna(cleaned[genes].median())

    cleaned = cleaned.reset_index(drop=True)

    log = {
        "rows_in": int(rows_in),
        "rows_out": int(len(cleaned)),
        "duplicates_removed": int(duplicates_removed),
        "invalid_removed": int(invalid_removed),
        "missing_filled": int(missing_filled),
    }

    return cleaned, log


class ExpressionDataset:
    """A validated samples x genes expression table. Instances are never changed after creation.

    The table has the columns sample, condition and at least one gene column. The constructor
    raises ValueError unless: both required columns exist, there is at least one sample and one
    gene column, sample ids are unique and not missing, every condition is control or treated,
    every gene column is numeric with no missing values, scale is one of SCALES, and gene values
    are not negative unless the scale is log2 or zscore. It raises TypeError if table is not a
    DataFrame. The table passed in is copied, never modified.
    """

    def __init__(
        self, table: pd.DataFrame, *, scale: str = "raw", cleaning_log: dict | None = None
    ):
        # check the input type
        if not isinstance(table, pd.DataFrame):
            raise TypeError("table must be a pandas DataFrame")

        # check that the required columns exist
        if "sample" not in table.columns:
            raise ValueError("table must contain a sample column")

        if "condition" not in table.columns:
            raise ValueError("table must contain a condition column")

        # check that there is at least one row
        if table.empty:
            raise ValueError("table must contain at least one sample")

        # find the gene columns
        genes = gene_columns(table)

        if not genes:
            raise ValueError("table must contain at least one gene column")

        # sample IDs must not be missing or repeated
        if table["sample"].isna().any():
            raise ValueError("sample IDs must not be missing")

        if table["sample"].astype("string").str.strip().eq("").any():
            raise ValueError("sample IDs must not be blank")

        if table["sample"].duplicated().any():
            raise ValueError("sample IDs must be unique")

        # every condition must be control or treated
        if not table["condition"].isin(CONDITIONS).all():
            raise ValueError("conditions must be 'control' or 'treated'")

        # every gene column must contain numeric, non missing values
        for gene in genes:
            if not pd.api.types.is_numeric_dtype(table[gene]):
                raise ValueError(f"{gene} must contain numeric values")

            if table[gene].isna().any():
                raise ValueError(f"{gene} must not contain missing values")

        # check scale
        if scale not in SCALES:
            raise ValueError(f"scale must be one of {SCALES}")

        # negative values not allowed for raw or CPM data
        if scale not in SIGNED_SCALES:
            if table[genes].lt(0).any().any():
                raise ValueError("gene values cannot be negative for this scale")

        # store copies so changes outside the object cannot affect it
        self._table = table.copy(deep=True)
        self._scale = scale
        self._log = (
            {} if cleaning_log is None else dict(cleaning_log)
        )

    @classmethod
    def from_raw(cls, raw: pd.DataFrame) -> "ExpressionDataset":
        """Clean a raw table with clean_expression and keep the cleaning log."""
        cleaned, log = clean_expression(raw)
        return cls(cleaned, scale="raw", cleaning_log=log)

    @property
    def table(self) -> pd.DataFrame:
        """A copy of the table, so callers cannot change the dataset by accident."""
        return self._table.copy(deep=True)

    @property
    def samples(self) -> list[str]:
        return self._table["sample"].astype(str).tolist()

    @property
    def genes(self) -> list[str]:
        return gene_columns(self._table)

    @property
    def scale(self) -> str:
        return self._scale

    @property
    def cleaning_log(self) -> dict:
        return self._log.copy()

    def __len__(self) -> int:
        return len(self._table)

    def __repr__(self) -> str:
        return (
            f"ExpressionDataset(samples={len(self)}, "
            f"genes={len(self.genes)}, scale='{self.scale}')"
        )

    def matrix(self) -> np.ndarray:
        """Float array with one row per gene and one column per sample (a copy)."""
        return self._table[self.genes].to_numpy(dtype=float).T.copy()

    def _rebuild(self, values: np.ndarray, scale: str) -> "ExpressionDataset":
        table = self.table
        table[self.genes] = values.T
        return ExpressionDataset(table, scale=scale, cleaning_log=self._log)

    def cpm(self) -> "ExpressionDataset":
        """Counts per million, per sample. Needs scale 'raw'; ValueError if a sample total is 0."""
        if self._scale != "raw":
            raise ValueError("cpm requires scale 'raw'")

        values = self.matrix()
        totals = values.sum(axis=0)
        if np.any(totals == 0):
            raise ValueError("sample total cannot be 0 for CPM normalisation")

        cpm_values = (values / totals) * CPM_FACTOR
        return self._rebuild(cpm_values, scale="cpm")

    def log2(self, pseudocount: float = 1.0) -> "ExpressionDataset":
        """log2(value + pseudocount). Needs scale 'raw' or 'cpm'; pseudocount must be > 0."""
        if self._scale not in ("raw", "cpm"):
            raise ValueError("log2 requires scale 'raw' or 'cpm'")
        if isinstance(pseudocount, bool) or pseudocount <= 0:
            raise ValueError("pseudocount must be > 0")

        log_values = np.log2(self.matrix() + pseudocount)
        return self._rebuild(log_values, scale="log2")

    def zscore(self) -> "ExpressionDataset":
        """Standardise each gene across samples (population std, ddof=0).

        A gene with zero variance becomes all 0.0. ValueError if already scale 'zscore'.
        """
        if self._scale == "zscore":
            raise ValueError("zscore cannot be applied to scale 'zscore'")

        values = self.matrix()
        mean = values.mean(axis=1, keepdims=True)
        std = values.std(axis=1, ddof=0, keepdims=True)
        safe_std = np.where(std == 0, 1.0, std)
        z_values = np.where(std == 0, 0.0, (values - mean) / safe_std)
        return self._rebuild(z_values, scale="zscore")

    def filter_genes(self, min_cpm: float, min_samples: int) -> "ExpressionDataset":
        """Keep genes with CPM >= min_cpm in at least min_samples samples (raw counts needed).

        The kept genes keep their original column order and their original (raw) values.

        Raises:
            ValueError: if min_samples is below 1 or above the number of samples, or no gene passes.
        """
        if self._scale != "raw":
            raise ValueError("filter_genes requires scale 'raw'")
        if (
            isinstance(min_samples, bool)
            or not isinstance(min_samples, (int, np.integer))
            or min_samples < 1
            or min_samples > len(self)
        ):
            raise ValueError(
                "min_samples must be an integer between 1 and the number of samples"
            )

        cpm_values = self.cpm().matrix()
        pass_counts = (cpm_values >= min_cpm).sum(axis=1)
        keep_mask = pass_counts >= min_samples
        kept_genes = [
            gene for gene, keep in zip(self.genes, keep_mask, strict=True) if keep
        ]
        if not kept_genes:
            raise ValueError("no gene passed the CPM filter")

        filtered_table = self.table[["sample", "condition", *kept_genes]]
        return ExpressionDataset(filtered_table, scale="raw", cleaning_log=self._log)

    def with_metadata(self, metadata: pd.DataFrame) -> pd.DataFrame:
        """Merge sample metadata onto the table (one row per sample on both sides).

        Extra metadata rows are ignored.

        Raises:
            ValueError: if metadata has no 'sample' column, repeats a sample id, or lacks a
                sample of the dataset.
        """
        if "sample" not in metadata.columns:
            raise ValueError("metadata must contain a sample column")

        if metadata["sample"].duplicated().any():
            raise ValueError("metadata repeats a sample id")

        if not set(self.samples) <= set(metadata["sample"]):
            raise ValueError("metadata lacks a sample of the dataset")

        return self.table.merge(
            metadata, on="sample", how="left", validate="one_to_one"
        )

    def group_summary(
        self, by: str = "condition", metadata: pd.DataFrame | None = None
    ) -> pd.DataFrame:
        """Mean, sample standard deviation (ddof=1) and count of every gene per group.

        One row per group (sorted), first column `by`, then <gene>_mean, <gene>_std, <gene>_count.
        If `by` is not a column of the table, metadata is merged first.

        Raises:
            ValueError: if `by` cannot be found.
        """
        table = self.table
        if by not in table.columns:
            if metadata is None:
                raise ValueError(f"'{by}' is not a column of the table")

            table = self.with_metadata(metadata)
            if by not in table.columns:
                raise ValueError(f"'{by}' was not found in the table or the metadata")

        grouped = table.groupby(by, sort=True)[self.genes]
        mean = grouped.mean()
        std = grouped.std(ddof=1)
        count = grouped.count()

        columns = {}
        for gene in self.genes:
            columns[f"{gene}_mean"] = mean[gene]
            columns[f"{gene}_std"] = std[gene]
            columns[f"{gene}_count"] = count[gene]

        return pd.DataFrame(columns, index=mean.index).reset_index()

    def rank_genes(self, top_n: int | None = None) -> pd.DataFrame:
        """Rank genes by |Welch t| (treated versus control), largest first, ties by gene name.

        Columns: rank (from 1), gene, mean_treated, mean_control, log2_fold_change, t_stat.
        t = (mean_t - mean_c) / sqrt(var_t / n_t + var_c / n_c) with var using ddof=1; t is 0.0
        when the denominator is 0. log2_fold_change is mean_t - mean_c when scale is 'log2',
        otherwise log2(mean_t / mean_c).

        Raises:
            ValueError: if scale is 'zscore', a group has fewer than 2 samples, top_n < 1,
                or a group mean is not positive when a ratio is needed.
        """
        if self.scale == "zscore":
            raise ValueError("rank_genes does not support z-scores")
        if top_n is not None and (
            isinstance(top_n, bool)
            or not isinstance(top_n, (int, np.integer))
            or top_n < 1
        ):
            raise ValueError("top_n must be a positive integer or None")

        table = self.table
        conditions = table["condition"].to_numpy()
        treated = conditions == "treated"
        control = conditions == "control"
        n_treated = int(treated.sum())
        n_control = int(control.sum())

        if n_treated < 2 or n_control < 2:
            raise ValueError("each condition needs at least two samples")

        values = self.matrix()
        treated_values = values[:, treated]
        control_values = values[:, control]
        mean_treated = treated_values.mean(axis=1)
        mean_control = control_values.mean(axis=1)

        if self.scale == "log2":
            log2_fold_change = mean_treated - mean_control
        else:
            if np.any(mean_treated <= 0) or np.any(mean_control <= 0):
                raise ValueError("group means must be positive for a ratio")
            log2_fold_change = np.log2(mean_treated / mean_control)

        var_treated = treated_values.var(axis=1, ddof=1)
        var_control = control_values.var(axis=1, ddof=1)
        denominator = np.sqrt(
            var_treated / n_treated + var_control / n_control
        )
        t_stat = np.zeros(len(self.genes), dtype=float)
        nonzero = denominator != 0
        t_stat[nonzero] = (
            mean_treated[nonzero] - mean_control[nonzero]
        ) / denominator[nonzero]

        ranking = pd.DataFrame(
            {
                "gene": self.genes,
                "mean_treated": mean_treated,
                "mean_control": mean_control,
                "log2_fold_change": log2_fold_change,
                "t_stat": t_stat,
            }
        )
        ranking["_abs_t"] = np.abs(ranking["t_stat"])
        ranking = ranking.sort_values(
            ["_abs_t", "gene"],
            ascending=[False, True],
            kind="mergesort",
        ).drop(columns="_abs_t")
        ranking.insert(0, "rank", np.arange(1, len(ranking) + 1))

        if top_n is not None:
            ranking = ranking.head(int(top_n))

        return ranking.reset_index(drop=True)

    def to_csv(self, path) -> Path:
        """Write the table to a CSV file (no index column); parent folders are created."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        self._table.to_csv(path, index=False)
        return path

def counts_to_dataset(counts: pd.DataFrame) -> ExpressionDataset:
    """Turn a genes x samples count table (first column 'gene') into a raw ExpressionDataset.

    The first half of the sample columns are 'control', the second half 'treated'.

    Raises:
        ValueError: if the 'gene' column is missing or a gene name does not start with GENE_PREFIX.
    """
    if "gene" not in counts.columns:
        raise ValueError("counts table must contain a 'gene' column")

    gene_names = counts["gene"].astype(str).tolist()
    if not all(name.startswith(GENE_PREFIX) for name in gene_names):
        raise ValueError(f"every gene name must start with '{GENE_PREFIX}'")

    sample_cols = [col for col in counts.columns if col != "gene"]
    half = len(sample_cols) // 2
    conditions = ["control"] * half + ["treated"] * (len(sample_cols) - half)

    values = counts[sample_cols].to_numpy(dtype=float).T
    table = pd.DataFrame(values, columns=gene_names)
    table.insert(0, "condition", conditions)
    table.insert(0, "sample", sample_cols)
    return ExpressionDataset(table, scale="raw")


def export_ranking(ranking: pd.DataFrame, path, decimals: int = 4) -> Path:
    """Write a ranking table to CSV: numbers rounded to `decimals`, no index, parents created."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ranking.round(decimals).to_csv(path, index=False)
    return path

def load_params(path) -> dict:
    """Read the group parameters (data/params.json) into a dict."""
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def main(argv: list[str] | None = None) -> int:
    """Command line: python src/a2_expression.py DATA_DIR OUT_DIR."""
    args = sys.argv[1:] if argv is None else argv
    if len(args) != CLI_ARGUMENTS:
        print("usage: python src/a2_expression.py data results")
        return 2
    data, out = Path(args[0]), Path(args[1])
    params = load_params(data / "params.json")

    dataset = ExpressionDataset.from_raw(pd.read_csv(data / "expression_raw.csv"))
    dataset.to_csv(out / "cleaned_expression.csv")
    metadata = pd.read_csv(data / "sample_metadata.csv")
    summary = dataset.group_summary("condition")
    summary.round(4).to_csv(out / "group_summary.csv", index=False)
    by_batch = dataset.group_summary("batch", metadata)
    by_batch.round(4).to_csv(out / "group_summary_batch.csv", index=False)
    export_ranking(dataset.rank_genes(params["top_n"]), out / "ranking_expression.csv")

    counts = counts_to_dataset(pd.read_csv(data / "counts_matrix.csv"))
    kept = counts.filter_genes(params["min_cpm"], params["min_samples"])
    logged = kept.cpm().log2(params["pseudocount"])
    export_ranking(logged.rank_genes(params["top_n"]), out / "ranking_counts.csv")
    logged.zscore().to_csv(out / "counts_zscore.csv")

    print("cleaning log:", dataset.cleaning_log)
    print(f"genes kept after the CPM filter: {len(kept.genes)} of {len(counts.genes)}")
    print(dataset)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
