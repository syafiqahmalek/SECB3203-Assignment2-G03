import numpy as np
import pandas as pd
import pytest

from a2_expression import ExpressionDataset, clean_expression, counts_to_dataset, export_ranking


def make_small_dataset():
    """4 samples, 2 genes, small numbers so every result can be checked by hand."""
    table = pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3", "S4"],
            "gene_A": [1.0, 3.0, 5.0, 9.0],
            "gene_B": [10.0, 20.0, 30.0, 50.0],
            "condition": ["control", "control", "treated", "treated"],
        }
    )
    return ExpressionDataset(table)


def make_metadata():
    """Metadata in a different order from the dataset, plus one extra sample (S9)."""
    return pd.DataFrame(
        {
            "sample": ["S4", "S3", "S9", "S2", "S1"],
            "batch": ["b2", "b1", "b1", "b2", "b1"],
            "patient_group": ["y", "x", "x", "y", "x"],
        }
    )


def test_with_metadata_keeps_dataset_order_and_adds_columns():
    merged = make_small_dataset().with_metadata(make_metadata())
    assert merged["sample"].tolist() == ["S1", "S2", "S3", "S4"]
    assert merged["batch"].tolist() == ["b1", "b2", "b1", "b2"]
    assert merged["patient_group"].tolist() == ["x", "y", "x", "y"]
    assert merged["gene_A"].tolist() == [1.0, 3.0, 5.0, 9.0]


def test_with_metadata_ignores_extra_metadata_rows():
    merged = make_small_dataset().with_metadata(make_metadata())
    assert len(merged) == 4
    assert "S9" not in merged["sample"].tolist()


def test_with_metadata_without_sample_column_raises():
    with pytest.raises(ValueError):
        make_small_dataset().with_metadata(make_metadata().rename(columns={"sample": "id"}))


def test_with_metadata_repeated_sample_raises():
    metadata = pd.concat([make_metadata(), make_metadata().iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError):
        make_small_dataset().with_metadata(metadata)


def test_with_metadata_missing_sample_raises():
    metadata = make_metadata()
    metadata = metadata[metadata["sample"] != "S2"]
    with pytest.raises(ValueError):
        make_small_dataset().with_metadata(metadata)


def test_with_metadata_does_not_modify_its_inputs():
    dataset, metadata = make_small_dataset(), make_metadata()
    table_before, metadata_before = dataset.table, metadata.copy()
    merged = dataset.with_metadata(metadata)
    merged.loc[0, "gene_A"] = 999.0  
    pd.testing.assert_frame_equal(dataset.table, table_before)
    pd.testing.assert_frame_equal(metadata, metadata_before)


def test_group_summary_by_condition_matches_hand_calculation():
    summary = make_small_dataset().group_summary("condition")
    assert summary["condition"].tolist() == ["control", "treated"]
    control, treated = summary.iloc[0], summary.iloc[1]

    assert control["gene_A_mean"] == pytest.approx(2.0)
    assert control["gene_A_std"] == pytest.approx(np.sqrt(2.0))
    assert treated["gene_A_mean"] == pytest.approx(7.0)
    assert treated["gene_A_std"] == pytest.approx(np.sqrt(8.0))

    assert control["gene_B_mean"] == pytest.approx(15.0)
    assert control["gene_B_std"] == pytest.approx(np.sqrt(50.0))
    assert treated["gene_B_mean"] == pytest.approx(40.0)
    assert treated["gene_B_std"] == pytest.approx(np.sqrt(200.0))
    assert summary["gene_A_count"].tolist() == [2, 2]
    assert summary["gene_B_count"].tolist() == [2, 2]


def test_group_summary_column_order():
    summary = make_small_dataset().group_summary("condition")
    assert summary.columns.tolist() == [
        "condition",
        "gene_A_mean", "gene_A_std", "gene_A_count",
        "gene_B_mean", "gene_B_std", "gene_B_count",
    ]


def test_group_summary_by_metadata_column_is_sorted():
    summary = make_small_dataset().group_summary("batch", make_metadata())
    assert summary["batch"].tolist() == ["b1", "b2"]

    assert summary["gene_A_mean"].tolist() == pytest.approx([3.0, 6.0])
    assert summary["gene_A_std"].tolist() == pytest.approx([np.sqrt(8.0), np.sqrt(18.0)])

    assert summary["gene_B_mean"].tolist() == pytest.approx([20.0, 35.0])
    assert summary["gene_B_count"].tolist() == [2, 2]


def test_group_summary_sorts_groups_not_first_appearance():
    metadata = make_metadata()
    metadata["patient_group"] = metadata["sample"].map(
        {"S1": "z", "S2": "a", "S3": "z", "S4": "a", "S9": "z"}
    )
    summary = make_small_dataset().group_summary("patient_group", metadata)
    assert summary["patient_group"].tolist() == ["a", "z"]  
    assert summary["gene_A_mean"].tolist() == pytest.approx([6.0, 3.0])


def test_group_summary_unknown_group_column_raises():
    dataset = make_small_dataset()
    with pytest.raises(ValueError):
        dataset.group_summary("batch")  
    with pytest.raises(ValueError):
        dataset.group_summary("colour", make_metadata())  


def test_group_summary_group_of_one_has_nan_std_and_count_one():
    metadata = make_metadata()
    metadata["patient_group"] = metadata["sample"].map(
        {"S1": "z", "S2": "y", "S3": "x", "S4": "y", "S9": "x"}
    )
    summary = make_small_dataset().group_summary("patient_group", metadata)
    row = summary[summary["patient_group"] == "z"].iloc[0]  
    assert row["gene_A_count"] == 1
    assert np.isnan(row["gene_A_std"])
    assert row["gene_A_mean"] == pytest.approx(1.0)


def test_group_summary_does_not_modify_dataset_or_metadata():
    dataset, metadata = make_small_dataset(), make_metadata()
    table_before, metadata_before = dataset.table, metadata.copy()
    dataset.group_summary("batch", metadata)
    pd.testing.assert_frame_equal(dataset.table, table_before)
    pd.testing.assert_frame_equal(metadata, metadata_before)

def make_counts_df():
    """3 genes x 4 samples with a zero-variance gene (gene_03) and all-zero gene (gene_02)."""
    return pd.DataFrame(
        {
            "gene": ["gene_01", "gene_02", "gene_03"],
            "S01": [10, 0, 5],
            "S02": [30, 0, 5],
            "S03": [60, 0, 5],
            "S04": [0, 0, 5],
        }
    )


def test_counts_to_dataset_splits_conditions_and_validates():
    counts = make_counts_df()
    ds = counts_to_dataset(counts)

    assert ds.scale == "raw"
    assert ds.samples == ["S01", "S02", "S03", "S04"]
    assert ds.genes == ["gene_01", "gene_02", "gene_03"]
    assert ds.table["condition"].tolist() == ["control", "control", "treated", "treated"]

    with pytest.raises(ValueError):
        counts_to_dataset(counts.drop(columns="gene"))

    bad_names = counts.copy()
    bad_names.loc[0, "gene"] = "ACTB"
    with pytest.raises(ValueError):
        counts_to_dataset(bad_names)


def test_cpm_totals_and_errors():
    ds = counts_to_dataset(make_counts_df())
    cpm_ds = ds.cpm()

    assert cpm_ds.scale == "cpm"
    np.testing.assert_allclose(cpm_ds.matrix().sum(axis=0), np.full(4, 1_000_000.0))

    with pytest.raises(ValueError):
        cpm_ds.cpm()

    zero_sample = pd.DataFrame(
        {
            "gene": ["gene_01", "gene_02"],
            "S01": [10, 20],
            "S02": [0, 0],
        }
    )
    with pytest.raises(ValueError):
        counts_to_dataset(zero_sample).cpm()


def test_log2_values_and_errors():
    ds = counts_to_dataset(make_counts_df())
    log_ds = ds.cpm().log2(pseudocount=0.5)

    assert log_ds.scale == "log2"
    np.testing.assert_allclose(log_ds.matrix(), np.log2(ds.cpm().matrix() + 0.5))

    with pytest.raises(ValueError):
        ds.log2(pseudocount=0)
    with pytest.raises(ValueError):
        ds.log2(pseudocount=-1.0)
    with pytest.raises(ValueError):
        log_ds.log2()


def test_zscore_zero_variance_and_errors():
    ds = counts_to_dataset(make_counts_df())
    z_ds = ds.zscore()
    z_mat = z_ds.matrix()

    assert z_ds.scale == "zscore"
    np.testing.assert_allclose(z_mat.mean(axis=1), np.zeros(3), atol=1e-12)
    np.testing.assert_allclose(z_mat[1], np.zeros(4))
    np.testing.assert_allclose(z_mat[2], np.zeros(4))
    np.testing.assert_allclose(z_mat[0].std(ddof=0), 1.0)

    with pytest.raises(ValueError):
        z_ds.zscore()


def test_filter_genes_keeps_raw_order_and_errors():
    ds = counts_to_dataset(make_counts_df())
    kept = ds.filter_genes(min_cpm=100_000, min_samples=3)

    assert kept.scale == "raw"
    assert kept.genes == ["gene_01", "gene_03"]
    np.testing.assert_allclose(kept.matrix(), ds.matrix()[[0, 2], :])

    with pytest.raises(ValueError):
        ds.filter_genes(min_cpm=100_000, min_samples=0)
    with pytest.raises(ValueError):
        ds.filter_genes(min_cpm=100_000, min_samples=5)
    with pytest.raises(ValueError):
        ds.filter_genes(min_cpm=2_000_000, min_samples=1)
    with pytest.raises(ValueError):
        ds.cpm().filter_genes(min_cpm=100_000, min_samples=1)


def test_normalisation_and_filter_do_not_modify_original():
    ds = counts_to_dataset(make_counts_df())
    original_matrix = ds.matrix().copy()
    original_genes = list(ds.genes)

    _ = ds.cpm()
    _ = ds.log2(0.5)
    _ = ds.zscore()
    _ = ds.filter_genes(min_cpm=100_000, min_samples=3)

    assert ds.scale == "raw"
    assert ds.genes == original_genes
    np.testing.assert_allclose(ds.matrix(), original_matrix)


def _csv_dataset_m2():
    table = pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3", "S4"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_A": [1.0, 2.0, 3.0, 4.0],
            "gene_B": [4.0, 3.0, 2.0, 9.0],
        }
    )
    return ExpressionDataset(table)


def test_to_csv_writes_table_without_index_and_creates_folders(tmp_path):
    target = tmp_path / "new_folder" / "deeper" / "table.csv"
    returned = _csv_dataset_m2().to_csv(target)
    assert returned == target and target.exists()
    written = pd.read_csv(target)
    assert written.columns.tolist() == ["sample", "condition", "gene_A", "gene_B"]
    assert len(written) == 4
    assert written["gene_B"].tolist() == [4.0, 3.0, 2.0, 9.0]


def test_export_ranking_rounds_and_has_no_index_column(tmp_path):
    ranking = pd.DataFrame(
        {"rank": [1, 2], "gene": ["gene_B", "gene_A"], "t_stat": [3.14159265, -1.23456789]}
    )
    before = ranking.copy()
    target = tmp_path / "out" / "ranking.csv"
    returned = export_ranking(ranking, target, decimals=2)
    assert returned == target
    written = pd.read_csv(target)
    assert written.columns.tolist() == ["rank", "gene", "t_stat"]
    assert written["t_stat"].tolist() == [3.14, -1.23]
    assert written["gene"].tolist() == ["gene_B", "gene_A"]
    pd.testing.assert_frame_equal(ranking, before)  