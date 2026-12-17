import numpy as np
import pandas as pd
import pytest

from a2_expression import ExpressionDataset, clean_expression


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
    merged.loc[0, "gene_A"] = 999.0  # changing the result must not touch the dataset
    pd.testing.assert_frame_equal(dataset.table, table_before)
    pd.testing.assert_frame_equal(metadata, metadata_before)


def test_group_summary_by_condition_matches_hand_calculation():
    summary = make_small_dataset().group_summary("condition")
    assert summary["condition"].tolist() == ["control", "treated"]
    control, treated = summary.iloc[0], summary.iloc[1]
    # gene_A: control 1, 3 -> mean 2, var 2; treated 5, 9 -> mean 7, var 8
    assert control["gene_A_mean"] == pytest.approx(2.0)
    assert control["gene_A_std"] == pytest.approx(np.sqrt(2.0))
    assert treated["gene_A_mean"] == pytest.approx(7.0)
    assert treated["gene_A_std"] == pytest.approx(np.sqrt(8.0))
    # gene_B: control 10, 20 -> mean 15, var 50; treated 30, 50 -> mean 40, var 200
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
    # b1 = S1, S3: gene_A 1, 5 -> mean 3, var 8; b2 = S2, S4: gene_A 3, 9 -> mean 6, var 18
    assert summary["gene_A_mean"].tolist() == pytest.approx([3.0, 6.0])
    assert summary["gene_A_std"].tolist() == pytest.approx([np.sqrt(8.0), np.sqrt(18.0)])
    # gene_B b1: 10, 30 -> mean 20; b2: 20, 50 -> mean 35
    assert summary["gene_B_mean"].tolist() == pytest.approx([20.0, 35.0])
    assert summary["gene_B_count"].tolist() == [2, 2]


def test_group_summary_sorts_groups_not_first_appearance():
    metadata = make_metadata()
    metadata["patient_group"] = metadata["sample"].map(
        {"S1": "z", "S2": "a", "S3": "z", "S4": "a", "S9": "z"}
    )
    summary = make_small_dataset().group_summary("patient_group", metadata)
    assert summary["patient_group"].tolist() == ["a", "z"]  # not ['z', 'a']
    assert summary["gene_A_mean"].tolist() == pytest.approx([6.0, 3.0])


def test_group_summary_unknown_group_column_raises():
    dataset = make_small_dataset()
    with pytest.raises(ValueError):
        dataset.group_summary("batch")  # not in the table and no metadata given
    with pytest.raises(ValueError):
        dataset.group_summary("colour", make_metadata())  # not in the metadata either


def test_group_summary_group_of_one_has_nan_std_and_count_one():
    metadata = make_metadata()
    metadata["patient_group"] = metadata["sample"].map(
        {"S1": "z", "S2": "y", "S3": "x", "S4": "y", "S9": "x"}
    )
    summary = make_small_dataset().group_summary("patient_group", metadata)
    row = summary[summary["patient_group"] == "z"].iloc[0]  # S1 is alone in group z
    assert row["gene_A_count"] == 1
    assert np.isnan(row["gene_A_std"])
    assert row["gene_A_mean"] == pytest.approx(1.0)


def test_group_summary_does_not_modify_dataset_or_metadata():
    dataset, metadata = make_small_dataset(), make_metadata()
    table_before, metadata_before = dataset.table, metadata.copy()
    dataset.group_summary("batch", metadata)
    pd.testing.assert_frame_equal(dataset.table, table_before)
    pd.testing.assert_frame_equal(metadata, metadata_before)
