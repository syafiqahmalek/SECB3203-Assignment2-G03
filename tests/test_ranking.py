import numpy as np
import pandas as pd
import pytest

from a2_expression import ExpressionDataset


def tiny_table():
    return pd.DataFrame(
        {
            "sample": ["C1", "C2", "T1", "T2"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_A": [1.0, 2.0, 3.0, 4.0],
            "gene_B": [4.0, 3.0, 2.0, 9.0],
        }
    )


def test_rank_genes_hand_checked_welch_t_and_fold_change():
    result = ExpressionDataset(tiny_table()).rank_genes()

    assert list(result.columns) == [
        "rank",
        "gene",
        "mean_treated",
        "mean_control",
        "log2_fold_change",
        "t_stat",
    ]
    assert result.loc[0, "gene"] == "gene_A"

    expected_t = (3.5 - 1.5) / np.sqrt(0.5 / 2 + 0.5 / 2)
    np.testing.assert_allclose(
        result.loc[
            0,
            [
                "mean_treated",
                "mean_control",
                "log2_fold_change",
                "t_stat",
            ],
        ].to_numpy(dtype=float),
        [3.5, 1.5, np.log2(3.5 / 1.5), expected_t],
    )


def test_rank_genes_orders_by_absolute_t_and_honors_top_n():
    table = pd.DataFrame(
        {
            "sample": ["C1", "C2", "T1", "T2"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_positive": [1.0, 2.0, 2.0, 3.0],
            "gene_negative": [4.0, 3.0, 1.0, 2.0],
        }
    )

    result = ExpressionDataset(table).rank_genes(top_n=1)

    assert result["gene"].tolist() == ["gene_negative"]
    assert result["rank"].tolist() == [1]


def test_rank_genes_breaks_zero_denominator_ties_by_gene_name():
    table = pd.DataFrame(
        {
            "sample": ["C1", "C2", "T1", "T2"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_Z": [1.0, 1.0, 3.0, 3.0],
            "gene_A": [1.0, 1.0, 3.0, 3.0],
        }
    )

    result = ExpressionDataset(table).rank_genes()

    assert result["gene"].tolist() == ["gene_A", "gene_Z"]
    assert np.all(result["t_stat"].to_numpy() == 0.0)


def test_rank_genes_log2_scale_uses_difference():
    table = pd.DataFrame(
        {
            "sample": ["C1", "C2", "T1", "T2"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_A": [-2.0, -3.0, -0.5, -1.0],
        }
    )

    result = ExpressionDataset(table, scale="log2").rank_genes()

    assert result.loc[0, "log2_fold_change"] == pytest.approx(1.75)


def test_rank_genes_rejects_invalid_inputs():
    with pytest.raises(ValueError):
        ExpressionDataset(tiny_table()).rank_genes(0)
    with pytest.raises(ValueError):
        ExpressionDataset(tiny_table().iloc[:3]).rank_genes()
    with pytest.raises(ValueError):
        ExpressionDataset(tiny_table(), scale="zscore").rank_genes()

    nonpositive = tiny_table()
    nonpositive["gene_A"] = [0.0, 0.0, 3.0, 4.0]
    with pytest.raises(ValueError):
        ExpressionDataset(nonpositive).rank_genes()
