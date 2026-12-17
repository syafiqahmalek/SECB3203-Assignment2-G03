# Interpretation - Expression Analysis Toolkit

Group ID: G03

## 1. What the cleaning did

The cleaning log is `rows_in=41`, `rows_out=39`, `duplicates_removed=1`,
`invalid_removed=1` and `missing_filled=3`. A repeated S01 row was removed,
S28 was removed because it had a negative gene_A value, and the three missing
gene values were filled with their gene medians. Median filling could change
the results most because it changes three observed values and may pull them
towards the overall centre. This can also reduce within-group variance, which
directly affects the denominator of the Welch t-statistic.

## 2. The cleaned expression table

`gene_D` differs most between the conditions. Its treated mean is 7.8905,
its control mean is 3.4528, and the difference is
7.8905 - 3.4528 = +4.4377. The batches are not balanced: B1 has 13 treated
and 6 control samples, B2 has 5 of each, and B3 has 3 treated and 7 control
samples. I would next compare treated-minus-control differences within each
batch and fit batch as a covariate, because the imbalance between batch and
condition may otherwise be confused with a treatment effect.

## 3. The counts pipeline

With `min_cpm=10000` and `min_samples=6`, 20 genes were present before the
filter and 18 remained afterwards; `gene_06` and `gene_14` were removed.
Filtering low-count genes is useful because small counts produce noisy CPM and
log2 values, so a small absolute change can create a misleadingly large ratio.
The top three genes are:

| Rank | Gene | log2_fold_change | t_stat |
|---:|---|---:|---:|
| 1 | gene_12 | 1.6579 | 30.8746 |
| 2 | gene_11 | -0.1874 | -8.3359 |
| 3 | gene_09 | -0.1619 | -6.0857 |

In this dataset, `gene_12` has both the largest absolute t-statistic and the
largest absolute log2 fold change. The two measures can differ because a
t-statistic divides the mean difference by its estimated standard error:
`gene_11`, for example, has a modest fold change but a large absolute t because
its values are relatively consistent, while `gene_19` has a larger absolute
fold change of 0.2245 but a smaller absolute t of 4.4288.

## 4. A large fold change with few samples

`gene_12` has a log2 fold change of 1.6579, corresponding to approximately a
3.16-fold ratio on the log2 scale, so its treated and control values are
well separated in these four-plus-four synthetic samples. It does not prove
that the same large effect would occur in a real population or in an
independent experiment. A mean of four values is sensitive to one unusual
sample, and the variance estimate is uncertain because it is based on only
three degrees of freedom per group. The Welch t-statistic adds information
about consistency by expressing the difference relative to the estimated
standard error, but this toolkit does not calculate a p-value or correct for
testing many genes, so a large t is still a ranking statistic rather than a
significance claim. A next study should use more independent biological
replicates, check batch and outliers, and use a validated differential
expression workflow that reports p-values and false-discovery-rate corrections
before experimental validation of the candidate.

## 5. Two tables, two answers

The cleaned expression table has 21 treated and 18 control samples, compared
with only four samples per group in the counts table. More samples make the
means and variance estimates less sensitive to a single observation, so the
descriptive ranking from the cleaned expression table is generally more stable
and deserves more confidence than the four-sample counts ranking. The counts
ranking should therefore be treated as exploratory. Neither sample size can
remove bias from median filling or the imbalanced batches, and both datasets
are synthetic, so neither ranking should be treated as proof of a biological
effect.

## 6. Limits of this work

The data are synthetic, the counts analysis has only four samples per group,
and the cleaned expression batches are imbalanced across conditions. The
method does not provide p-values or a multiple-testing correction, and the
CPM threshold, pseudocount and median-filling choice can change the ranking.
The data contain gene identifiers without protein measurements or a mapping to
protein abundance, so these results cannot establish protein-level changes.
A reviewer should not conclude that the top genes are validated diagnostic or
therapeutic biomarkers, are statistically significant differentially expressed
genes, or are causal drivers of a disease.
