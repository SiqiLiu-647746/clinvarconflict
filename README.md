# clinvarconflict

Score historical ClinVar classification conflict with the frozen BIO215 model.

## Install

Use R 4.5 or later. After the repository is public, install from GitHub:

```r
install.packages("remotes")
remotes::install_github("SiqiLiu-647746/clinvarconflict")
```

## Predict

```r
library(clinvarconflict)
variants <- data.frame(
  AF_ESP = 0, AF_EXAC = 0.0001, AF_TGP = 0,
  Consequence = "missense_variant", IMPACT = "MODERATE"
)
predict_conflict(variants)
predict_conflict_prob(variants)
head(example_variants())
```

Supply all five columns. Frequency values are fractions in [0, 1]. IMPACT
uses HIGH, MODERATE, LOW or MODIFIER. Cells may be missing and extra fields
are ignored. The first function returns a factor in input order, with levels
Non-conflicting and Conflicting. The second returns model scores. The
decision threshold is 0.266514360904694.

## Performance and scope

The five-input XGBoost model was fitted on 52,137 historical variants.
On the locked test of 13,035 variants from held-out genes, AUPRC was 0.469
(95% grouped bootstrap interval 0.392 to 0.535), AUROC was 0.721,
precision was 0.453, recall was 0.560 and F1 was 0.501. The test
positive fraction was 0.252. See inst/extdata/test_metrics.csv.

The dataset contains historical multi-submitter GRCh37 records.
Some missing population frequencies were encoded upstream as zero.
The model describes historical conflict and has research and teaching uses.
See the [dataset card](https://www.kaggle.com/dsv/1030915)
and [pinned source pipeline](https://github.com/arvkevi/clinvar-kaggle/tree/81d173e715d0844ab3a3172138baddfbc3b7c566).
