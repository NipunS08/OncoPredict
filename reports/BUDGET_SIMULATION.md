# How much ranking performance changes at 60% review

**Synthetic cohorts only.** [Step 4 protocol](../docs/budget_protocol.md) · [Development study](BUDGET.md) · [Simulation mechanisms](simulation.md)

Each setting uses 200 independent draws and 2,000 fresh test subjects per test population per draw. All strategies share a training pool, an initial 20% random prefix, the held-out test population and one full-review model. We review 26 of 42 or 36 of 60 people, rounding up. Each record costs one even when censored.

## Paired change from full review

Entries show mean C at 60% minus C at 100% ± one Monte Carlo standard error (MCSE). Higher values favor partial review. Full C is the mean strict concordance of the shared reference model. The null setting has no predictive signal. Matching chance-level full review does not demonstrate practical usefulness.

| Setting, training → test | n | Full C | Random | Coverage | Farthest first | Order |
|---|---:|---:|---:|---:|---:|---:|
| null | 42 | 0.5007 | +0.0007 ± 0.0007 | -0.0006 ± 0.0005 | -0.0008 ± 0.0005 | +0.0001 ± 0.0005 |
| null | 60 | 0.4985 | -0.0002 ± 0.0007 | +0.0006 ± 0.0007 | +0.0007 ± 0.0007 | +0.0004 ± 0.0006 |
| linear | 42 | 0.6498 | -0.0099 ± 0.0034 | -0.0037 ± 0.0024 | -0.0048 ± 0.0025 | -0.0019 ± 0.0014 |
| linear | 60 | 0.6497 | -0.0100 ± 0.0029 | -0.0034 ± 0.0018 | -0.0012 ± 0.0017 | -0.0026 ± 0.0014 |
| heavy | 42 | 0.6487 | -0.0161 ± 0.0038 | -0.0073 ± 0.0030 | -0.0046 ± 0.0035 | -0.0072 ± 0.0034 |
| heavy | 60 | 0.6564 | -0.0070 ± 0.0018 | -0.0081 ± 0.0031 | -0.0040 ± 0.0024 | -0.0059 ± 0.0024 |
| rare | 42 | 0.6420 | -0.0116 ± 0.0030 | -0.0044 ± 0.0014 | -0.0047 ± 0.0016 | -0.0025 ± 0.0012 |
| rare | 60 | 0.6470 | -0.0119 ± 0.0029 | -0.0052 ± 0.0018 | -0.0030 ± 0.0010 | -0.0045 ± 0.0013 |
| selective | 42 | 0.6235 | -0.0109 ± 0.0027 | -0.0089 ± 0.0027 | -0.0084 ± 0.0022 | -0.0062 ± 0.0024 |
| selective | 60 | 0.6229 | -0.0049 ± 0.0029 | -0.0023 ± 0.0019 | +0.0020 ± 0.0019 | -0.0013 ± 0.0015 |
| crossing | 42 | 0.5879 | -0.0181 ± 0.0042 | -0.0066 ± 0.0034 | -0.0030 ± 0.0039 | -0.0039 ± 0.0028 |
| crossing | 60 | 0.6011 | -0.0173 ± 0.0042 | -0.0070 ± 0.0029 | -0.0058 ± 0.0030 | +0.0015 ± 0.0023 |
| enrichment source → source | 42 | 0.6409 | -0.0260 ± 0.0053 † | -0.0070 ± 0.0036 | -0.0046 ± 0.0029 | -0.0052 ± 0.0028 |
| enrichment source → selected | 42 | 0.6189 | -0.0226 ± 0.0045 | -0.0054 ± 0.0030 | -0.0038 ± 0.0026 | -0.0048 ± 0.0024 |
| enrichment selected → source | 42 | 0.6467 | -0.0161 ± 0.0037 | -0.0098 ± 0.0027 | -0.0078 ± 0.0026 | -0.0084 ± 0.0022 |
| enrichment selected → selected | 42 | 0.6247 | -0.0136 ± 0.0032 | -0.0088 ± 0.0023 | -0.0068 ± 0.0022 | -0.0076 ± 0.0020 |
| enrichment source → source | 60 | 0.6514 | -0.0148 ± 0.0043 | -0.0060 ± 0.0033 | -0.0087 ± 0.0037 | -0.0045 ± 0.0019 |
| enrichment source → selected | 60 | 0.6302 | -0.0128 ± 0.0036 | -0.0056 ± 0.0027 | -0.0074 ± 0.0030 | -0.0039 ± 0.0016 |
| enrichment selected → source | 60 | 0.6519 | -0.0105 ± 0.0032 | -0.0042 ± 0.0023 | -0.0032 ± 0.0023 | -0.0004 ± 0.0019 |
| enrichment selected → selected | 60 | 0.6314 | -0.0085 ± 0.0026 | -0.0027 ± 0.0019 | -0.0024 ± 0.0019 | -0.0003 ± 0.0016 |

## Does selection help at the same cost?

| Setting, training → test | n | Coverage − random | Farthest first − random | Order − random | Order − coverage |
|---|---:|---:|---:|---:|---:|
| null | 42 | -0.0013 ± 0.0008 | -0.0015 ± 0.0008 | -0.0006 ± 0.0008 | +0.0008 ± 0.0006 |
| null | 60 | +0.0008 ± 0.0007 | +0.0009 ± 0.0007 | +0.0006 ± 0.0007 | -0.0002 ± 0.0005 |
| linear | 42 | +0.0063 ± 0.0036 | +0.0051 ± 0.0039 | +0.0080 ± 0.0035 | +0.0018 ± 0.0022 |
| linear | 60 | +0.0066 ± 0.0028 | +0.0088 ± 0.0027 | +0.0074 ± 0.0027 | +0.0007 ± 0.0014 |
| heavy | 42 | +0.0087 ± 0.0040 | +0.0115 ± 0.0047 | +0.0088 ± 0.0040 | +0.0001 ± 0.0024 |
| heavy | 60 | -0.0011 ± 0.0033 | +0.0030 ± 0.0026 | +0.0011 ± 0.0027 | +0.0022 ± 0.0023 |
| rare | 42 | +0.0072 ± 0.0030 | +0.0069 ± 0.0032 | +0.0090 ± 0.0032 | +0.0018 ± 0.0018 |
| rare | 60 | +0.0067 ± 0.0027 | +0.0089 ± 0.0030 | +0.0074 ± 0.0030 | +0.0007 ± 0.0017 |
| selective | 42 | +0.0020 ± 0.0033 | +0.0025 ± 0.0033 | +0.0046 ± 0.0032 | +0.0026 ± 0.0031 |
| selective | 60 | +0.0025 ± 0.0025 | +0.0069 ± 0.0025 | +0.0036 ± 0.0025 | +0.0011 ± 0.0016 |
| crossing | 42 | +0.0115 ± 0.0046 | +0.0152 ± 0.0048 | +0.0142 ± 0.0041 | +0.0027 ± 0.0035 |
| crossing | 60 | +0.0103 ± 0.0045 | +0.0115 ± 0.0050 | +0.0188 ± 0.0046 | +0.0085 ± 0.0030 |
| enrichment source → source | 42 | +0.0190 ± 0.0052 † | +0.0213 ± 0.0055 † | +0.0207 ± 0.0051 † | +0.0018 ± 0.0025 |
| enrichment source → selected | 42 | +0.0172 ± 0.0044 | +0.0189 ± 0.0047 | +0.0179 ± 0.0044 | +0.0006 ± 0.0021 |
| enrichment selected → source | 42 | +0.0063 ± 0.0040 | +0.0083 ± 0.0038 | +0.0077 ± 0.0037 | +0.0014 ± 0.0021 |
| enrichment selected → selected | 42 | +0.0048 ± 0.0034 | +0.0068 ± 0.0033 | +0.0059 ± 0.0032 | +0.0012 ± 0.0018 |
| enrichment source → source | 60 | +0.0088 ± 0.0041 | +0.0061 ± 0.0045 | +0.0102 ± 0.0041 | +0.0015 ± 0.0028 |
| enrichment source → selected | 60 | +0.0071 ± 0.0034 | +0.0053 ± 0.0037 | +0.0088 ± 0.0034 | +0.0017 ± 0.0022 |
| enrichment selected → source | 60 | +0.0063 ± 0.0034 | +0.0073 ± 0.0038 | +0.0101 ± 0.0036 | +0.0038 ± 0.0020 |
| enrichment selected → selected | 60 | +0.0058 ± 0.0028 | +0.0061 ± 0.0031 | +0.0082 ± 0.0029 | +0.0025 ± 0.0017 |

MCSE equals the sample SD of paired differences divided by the square root of the number of draws. 4 of 160 contrasts exceeded the 0.005 target. The dagger (†) marks these contrasts. The largest MCSE was 0.00550. This measures simulation precision conditional on the generator. It does not quantify clinical uncertainty.

## Frequency of a loss greater than 0.02

Each entry is the share of individual draws for which full C exceeded partial C by more than 0.02. This descriptive threshold has no clinical validation. A small average difference can coexist with frequent large losses. These rates cannot establish noninferiority or real-world savings.

| Setting, training → test | n | Random | Coverage | Farthest first | Order |
|---|---:|---:|---:|---:|---:|
| null | 42 | 2.0% | 2.5% | 2.5% | 1.5% |
| null | 60 | 2.5% | 3.5% | 3.5% | 2.0% |
| linear | 42 | 20.0% | 9.5% | 9.5% | 8.5% |
| linear | 60 | 16.0% | 11.0% | 7.0% | 10.5% |
| heavy | 42 | 24.5% | 15.5% | 14.5% | 17.5% |
| heavy | 60 | 15.5% | 11.0% | 8.0% | 8.0% |
| rare | 42 | 14.0% | 8.5% | 9.0% | 6.5% |
| rare | 60 | 12.5% | 6.0% | 5.0% | 5.5% |
| selective | 42 | 25.0% | 17.0% | 16.5% | 17.0% |
| selective | 60 | 16.0% | 9.0% | 5.5% | 9.0% |
| crossing | 42 | 34.5% | 25.0% | 20.5% | 16.5% |
| crossing | 60 | 28.0% | 18.0% | 19.0% | 10.5% |
| enrichment source → source | 42 | 32.5% | 17.5% | 17.0% | 19.0% |
| enrichment source → selected | 42 | 30.5% | 17.0% | 14.5% | 17.5% |
| enrichment selected → source | 42 | 22.5% | 16.0% | 15.5% | 13.5% |
| enrichment selected → selected | 42 | 19.5% | 13.5% | 12.5% | 13.0% |
| enrichment source → source | 60 | 21.0% | 8.5% | 13.5% | 10.0% |
| enrichment source → selected | 60 | 19.0% | 8.0% | 12.5% | 10.0% |
| enrichment selected → source | 60 | 17.5% | 7.5% | 7.0% | 6.0% |
| enrichment selected → selected | 60 | 15.5% | 6.0% | 7.5% | 4.5% |

## Fit failures and adaptive fallback

A failed model assigns constant risk and remains in all summaries. Fit columns are failure rates per draw. The last column counts order-policy reviews reverting to coverage divided by the reviews after the initial prefix through 60%. Uniform coverage fallback can reduce the difference between the two strategies.

| Setting, training → test | n | Censored train / test | Full | Random | Coverage | Farthest first | Order | Order fallback |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| null | 42 | 50.1% / 50.1% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 22.8% |
| null | 60 | 50.3% / 50.2% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 7.6% |
| linear | 42 | 50.6% / 50.2% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 24.5% |
| linear | 60 | 48.9% / 50.2% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 5.8% |
| heavy | 42 | 69.9% / 69.7% | 0.0% | 0.0% | 1.0% | 0.5% | 1.0% | 58.6% |
| heavy | 60 | 69.6% / 69.7% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 33.2% |
| rare | 42 | 50.1% / 50.3% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 17.7% |
| rare | 60 | 50.6% / 50.3% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 5.9% |
| selective | 42 | 50.1% / 49.7% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 20.7% |
| selective | 60 | 50.2% / 49.9% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 7.1% |
| crossing | 42 | 49.2% / 50.1% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 19.7% |
| crossing | 60 | 50.6% / 50.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 7.6% |
| enrichment source → source | 42 | 69.3% / 70.0% | 0.0% | 1.0% | 0.5% | 0.5% | 0.5% | 59.3% |
| enrichment source → selected | 42 | 69.3% / 52.9% | 0.0% | 1.0% | 0.5% | 0.5% | 0.5% | 59.3% |
| enrichment selected → source | 42 | 53.1% / 70.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 24.9% |
| enrichment selected → selected | 42 | 53.1% / 52.9% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 24.9% |
| enrichment source → source | 60 | 70.6% / 69.9% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 34.5% |
| enrichment source → selected | 60 | 70.6% / 52.9% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 34.5% |
| enrichment selected → source | 60 | 52.7% / 69.9% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 8.8% |
| enrichment selected → selected | 60 | 52.7% / 52.9% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 8.8% |

## Design and reproduction

The moderate linear, null, rare, selective and crossing settings target 50% censoring. Heavy censoring and the enrichment source target 70%. In enrichment, selection retains observed events and samples censored observations with probability 51/106. Each training population is scored on both independent test populations. The two training pools share the same test draws, so four combinations within one repetition are correlated. The rare setting changes both a measured feature and underlying risk in a 5% subgroup. Selective censoring shares an unobserved risk factor with the event clock.

Two synthetic predictors are scaled in the training pool. The fixed ridge Cox model uses the same canonical patient order for every fit. Adaptive batches contain up to two people and cannot cross the 40% or 60% boundary. The model sees paid outcomes only. A separate full fit uses all training records. Each earlier observed event is compared only with strictly later observations and risk ties earn half credit.

Seed 43055, stream family 4. [Per-draw CSV](../runs/budget/simulation.csv) · [Summary and hashes](../runs/budget/simulation.json). Rebuild with `PYTHONPATH=src .venv/bin/python -m oncopredict.budget_simulation --workers 4`. Replace `--workers 4` with `--verify` for offline verification.
