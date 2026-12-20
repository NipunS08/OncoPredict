# Step 11 · Does prioritizing underrepresented pairs improve record selection?

**Focused literature review · 15 December 2026**  
[Step 11 protocol](active_protocol.md) · [Step 8 derivation](ordering_derivation.md) · [Earlier survival methods](ordering_prior_art.md) · [Representation study](../reports/PRETRAINING.md)

**The defensible question is whether changing the weight of each ranking comparison improves which record gets reviewed next.** Selecting censored observations, learning uncertain orderings and measuring feature coverage all have direct precedents. This targeted search cannot establish priority for the exact rule.

## Closest peer-reviewed precedents

| Study | Implication for OncoPredict |
|---|---|
| [Hüttel et al., C-BALD, ECML PKDD 2025](https://doi.org/10.1007/978-3-032-05981-9_3) · [Methods, §2.1](https://ecmlpkdd-storage.s3.eu-central-1.amazonaws.com/preprints/2025/research/preprint_ecml_pkdd_2025_research_161.pdf) | Both observed value and censoring status are unknown before a query. C-BALD targets information about model parameters. Step 11 asks how learning one duration and status might clarify many uncertain rankings. The query format itself is established. |
| [Konstantinou, Biedermann & Kimber, 2014](https://www3.stat.sinica.edu.tw/sstest/oldpdf/A24n121.pdf) · [Yu, Bi & Tresp, ICML 2006](https://www.dbs.ifi.lmu.de/~tresp/papers/icml2006_actv.pdf) | The first study incorporates censoring into local optimal designs for exponential regression. The second reduces average predictive variance over a target set. Freezing Step 11's weights during one choice gives a weighted V-optimal design criterion over *differences* between training profiles. |
| [Ailon, NeurIPS 2011](https://proceedings.neurips.cc/paper/2011/file/81448138f5f163ccdba4acc69819f280-Paper.pdf) · [Letham et al., AISTATS 2022, Eq. 8](https://proceedings.mlr.press/v151/letham22a/letham22a.pdf#page=4) · [Bickford Smith et al., AISTATS 2023](https://proceedings.mlr.press/v206/bickfordsmith23a.html) | Ailon buys pairwise preferences directly. GlobalMI considers entropy reduction across threshold indicators. EPIG focuses on information about predictions. Here the threshold is zero for each latent log-rate difference. A first-order approximation to individual sign information cannot establish the joint information in a ranking or the resulting concordance gain. |
| [Wei, Iyer & Bilmes, ICML 2015](https://proceedings.mlr.press/v37/wei15.html) · [Bae, Noh & Sutherland, ECCV 2024, Eq. 4](https://www.ecva.net/papers/eccv_2024/papers_ECCV/papers/11051.pdf#page=5) | FASS combines uncertainty filtering with representative subset selection. Generalized coverage averages each profile's maximum kernel similarity to a labelled point. Step 11 uses the uncovered fraction of each profile to reweight the rankings that matter at the next decision. |

## Related preprint

[Parsaee et al., 2025](https://arxiv.org/abs/2510.12144) study budgeted follow-up when a lower bound on event time may already be known. Step 11 opens one previously unseen historical record per payment. A censored duration still costs one review, and later follow-up cannot be purchased.

## What the proposed change can and cannot do

[Step 8](../reports/ORDERING.md) combined a candidate's information score with its own marginal coverage gain. Step 11 moves coverage **inside the sum over pairs**. Let $r_a=1-\max_{\ell\in L}K(a,\ell)$ for the reviewed set $L$. Let $U_{i,ab}$ be the symmetric approximate information gain from reviewing $i$ about pair $(a,b)$, including observability estimated from paid outcomes. Up to a common normalization,

$$
\sum_{a<b}\frac{r_a+r_b}{2}U_{i,ab}
=\frac12\sum_a r_a\sum_{b\ne a}U_{i,ab}.
$$

Thus a query may be valuable for clarifying comparisons involving a poorly represented profile even when that profile belongs to someone else. Equal positive deficits merely rescale all information scores, leaving the ranking unchanged apart from numerical ties and the coverage fallback. A noisy outlier can also receive extra weight.

The [policy comparisons](active_protocol.md#proposed-change-and-comparators) hold the representation, predictor, review cost and starting records fixed. The `sign_only` control removes the deficits. The `product` control applies coverage at the candidate level. The `static` control tests how much geometry alone can achieve without decisions informed by reviewed outcomes. A gain over random review alone cannot isolate the contribution of reweighting. Any conclusion here remains specific to simulated data.
