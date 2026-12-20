# Step 19 · Understanding the small-data experiment

[Protocol](hybrid_protocol.md) · [Results](../reports/HYBRID.md) · [Network implementation](../src/oncopredict/hybrid_net.py) · [Step 18 loss derivation](ranking_sources.md)

## Why the comparisons matter

Suppose a review budget buys 38 records. Some records end with an event and others end before an event can be observed. A censored record can still provide a comparison with an earlier event, but cannot establish its own rank against records observed for longer. Dividing a small set again for validation can leave few known comparisons on either side. A neural model must learn from those same observations as the linear model.

[Riley and colleagues (2019)](https://onlinelibrary.wiley.com/doi/10.1002/sim.7992) discuss the relationship between model complexity, signal and the number of events in time-to-event regression. Their analysis motivates reporting event support. It gives no universal number of events per neural weight. In this study a 40-parameter network could still be too flexible, and an 80-parameter network could behave almost linearly under a large penalty.

### Why split simulations before choosing an architecture?

A score on a finite collection of validation draws is noisy. Searching over architectures can favour a method that happened to do well on those draws. [Cawley and Talbot (2010)](https://jmlr.org/papers/v11/cawley10a.html) analyze this form of selection bias. We used 100 independent draws to choose one method and another 400 to evaluate the frozen choice. Within each evaluation draw the 12 settings share simulated subjects and random streams. We average those settings before computing a standard error.

The development stage had access to complete **synthetic** event times on its own validation profiles. A development team with only censored clinical outcomes would lack this information. The simulation comparison estimates the performance of this particular selected rule under the chosen generator, conditional on the completed search. It leaves the variability of the selection procedure across new development studies unmeasured.

## What changes during fitting?

**Weight penalty.** The common ranking loss averages the logistic loss across valid comparators for each eligible event, then across events. For weight matrices $W_1,\ldots,W_L$ and final vector $v$ the optimized objective is

$$
L_{\rm rank}+\frac{\lambda}{2}\left(\sum_{\ell=1}^L\|W_\ell\|_F^2+\|v\|_2^2\right).
$$

Changing $\lambda$ from 0.02 to 0.10 multiplies the penalty gradient at fixed weights by five. The two fits use identical measurements, events and initialization. This is a penalty inside the Adam objective. It differs from applying a separate multiplicative decay after each update. The result only compares these two strengths under the specified schedule.

**Width and depth.** The original model maps eight component scores to eight hidden units, then to one risk score. A smaller model removes four units. The two-layer alternative has $8\times4+4+4\times4+4+4=60$ trainable parameters, including hidden biases. Its additional nonlinear transformation offers flexibility and adds an optimization problem. Comparisons of width and depth change parameter count too.

**Dropout.** [Srivastava and colleagues (2014)](https://jmlr.org/papers/v15/srivastava14a.html) describe randomly masking hidden units during training. We draw $M\sim\mathrm{Bernoulli}(0.8)$ independently for each hidden activation within a fit and pass $Mh/0.8$ to the output. Conditional on $h$, the expected activation is $h$. Evaluation uses the unchanged hidden activation. This expectation does not guarantee that the loss or ordering will be preserved. The 20% rate is an experimental choice.

**Early stopping.** [Prechelt (1998)](https://page.mi.fu-berlin.de/prechelt/Biblio/stop_neurnetw98.pdf) compared multiple rules for stopping based on validation error. In our 38-review example, 28 paid records are used for internal training and 10 for validation. After updates 8, 16, 24, 32, 40 and 48, we evaluate unpenalized ranking loss on the internal validation set. If the first four losses were 0.70, 0.66, 0.68 and 0.67, patience would expire at 32 and we would take the 16-step fit trained on **all 38**. The values in this illustration are hypothetical. The vectorized implementation can compute later checkpoints, but the rule cannot use them once patience expires. Without a usable split the comparator uses the full 48 steps. This tests a way of choosing the number of updates. It gives no evidence of runtime savings.

**Residual fitting.** A frozen linear score $x^\top\hat\beta$ is added to the deep network $g_\theta(x)$ during fitting and evaluation. In the loss for an earlier event $i$ and later record $j$, the argument of the softplus becomes

$$
(x_j-x_i)^\top\hat\beta + g_\theta(x_j)-g_\theta(x_i).
$$

The offset changes the gradient experienced by the network. The same paid outcomes estimate the offset and train the correction. The [partially linear Cox model of Zhong, Mueller and Wang (2022)](https://www.imstat.org/publications/aos/aos_50_3/aos_50_3.pdf#page=17) is prior work on combining a linear term and a neural component. Our two-stage, same-input pairwise procedure does not inherit its inferential guarantees. Comparing the hybrid with the deep network measures the effect of including a fitted Cox term. Comparing the hybrid with Cox alone measures whether adding the neural correction helped.

**Ensemble.** [Lakshminarayanan, Pritzel and Blundell (2017)](https://proceedings.neurips.cc/paper/2017/hash/9ef2ed4b7fd2c810847ffa5fa85bce38-Abstract.html) studied ensembles of neural networks for predictive uncertainty. Here three networks start independently and train on the same records. Their raw scores are averaged before ranking. A member with a larger score scale can have greater influence. We use the ensemble as a ranking comparison only. Disagreement between members supplies no calibrated interval for an individual's event probability.

## Reading the exploratory reversal count

This calculation was added **after inspecting the primary results**. At 38 reviews, compare Cox and the residual model on every pair of complete test times. With strict rankings, each reversal either fixes a Cox error or introduces one. If $D$ is the number of reversals, $P$ the number of pairs and $C_R-C_C$ the score difference, then

$$
F+E=D,\qquad F-E=P(C_R-C_C),\qquad
F=\frac{D+P(C_R-C_C)}{2}.
$$

Here $F$ counts corrections and $E$ counts new errors. For strict rankings Kendall's $\tau$ equals $(P-2D)/P$. The [separate recount](../src/oncopredict/hybrid_reversals.py) uses this identity on both risk orderings and checks each ordering against the true event times. Constant predictions receive half credit and change no orders. Other ties would stop this calculation. The implementation checks that the recovered counts match the complete-time scores.

The counts are pooled across equal-sized simulated tests. They reuse records and scenarios. They are descriptive and cannot be used as billions of independent observations for a significance test. The 400 paired draw means still determine the primary interval.
