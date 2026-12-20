# Checking the simulated concordance by integration

**Post-run diagnostic · 14 December 2026.** The [rehearsal](../reports/VALIDATION_REHEARSAL.md) produced wider intervals than the repeated test-cohort estimates suggested. To check the simulation benchmark independently, we can compute the population concordance of the **fixed** linear scores under the matched heavy-censoring generator. This calculation concerns simulated data only. It assumes the precise [generator](../src/oncopredict/simulation.py) and does not describe a patient population.

## 1. When is the pair comparable?

Let $X=LZ$ with $Z$ a two-dimensional standard Gaussian and

$$L=\begin{pmatrix}1&0\\0.7&\sqrt{0.51}\end{pmatrix},\quad
\eta=(0.9,-0.4)X,\quad \lambda=\exp(\eta).$$

For each person the event time has exponential rate $\lambda$ and the independent censoring time has rate $c$, fixed by the simulated calibration sample. In a pair the first of four exponential clocks is an event with probability

$$w=\frac{\lambda_1+\lambda_2}{\lambda_1+\lambda_2+2c}.$$

For example, integrate $\lambda_1\exp[-(\lambda_1+\lambda_2+2c)t]$ over positive time to get the probability of the first person's event coming first. Conditional on an event coming first, that event belongs to person 1 with probability $p=\lambda_1/(\lambda_1+\lambda_2)$. Ties in time have probability zero here.

## 2. When does a model rank the first person higher?

Write the fitted score as $s=b^\top X$ up to a constant. Divide its fitted coefficients by the **source** feature standard deviations to recover $b$. Centering cancels from the difference. Let $h=L^\top(0.9,-0.4)^\top$, $g=L^\top b$ and $\sigma=\lVert h\rVert$.

For two independent people form

$$M=\frac{\eta_1+\eta_2}{\sqrt{2}\sigma},\qquad
D=\frac{\eta_1-\eta_2}{\sqrt{2}\sigma}.$$

These are independent standard normals because they are jointly normal with unit variance and zero covariance. Project the standardized feature difference $(Z_1-Z_2)/\sqrt{2}$ onto the unit vector along $h$ and its perpendicular. Its first coordinate is $D$. The other is an independent standard normal. Conditional on $D=d$, the model puts person 1 first with probability

$$q(d)=\Phi\left(d\frac{g^\top h}{|g_1h_2-g_2h_1|}\right).$$

Here $\Phi$ is the standard normal distribution function. For parallel or antiparallel scores take the deterministic limit. A constant score earns half credit.

## 3. Average over comparable pairs

Let $u=\sigma D/\sqrt{2}$ and $m=\sigma M/\sqrt{2}$. Then $\eta_1=m+u$ and $\eta_2=m-u$, so

$$w=\frac{e^m\cosh u}{e^m\cosh u+c},\qquad
p q+(1-p)(1-q)=\tfrac12+\tanh u\,[q(D)-\tfrac12].$$

The population ratio of concordant to comparable pairs is therefore

$$C(b)=\frac{\mathbb{E}\{w[\tfrac12+\tanh u\,(q(D)-\tfrac12)]\}}{\mathbb{E}(w)}.$$

The weights matter because the fraction of observable pairs depends on the risks. Evaluate $C$ separately for each of the five fitted starts, then average the five concordances. Average coefficients would define a different score.

The [numerical routine](../src/oncopredict/rehearsal_math.py) integrates over $M$ with Gauss–Hermite quadrature and over $|D|$ with adaptive quadrature, truncated at ten standard deviations. It compares 32 and 64 nodes for the first integral. Its tests include zero scores, orthogonal directions, sign reversal and positive scaling. The [rehearsal report](../reports/VALIDATION_REHEARSAL.md) compares this independently calculated value with the original simulation estimate.

## Limits

The expression depends on the specified Gaussian features, proportional hazards and independent exponential censoring. Selective censoring, sampling by outcome, changing hazards, measurement error or a different data distribution would require a new derivation. The calculation checks the population difference for the already fitted synthetic models. It cannot explain by itself why the bootstrap intervals were wide or establish that the same behaviour holds for independently trained models.
