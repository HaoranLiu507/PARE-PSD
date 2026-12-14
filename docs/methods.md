# Mathematics and interpretation

A is the reference, B the candidate. The score direction is fixed before analysis. Every difference is B minus A.

## Equal retention

For a requested fraction $q$, round $qN$ half up to $m$ using its decimal spelling. Require $1\le m<N$. For a score with $u$ pulses strictly above the threshold and $v$ pulses tied there, give each tied pulse weight $(m-u)/v$. Weights above and below are 1 and 0.

Let $c_i=w_{Bi}-w_{Ai}$. Both sets of weights sum to $m$, hence $\sum_i c_i=0$. The positive and negative exchange masses coincide.

$$
M=\tfrac12\sum_i |c_i|,\qquad \mathrm{PEF}=M/m,\qquad \mathrm{REB}=[-M,M].
$$

PEF measures the fraction of retained pulse equivalents exchanged in one direction. The maximum possible PEF is $\min(1,(N-m)/m)$. At high retention, overlap is unavoidable.

For unknown binary neutron indicators $y_i$, the actual count change is $\sum_i y_i c_i$. Assigning neutrons to all positive or all negative entries attains either endpoint. These are finite-pool extrema. The interval need not contain only attainable values and has no confidence level. Per 10,000 entrants multiply both endpoints by $10000/N$.

For a supplied neutron count $k$, let $B_k(z)$ be the sums of the smallest and largest $k$ entries of $z$. Then the fixed-composition REB is $B_k(c)$. Divide by $k$ for efficiency change. Divide by $-(N-k)$ and reverse the endpoints for gamma leakage change.

## Joint REB and score ordering

Given coefficients $a_j$ for retention gates $m_j$, form $z_i=\sum_j a_j c_i(m_j)$. The joint REB has half-width $\sum_i |z_i|/2$. This cannot exceed $\sum_j |a_j| M_j$ by the triangle inequality. The fixed-composition result is $B_k(z)$. Weights $(-1,1)$ compare the replacement effect at the second gate against the first. All gates must refer to the same pulses.

Using ascending midranks and half credit for cross-class ties, the constant terms in the rank-sum expression for empirical AUC cancel. Therefore the sharp bounds on $\mathrm{AUC}_B-\mathrm{AUC}_A$ are

$$
\frac{B_k(r_B-r_A)}{k(N-k)}.
$$

A strictly increasing transformation preserves all ties and ordering. It leaves these decision metrics unchanged even if fitted peak shapes change. Floating-point rounding can introduce new ties, so retain score precision.

## Frozen gamma controls

C1 fixes the ascending order statistic at rank $\lceil (1-L)n_1\rceil$ for nominal leakage $L$. Only scores strictly above that threshold pass. Keep it fixed across C2 and the target.

Let $u$ denote the target acceptance-rate difference and $g_C$ the C2 gamma difference. Each equals the B-only probability minus the A-only probability for its cohort. For $J$ prespecified comparisons, each of the four discordance probabilities receives a two-sided Clopper–Pearson interval with error $\alpha/(4J)$. Subtract the opposite endpoints to obtain simultaneous intervals $[u^-,u^+]$ and $[g_C^-,g_C^+]$. The union bound does not require independent algorithms. It does require valid binomial sampling within each cohort. Repeated or temporally correlated events can violate this assumption.

Write $g$ for the target gamma difference and $p$ for the unknown neutron fraction. The net neutron gain per entrant is $G=u-(1-p)g$. Given a drift allowance $|g-g_C|\le\eta$, let $h_+=\min(1,\max(0,g_C^++\eta))$ and $h_-=\min(1,\max(0,-g_C^-+\eta))$.

Only discordant decisions can contribute. Let $b^+$ and $a^+$ denote upper confidence limits for B-only and A-only probabilities on the target. Since $|G|\le p$, the lower limit must also account for $G\ge u^--h_+(1-|G|)$. Solving on each side of zero gives

$$
\psi(z,h)=
\begin{cases}
(z-h)/(1-h) & z>h,\\
(z-h)/(1+h) & z\le h.
\end{cases}
$$

For an unrestricted neutron fraction in $[0,1]$, the reported interval is

$$
[\max(-a^+,\psi(u^-,h_+)),\ \min(b^+,-\psi(-u^+,h_-))].
$$

These bounds use all four simultaneous limits for the two target and two check probabilities. Their population counterparts are sharp for one gate under the contrast assumption. The sampling intervals can be conservative. The reported amounts are per 10,000 target entrants.

DTM is zero if this interval spans zero at zero drift. Otherwise it is $g_C^--u^+$ for a negative direction or $u^--g_C^+$ for a positive direction. Only an allowance strictly below DTM supports that sign. The sampling guarantee is conditional on the external drift assumption. Disjoint IDs do not prove independence, purity or transferability.

## Optional diagnostics

Pearson and Spearman correlations describe association. Constant columns yield undefined correlations. With `--shape`, each score is rescaled to unit range for a deterministic two-Gaussian fit. FOM divides the distance between the component means by the sum of fitted full widths at half maximum. RHM divides the valley height by the mean of two resolved peak heights in smoothed 64- and 96-bin histograms. Fits need at least 40 observations and eight distinct values. Unresolved fits remain undefined. None of these diagnostics selects a threshold or assigns a particle identity.
