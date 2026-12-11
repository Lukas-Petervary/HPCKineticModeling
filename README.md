# FoAM Final Project: Job Surge and Recovery in an HPC Cluster

**Lukas Petervary** · December 2026

[Try the live demo!](https://lukas-petervary.github.io/HPCKineticModeling/)

## 1 Introduction

A high performance computing (HPC) cluster has $N$ nodes. Users submit jobs that wait in a queue until a scheduler assigns each one to an idle node (one job per node). A running job either finishes, freeing its node, or its node fails (thermal throttling, job corruption, scheduler timeout). A failed node is reset after a delay, and its job returns to the queue. We assume a well-mixed system: any queued job can go to any idle node.

Suppose jobs arrive at a baseline rate $\phi_0$ jobs/sec plus a surge of $\phi_1$ extra jobs/sec lasting $T$ seconds. What is the peak queue wait, and how long after the surge ends for the system to approach nominal job turnaround time (the recovery rate)? Here queue wait is estimated by $N_Q/D$, where $D$ is the dispatch rate defined below.

## 2 Species, Reactions, and Variables

Populations are treated as continuous, with time $t$ in seconds.

| Symbol | Meaning |
|---|---|
| $I$, $N_I(t)$ | Idle nodes |
| $B$, $N_B(t)$ | Busy nodes (each running one job) |
| $Q$, $N_Q(t)$ | Queued jobs |
| $F$, $N_F(t)$ | Failed nodes awaiting reset (each holds one job) |
| $N$ | Total nodes, $N = N_I + N_B + N_F$ (constant) |
| $\phi(t)$ | Job arrival rate (jobs/sec) |

```math
\phi(t) = \begin{cases}
    \phi_1 & t_s \le t \lt t_s+T \\
    \phi_0 & \text{otherwise}
\end{cases}
```

| # | Reaction | $\Delta(N_I,N_B,N_Q,N_F)$ | Process, per capita rate, aggregate rate |
|---|---|---|---|
| 0 | $\varnothing \to Q$ | $(0,0,1,0)$ | Job arrival. Aggregate rate $\phi(t)$. |
| 1 | $Q + I \to B$ | $(-1,1,-1,0)$ | Dispatch. Aggregate rate $D(N_Q,N_I)$, defined below. |
| 2 | $B \to I$ | $(1,-1,0,0)$ | Job completion. Per capita rate $1/\tau_C$, aggregate rate $N_B/\tau_C$. |
| 3 | $B \to F$ | $(0,-1,0,1)$ | Node failure. Per capita rate $1/\tau_F$, aggregate rate $N_B/\tau_F$. |
| 4 | $F \to I + Q$ | $(1,0,1,-1)$ | Reset and re-queue of the held job. Per capita rate $1/\tau_R$, aggregate rate $N_F/\tau_R$. |

The rate constants are defined as:

- $1/\tau_C$: rate of job completion, where $\tau_C$ is the average job time.
- $1/\tau_F$: rate of node failure, where $\tau_F$ is the average time until a busy node fails.
- $1/\tau_R$: rate of node reset, where $\tau_R$ is the average time to reset a failed node.
- $\beta$ (Version A, units 1/(job·node·sec)): larger $\beta$ means a more responsive scheduler. An idle node is given work at rate $\beta N_Q$, and a queued job finds a node at rate $\beta N_I$.
- $\tau_D$ (Version B, seconds): mean time for the scheduler to start a job on a node once both are available (the scheduling cycle time). A smaller $\tau_D$ means a faster scheduler.

Reaction 0 comes from users outside the cluster, so it does not depend on the state. Reactions 2–4 have one reactant, so each node acts independently with a constant per capita rate.

Reaction 1 has two possible forms depending on the state of the system during the influx of traffic. If the ratio of incoming jobs to idle nodes is small, then it is considered unsaturated. This is due to the idle nodes consuming the jobs upon queue near instantly. The job dispatch rate will be abstracted as $D$ and defined as:

- **Unsaturated (Version A).** If an idle node finds queued jobs at a rate proportional to the queue size, its per capita rate is $\beta N_Q$. The aggregate rate is $D = \beta N_Q N_I$. This is the law of mass action, and it is reasonable when the queue is not much longer than the number of idle nodes.
- **Saturated (Version B).** A scheduler can start at most one job per node per scheduling cycle, and it cannot start more jobs than there are idle nodes or queued jobs. Each cycle takes mean time $\tau_D$, so

$$
D = \frac{1}{\tau_D}\min(N_Q, N_I).
$$

Version A makes more sense if the idle nodes independently look for queued jobs. Version B makes more sense if there is a fast scheduler that knows where the idle nodes are and quickly moves the queued jobs to them without there having to be some "search." Having the scheduler check every $\tau_D$ yields a finite rate.

## 3 Kinetic Model

$$
\begin{aligned}
\frac{dN_I}{dt} &= -D + \frac{1}{\tau_C}N_B + \frac{1}{\tau_R}N_F, & N_I(0) &= N - B_0,\\
\frac{dN_B}{dt} &= D - \frac{1}{\tau_C}N_B - \frac{1}{\tau_F}N_B, & N_B(0) &= B_0,\\
\frac{dN_Q}{dt} &= \phi(t) - D + \frac{1}{\tau_R}N_F, & N_Q(0) &= Q_0,\\
\frac{dN_F}{dt} &= \frac{1}{\tau_F}N_B - \frac{1}{\tau_R}N_F, & N_F(0) &= 0.
\end{aligned}
$$

## 4 Data-Free Modeling

This section covers a ground-truth model, a strong prior and a weak prior on three uncertain parameters, and the trajectories a data-free scientist would predict under each.

### 4.1 Ground truth

The ground-truth ("omniscient") model uses the values in Table 1.

| Parameter | Value | Meaning |
|---|---|---|
| $\tau_C$ | 5 sec | Average job time |
| $\tau_F$ | 7 sec | Average time until a busy node fails |
| $\tau_R$ | 0.5 sec | Average time to reset a failed node |
| $\tau_D$ | 0.5 sec | Scheduling cycle time (Version B) |
| $\beta$ | 5 | Version A scheduler responsivity (not used) |
| $N$ | 100 | Total nodes |
| $\phi_0$ | 5 jobs/sec | Baseline arrival rate |
| $\phi_1$ | 20 jobs/sec | Arrival rate during the surge |
| $t_s$ | 40 sec | Surge start time |
| $T$ | 20 sec | Surge duration |
| $(N_I,N_B,N_F,N_Q)(0)$ | $(100,0,0,0)$ | Initial condition: $B_0=F_0=Q_0=0$ |

*Table 1: Ground-truth parameters and initial conditions.*

The model is simulated on $0 \le t \le 100$ seconds (Figure 1). This interval contains 40 seconds of nominal operation, the 20-second surge, and 40 seconds of recovery, so all three phases are visible. The initial transient (all nodes idle) settles to the nominal state within about 20 seconds. At $t_s = 40$ the idle pool is drained within about 8 seconds, the busy count saturates near 80, and the queue then grows roughly linearly to 61.4 jobs at $t = 60$. After the surge ends the queue empties within a few seconds, and the node counts relax back to their nominal values over the remaining interval.

![Figure 1: Ground-truth simulation](figures/fig1_ground_truth.png)

*Figure 1: Ground-truth simulation. Dashed red lines mark the start ($t=40$) and end ($t=60$) of the surge.*

### 4.2 Strong prior

Three parameters are treated as uncertain: the surge arrival rate $\phi_1$, the mean time to failure $\tau_F$, and the mean reset time $\tau_R$. Each gets an independent log-normal prior,

$$
\theta_i \sim \mathrm{LogNormal}\!\left(\ln\theta_i^{\text{truth}},\ \sigma^2\right),\qquad \theta_i \in \{\phi_1, \tau_F, \tau_R\},
$$

so each prior is supported only on positive values and has its median at the ground truth. The strong prior uses $\sigma_{\text{strong}} = 0.05$ (roughly 5% uncertainty). All other parameters and the initial conditions are known. Table 2 gives the resulting 5%–95% prior intervals.

| Parameter | Truth (prior median) | Strong prior, $\sigma=0.05$ | Weak prior, $\sigma=1.0$ |
|---|---|---|---|
| $\phi_1$ | 20 | [18.4, 21.7] | [3.9, 103.6] |
| $\tau_F$ | 7 | [6.4, 7.6] | [1.4, 36.3] |
| $\tau_R$ | 0.5 | [0.46, 0.54] | [0.10, 2.6] |

*Table 2: 5%–95% prior intervals (median $\times\, e^{\pm 1.645\sigma}$).*

### 4.3 Predictions of the data-free scientist with the strong prior

Figure 2 shows 500 trajectories simulated from parameter draws of the strong prior. The Idle, Busy, and Failed bands stay close to the truth throughout. The Queued band is noticeably wider, since the queue accumulates the effect of an error in $\phi_1$ over the whole surge.

![Figure 2: Strong-prior data-free predictions](figures/fig2_strong_prior.png)

*Figure 2: Strong-prior data-free predictions. Thin lines: 50 of the 500 prior draws; dashed: median draw; black: ground truth.*

### 4.4 Weak prior

The weak prior uses the same three parameters and the same log-normal family (so negative rates are impossible), but with $\sigma_{\text{weak}} = 1.0$. Extremely large values remain possible with small probability (Table 2). The data-free predictions under this prior are shown in Figure 3. The trajectories fan out over the whole interval after the surge begins, and the queue reaches thousands of jobs in some draws, so the predictions are essentially useless.

![Figure 3: Weak-prior data-free predictions](figures/fig3_weak_prior.png)

*Figure 3: Weak-prior data-free predictions. Same conventions as Figure 2.*

Table 3 compares the two priors at the surge peak, $t = t_s + T = 60$.

| State | Truth | Strong 5% | Strong 95% | Strong within 20% | Weak 5% | Weak 95% | Weak within 20% |
|---|---|---|---|---|---|---|---|
| Idle | 13.8 | 13.5 | 14.2 | 100% | 10.1 | 78.6 | 34% |
| Busy | 80.5 | 79.5 | 81.3 | 100% | 19.1 | 87.5 | 54% |
| Failed | 5.7 | 5.2 | 6.5 | 99% | 0.4 | 30.3 | 12% |
| Queued | 61.4 | 36.8 | 92.8 | 56% | 3.4 | 1607.9 | 3% |

*Table 3: Prior predictions at $t=60$: 5% and 95% quantiles of 500 draws, and the share of draws within 20% of the truth.*

The strong and weak priors differ in only one way: the log-normal spread on the three uncertain parameters ($\phi_1$, $\tau_F$, $\tau_R$) is $\sigma = 0.05$ for the strong prior and $\sigma = 1.0$ for the weak prior. Both are centered (median) at the ground-truth values, and both use the same kinetic model and the same number of draws (500), so any difference in the predicted spread comes from the increased uncertainty in these three parameters. At the surge peak, the strong prior's 5%–95% range is only a few nodes wide for Idle, Busy, and Failed, and nearly every draw (99–100%) falls within 20% of the truth. Under the weak prior, the same ranges widen by roughly 20–100 times:

- **Idle** (truth 13.8): 10.1–78.6 under the weak prior, versus 13.5–14.2 under the strong prior. Only 34% of weak-prior draws are within 20% of truth.
- **Busy** (truth 80.5): 19.1–87.5 versus 79.5–81.3. Only 54% of weak-prior draws are within 20%, and the lower end implies a system that is mostly not busy.
- **Failed** (truth 5.7): 0.4–30.3 versus 5.2–6.5. The weak prior cannot distinguish “almost no failures” from “five times the true failures” (12% within 20%).
- **Queued** (truth 61.4): 3.4–1607.9 versus 36.8–92.8. The weak-prior range spans nearly three orders of magnitude, and only 3% of draws land within 20% of truth.

A data-free scientist with the weak prior would therefore make predictions that are essentially useless, which is what we want to see: it shows that these parameters need more specific data to estimate a good model. The Queued count is also very sensitive even under the strong prior. A modest 5% uncertainty in the parameters already produces a 36.8–92.8 range, and only 56% of draws are within 20% of truth, so small errors in $\phi_1$, $\tau_F$, and $\tau_R$ get amplified in the backlog of queued jobs.

## 5 Data-Driven Modeling

This section covers observational data, generated from perturbing the ground truth values, and a data scientist combining them with the priors of Section 4.

### 5.1 How the data are observed

The observation process used to corrupt the ground truth is:

- *Observed variables.* All four state variables ($N_I$, $N_B$, $N_F$, $N_Q$) are observed. (Idle is redundant given $N_I = N - N_B - N_F$, but it is measured independently of the others.)
- *Observation times.* Every 2 seconds from $t=2$ to $t=50$ (25 observations). The initial state is known, so there is no observation at $t=0$. The window ends 10 seconds into the surge, before the queue peaks at $t=60$.
- *Bias.* The queued job count is biased low by 10% (jobs still in the submission pipeline are not counted). The idle, busy, and failed counts are unbiased.
- *Precision.* The standard deviation of each measurement is 5% of the true value plus a baseline of 0.5, so it stays positive when a count is near zero.

With $t_n = 2, 4, \dots, 50$ and bias fractions $b = (0, 0, 0, -0.10)$ for $(I, B, F, Q)$, the data (random seed 26) are plotted in Figure 4.

![Figure 4: Simulated observational data](figures/fig4_data.png)

*Figure 4: Simulated observational data. Faint lines: ground truth (unknown to the data scientist). Dashed red lines mark the surge.*

### 5.2 The data scientist's model

The data scientist uses the correct observation model: the same biases and noise levels as above. Given parameters $\theta = (\phi_1, \tau_F, \tau_R)$, the prior on $\theta$ is the log-normal prior of Section 4 (strong, $\sigma=0.05$, or weak, $\sigma=1.0$), and everything else in the model ($\tau_C$, $\tau_D$, $\phi_0$, $t_s$, $T$, initial conditions) is known. The posterior is sampled in PyMC (v6.0.1) with the differential-evolution Metropolis sampler. The ODE is solved with `odeint` using a Numba-compiled right-hand side wrapped as a PyTensor operator.

### 5.3 Posterior parameter estimates

Tables 4 and 5 summarize what the data scientist believes about the parameters after seeing all 25 observations.

| Parameter | Truth | Mean | SD | 89% interval | ESS (bulk) | $\hat R$ |
|---|---|---|---|---|---|---|
| $\phi_1$ | 20.0 | 20.106 | 0.190 | [19.802, 20.411] | 1572 | 1.001 |
| $\tau_F$ | 7.0 | 7.101 | 0.241 | [6.727, 7.481] | 837 | 1.003 |
| $\tau_R$ | 0.5 | 0.499 | 0.018 | [0.470, 0.529] | 764 | 1.005 |

*Table 4: Posterior summary, strong prior, data to $t=50$.*

| Parameter | Truth | Mean | SD | 89% interval | ESS (bulk) | $\hat R$ |
|---|---|---|---|---|---|---|
| $\phi_1$ | 20.0 | 20.136 | 0.210 | [19.807, 20.472] | 1263 | 1.002 |
| $\tau_F$ | 7.0 | 7.305 | 0.523 | [6.542, 8.234] | 601 | 1.003 |
| $\tau_R$ | 0.5 | 0.510 | 0.044 | [0.443, 0.587] | 511 | 1.015 |

*Table 5: Posterior summary, weak prior, data to $t=50$.*

Under both priors every posterior mean is within one posterior standard deviation of the truth, and every 89% interval contains the truth. The surge parameter $\phi_1$ is pinned down to about 1% by the ten seconds of surge data, and its posterior is nearly identical under the two priors (SD 0.190 versus 0.210). The failure and reset times $\tau_F$ and $\tau_R$ are informed less strongly by the data, so the weak-prior posterior remains about 2.2 and 2.4 times wider than the strong-prior posterior for these two parameters.

### 5.4 Posterior predictions

Each posterior draw is simulated over the whole interval $0 \le t \le 100$, which is longer than the observation window, so the data scientist must extrapolate beyond $t=50$ (Figures 5 and 6). Both predictions follow the truth closely, including the queue peak at $t=60$ and the recovery after the surge ends, neither of which was observed. The weak-prior bands are slightly wider than the strong-prior bands, most visibly for the Failed count.

![Figure 5: Strong-prior posterior predictions, data to t = 50](figures/fig5_post_strong_t50.png)

*Figure 5: Strong-prior posterior predictions with data to $t=50$. Thin lines: 50 of 500 posterior draws; dashed: median; black: truth; ×: observations; dotted vertical line: end of data.*

![Figure 6: Weak-prior posterior predictions, data to t = 50](figures/fig6_post_weak_t50.png)

*Figure 6: Weak-prior posterior predictions with data to $t=50$. Same conventions as Figure 5.*

### 5.5 Modifying the statistical model

Both posteriors above are accurate, so we look for a modification that degrades them. We change one feature only: the duration of the observation window. The window is shortened to end when the surge begins ($t = t_s = 40$), leaving 20 observations and none during the surge. The priors, the observation process, the data scientist's observation model, and the first 20 observations are unchanged. This gives four versions of the analysis in total: the accurate (data to $t=50$) and inaccurate (data to $t=40$) versions, each under the strong and the weak prior.

| Parameter | Truth | Mean | SD | 89% interval | ESS (bulk) | $\hat R$ |
|---|---|---|---|---|---|---|
| $\phi_1$ | 20.0 | 20.067 | 0.893 | [18.675, 21.521] | 782 | 1.004 |
| $\tau_F$ | 7.0 | 6.906 | 0.262 | [6.487, 7.332] | 993 | 1.006 |
| $\tau_R$ | 0.5 | 0.501 | 0.020 | [0.470, 0.535] | 1255 | 1.004 |

*Table 6: Posterior summary, strong prior, data to $t=40$.*

| Parameter | Truth | Mean | SD | 89% interval | ESS (bulk) | $\hat R$ |
|---|---|---|---|---|---|---|
| $\phi_1$ | 20.0 | 29.309 | 27.596 | [5.832, 68.714] | 344 | 1.006 |
| $\tau_F$ | 7.0 | 6.690 | 0.680 | [5.737, 7.887] | 896 | 1.003 |
| $\tau_R$ | 0.5 | 0.488 | 0.064 | [0.395, 0.591] | 794 | 1.003 |

*Table 7: Posterior summary, weak prior, data to $t=40$.*

Tables 6 and 7 summarize the parameter estimates with data to $t=40$. Figures 7 and 8 show the resulting predictions, and Tables 8 and 9 compare all versions at the surge peak $t=60$, which lies beyond both observation windows (the first group of columns is the data-free prediction of Section 4).

![Figure 7: Strong-prior posterior predictions, data to t = 40](figures/fig7_post_strong_t40.png)

*Figure 7: Strong-prior posterior predictions with data to $t=40$.*

![Figure 8: Weak-prior posterior predictions, data to t = 40](figures/fig8_post_weak_t40.png)

*Figure 8: Weak-prior posterior predictions with data to $t=40$.*

In Tables 8 and 9, "Prior" is the data-free prediction, "$t\le50$" and "$t\le40$" are posteriors with data to that time, and "±20%" is the share of draws within 20% of the truth.

| State | Truth | Prior 5% | Prior 95% | Prior ±20% | $t\le50$ 5% | $t\le50$ 95% | $t\le50$ ±20% | $t\le40$ 5% | $t\le40$ 95% | $t\le40$ ±20% |
|---|---|---|---|---|---|---|---|---|---|---|
| Idle | 13.8 | 13.5 | 14.2 | 100% | 13.5 | 14.0 | 100% | 13.6 | 14.1 | 100% |
| Busy | 80.5 | 79.5 | 81.3 | 100% | 80.1 | 81.1 | 100% | 79.7 | 80.9 | 100% |
| Failed | 5.7 | 5.2 | 6.5 | 99% | 5.3 | 6.0 | 100% | 5.4 | 6.3 | 100% |
| Queued | 61.4 | 36.8 | 92.8 | 56% | 57.8 | 68.4 | 100% | 42.0 | 87.4 | 65% |

*Table 8: Strong prior: predictions at the surge peak, $t=60$ (5%/95% quantiles of 500 draws).*

| State | Truth | Prior 5% | Prior 95% | Prior ±20% | $t\le50$ 5% | $t\le50$ 95% | $t\le50$ ±20% | $t\le40$ 5% | $t\le40$ 95% | $t\le40$ ±20% |
|---|---|---|---|---|---|---|---|---|---|---|
| Idle | 13.8 | 10.1 | 78.6 | 34% | 13.0 | 14.1 | 100% | 13.4 | 72.8 | 66% |
| Busy | 80.5 | 19.1 | 87.5 | 54% | 80.1 | 81.4 | 100% | 25.2 | 80.9 | 73% |
| Failed | 5.7 | 0.4 | 30.3 | 12% | 5.2 | 6.1 | 100% | 1.9 | 6.5 | 72% |
| Queued | 61.4 | 3.4 | 1607.9 | 3% | 58.0 | 67.8 | 100% | 4.4 | 994.6 | 3% |

*Table 9: Weak prior: predictions at the surge peak, $t=60$ (5%/95% quantiles of 500 draws).*

Both accurate versions (data to $t=50$) predict the surge peak well. Queued at $t=60$ is 57.8–68.4 (strong) and 58.0–67.8 (weak) against a truth of 61.4, with 100% of draws within 20% of truth for every state. In the inaccurate versions (data to $t=40$), with no surge data, the Queued prediction falls back to roughly the prior: 42.0–87.4 with 65% within 20% (strong) and 4.4–994.6 with 3% (weak). The weak prior's Idle, Busy, and Failed predictions also degrade (66%, 73%, 72% within 20%), while the strong prior keeps them at 100%. The only difference between the accurate and inaccurate versions is whether the surge appears in the data.

The reason is structural. Before $t_s$ the arrival rate is $\phi_0$, so no state variable before $t_s$ depends on $\phi_1$, and data from $t \le 40$ carry no information about it. Its posterior is therefore just its prior, and the surge-time predictions inherit that prior uncertainty. The pre-surge data still inform $\tau_F$ and $\tau_R$, which is why the strong prior (where the $\phi_1$ prior is already tight) degrades only in the Queued count, which is the state most sensitive to $\phi_1$. Because $\phi_1$ is unidentified in these fits, the sampler reported effective sample sizes below 100 per chain for some parameters, so the short-window numbers (especially under the weak prior) are indicative rather than precise.

## 6 Conclusions

We return to the question of Section 1 using the ground-truth parameters of Table 1. Under saturated dispatch the wait estimate is $N_Q/D = \tau_D N_Q/\min(N_Q, N_I)$. It equals the nominal value $\tau_D = 0.5$ sec whenever the queue is no longer than the idle pool, and grows as $\tau_D N_Q/N_I$ once the queue outgrows it. The queue first exceeds the idle pool at $t \approx 47.9$, and the wait peaks at the end of the surge, $t=60$, where $N_Q = 61.4$ and $N_I = 13.8$:

$$
\text{peak wait} \approx 0.5\cdot\frac{61.4}{13.8} \approx 2.2\ \text{sec},
$$

about 4.5 times the nominal wait. The wait returns to nominal about 4.3 seconds after the surge ends ($t \approx 64.3$, when the queue drops back below the idle pool). The queue length itself and the node counts take longer: after the surge ends, the queue is within 10% of its nominal level of about 4.3 after roughly 19 seconds, and the idle, busy, and failed counts are all within 5% of their nominal values after roughly 21 to 27 seconds. In this model, therefore, a 20-second surge costs a peak queue wait of about 2.2 seconds, and the cluster needs about 20 to 30 seconds after the surge to fully recover.

On the statistical side, the results show that the effect of the prior depends on the data. With 25 observations that reach into the surge, the strong and weak priors give almost the same accurate predictions, including the queue peak and recovery that were never observed. Without surge data, the surge parameter $\phi_1$ cannot be learned, and the weak prior's predictions degrade badly, while the strong prior's predictions degrade less. The queue length is the state most sensitive to parameter uncertainty throughout.