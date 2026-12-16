# Estimating tracer diffusion from two stationary snapshots

The tracer jumps along an open nearest-neighbor bond at rate \(1/2\) in dimension one. The bond opening probability is \(p=1/2\), and each bond sees total redraw rate \(\mu\). We compare one global redraw clock, an equal-rate mixture of global and independent redraws, and independent redraws alone. If \(\theta\) is the independent fraction, the normalized refresh multiplier of a nonempty Walsh support \(S\) is \(A(S)=1+\theta(|S|-1)\). All three protocols give the same law for the history of each bond. The quantity reported here is the asymptotic variance rate \(D=\lim_{t\to\infty}\mathbb E[X_t^2]/t\).

## Observation model

Each replicate generates N independent pairs of stationary snapshots at lag \(1/(k\mu)\), covering the \(4k+4\) bonds in the vertex interval \([-2k-2,2k+2]\). Write \(Z_e\) for the product of the two signs \(2\eta_e-1\) at bond \(e\). We sample the \(Z_e\)'s directly because they contain all the information that this estimator uses. Their joint law is a mixture. With probability \(1-\exp[-(1-\theta)/k]\) a global clock rings during the lag. Given that event, the \(Z_e\)'s are independent fair signs. Otherwise each \(Z_e\) independently equals \(-1\) with probability \((1-\exp[-\theta/k])/2\). The use of the same normalized lag \(\mu s=1/k\) allows the three values of \(\mu\) to reuse the same simulated data. Within each replicate, the smaller sample is a prefix of the larger sample.

The replay computes \(\widehat c_S=N^{-1}\sum_i\prod_{e\in S}Z_{e,i}\) by a Walsh transform of the sign-mask histogram. It clips each \(\widehat c_S\) to \([\exp(-|S|/k),\exp(-1/k)]\), then estimates the diagonal refresh multiplier by \(-k\log\widehat c_S\). A singleton multiplier is known exactly. The estimator retains supports of size at most \(k\) in the observed interval and solves \((\mu+\widehat A^{-1/2}B_P\widehat A^{-1/2})y=b\), where \(B_P\) is the compressed walk generator and \(b=(w_0-w_{-1})/4\). The estimated variance is \(1/2-2\langle b,y\rangle\). The code checks matrix symmetry in integer quarter units and recomputes the residual after each solve.

## Results

The certified infinite-model intervals at \(\mu=1\) are \([0.350721536064,0.350721536843]\), \([0.351505806324,0.351505807218]\), and \([0.351940974271,0.351940975233]\), in order of increasing \(\theta\). The global-to-independent difference is approximately \(0.00121944\). With \(k=1\), all protocols return \(0.353553481694\), even with infinite data, because the projection only uses singleton rates. At \(k=3\), 16 observed bonds and 696 Walsh supports suffice for the following results at \(\mu=1\).

| Protocol | Error with exact compressed input | Median absolute error, \(N=65{,}536\) | Empirical 90th percentile |
| --- | ---: | ---: | ---: |
| Global | \(1.834\times10^{-6}\) | \(5.577\times10^{-6}\) | \(2.666\times10^{-5}\) |
| Equal-rate mixture | \(2.183\times10^{-7}\) | \(7.955\times10^{-6}\) | \(1.732\times10^{-5}\) |
| Independent | \(5.277\times10^{-8}\) | \(4.532\times10^{-6}\) | \(1.468\times10^{-5}\) |

Errors are measured against the midpoint of each independently certified reference interval. Each empirical summary uses 24 replicates. Rounding the midpoint has negligible effect at the error scale shown. The exact-input computation separates error due to projection from error due to finite data.

## Simultaneous intervals

For each fixed \(k,N\), a Hoeffding union bound over the three protocols and all \(Q\) queried supports gives an event of probability at least 0.95 on which every empirical correlation differs from its expectation by at most \(\sqrt{2\log(6Q/0.05)/N}\). Clipping and applying \(-k\log\) gives simultaneous lower and upper bounds for all retained \(A(S)\).

The first interval in the JSON uses monotonicity in the diagonal and a one-sided Chebyshev projection bound. A tighter interval uses the same data event and the variational residual of \(u=\widehat A^{-1/2}y\). Let \(R=\mu A+B\) on the full centered space. For every finite trial vector,

\[
\langle b,R^{-1}b\rangle
=2\langle b,u\rangle-\langle u,Ru\rangle+\langle b-Ru,R^{-1}(b-Ru)\rangle.
\]

The last term is between zero and \(\|b-Ru\|_2^2/\mu\). The code bounds the quadratic term at both ends using the diagonal intervals. It also propagates those intervals through the retained part of \(b-Ru\), including the computed numerical residual, and explicitly evaluates the omitted part \(-(I-P)Bu\). Each term in \(B\) shifts a support by at most one lattice step and changes its membership at at most one incident bond, so the omitted part has finite support.

At \(k=3,\mu=1,N=65{,}536\), the residual intervals separate the protocols in all 24 simulated triplets. The first triplet gives \([0.35071209,0.35085884]\), \([0.35138180,0.35159737]\), and \([0.35185252,0.35194107]\), rounded outwards for display. At least two intervals overlap in every triplet at \(N=4{,}096\). The interval based on the Chebyshev projection error separates all three in every replay at \(N=65{,}536\) when \(\mu=2\) or \(4\). At \(\mu=1,k=3,N=65{,}536\), the uniform additive radius for each protocol is approximately 0.0724, while the endpoint difference is approximately 0.00122.

The simultaneous probability statement is for fixed \(k,N\) under independent stationary pairs and known \(p,\mu\). The empirical errors and separation frequencies describe these simulated protocols. No claim is made about field performance from dependent snapshots or unknown refresh rates. The residual bound controls linear-system error from the computed residual. The estimator is evaluated in double precision and the independent reference intervals use exact rational arithmetic.

## Replay

Run `node snapshot_panel_replay.js` in this directory with the adjacent `snapshot_panel_exact_baseline.json`. The script reproduces `snapshot_panel_replay_data.json`, including every fit, both interval constructions, solver residuals, and seeds. The exact references come from `CNSNS_DYN_PERCOLATION_DIFFUSIVITY_REPLAY_20261216.js`, a separate rational-arithmetic computation on the infinite lattice. The stored snapshot data were reproduced in a fresh run across all 81 configurations.
