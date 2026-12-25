# Package index

## Estimators

Efficiency scores, one function per model.

- [`dea()`](https://davidhbernstein.github.io/DEA/reference/dea.md) :
  Radial technical efficiency
- [`dea_sbm()`](https://davidhbernstein.github.io/DEA/reference/dea_sbm.md)
  : Slacks-based measure of efficiency
- [`dea_ddf()`](https://davidhbernstein.github.io/DEA/reference/dea_ddf.md)
  : Directional distance function
- [`dea_hyperbolic()`](https://davidhbernstein.github.io/DEA/reference/dea_hyperbolic.md)
  : The hyperbolic graph measure of technical efficiency
- [`dea_add()`](https://davidhbernstein.github.io/DEA/reference/dea_add.md)
  : Additive efficiency, and the weighted measures built on it
- [`dea_mult()`](https://davidhbernstein.github.io/DEA/reference/dea_mult.md)
  [`print(`*`<dea_mult>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_mult.md)
  [`summary(`*`<dea_mult>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_mult.md)
  : The multiplicative, or piecewise Cobb-Douglas, model
- [`dea_orderm()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
  [`dea_orderalpha()`](https://davidhbernstein.github.io/DEA/reference/dea_orderm.md)
  : Order-m and order-alpha partial frontiers
- [`dea_rts()`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md)
  [`print(`*`<dea_rts>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md)
  [`summary(`*`<dea_rts>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md)
  [`plot(`*`<dea_rts>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_rts.md)
  : Scale efficiency and returns to scale
- [`dea_nd()`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
  [`print(`*`<dea_nd>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_nd.md)
  : Non-discretionary inputs and outputs
- [`dea_categorical()`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
  [`print(`*`<dea_categorical>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
  [`summary(`*`<dea_categorical>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_categorical.md)
  : Categorical environmental variables, as nested reference sets
- [`dea_undesirable()`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md)
  [`print(`*`<dea_undesirable>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_undesirable.md)
  : Efficiency with undesirable outputs
- [`dea_weak()`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
  [`print(`*`<dea_weak>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_weak.md)
  : Weak disposability of undesirable outputs
- [`dea_congestion()`](https://davidhbernstein.github.io/DEA/reference/dea_congestion.md)
  [`print(`*`<dea_congestion>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_congestion.md)
  : Input congestion
- [`wr_bound()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  [`wr_ratio()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  [`wr_linear()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  [`dea_wr()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  [`dea_cone()`](https://davidhbernstein.github.io/DEA/reference/dea_wr.md)
  : Weight restrictions, assurance regions and the cone-ratio model

## Prices and cross-efficiency

- [`dea_cost()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  [`dea_revenue()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  [`dea_profit()`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  [`plot(`*`<dea_price>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_cost.md)
  : Cost, revenue and profit efficiency
- [`dea_cross()`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md)
  [`plot(`*`<dea_cross>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_cross.md)
  : Cross-efficiency
- [`dea_merge()`](https://davidhbernstein.github.io/DEA/reference/dea_merge.md)
  [`print(`*`<dea_merge>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_merge.md)
  [`plot(`*`<dea_merge>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_merge.md)
  : Potential gains from mergers

## Inference

Intervals, tests and second-stage regression.

- [`dea_boot()`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  [`print(`*`<dea_boot>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  [`summary(`*`<dea_boot>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  [`plot(`*`<dea_boot>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_boot.md)
  : Bias correction and confidence intervals by the Simar-Wilson
  bootstrap
- [`dea_subsample()`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
  [`print(`*`<dea_subsample>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
  [`summary(`*`<dea_subsample>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
  [`plot(`*`<dea_subsample>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_subsample.md)
  : Confidence intervals by the m out of n bootstrap
- [`dea_mean()`](https://davidhbernstein.github.io/DEA/reference/dea_mean.md)
  [`print(`*`<dea_mean>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_mean.md)
  : Inference about mean efficiency
- [`dea_rts_test()`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  [`print(`*`<dea_rts_test>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  [`summary(`*`<dea_rts_test>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  [`plot(`*`<dea_rts_test>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_rts_test.md)
  : Nonparametric test of returns to scale
- [`dea_reg()`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)
  [`plot(`*`<dea_reg>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_reg.md)
  : Two-stage efficiency regression (Simar and Wilson 2007)

## Reference sets, panels and windows

- [`dea_ladder()`](https://davidhbernstein.github.io/DEA/reference/dea_ladder.md)
  : The efficiency ladder: how much of a score one peer is worth
- [`dea_outlier()`](https://davidhbernstein.github.io/DEA/reference/dea_outlier.md)
  [`print(`*`<dea_outlier>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_outlier.md)
  [`plot(`*`<dea_outlier>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_outlier.md)
  : Wilson's outlier statistic
- [`dea_facets()`](https://davidhbernstein.github.io/DEA/reference/dea_facets.md)
  [`print(`*`<dea_facets>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_facets.md)
  [`plot(`*`<dea_facets>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_facets.md)
  : Extreme-efficient DMUs and efficient faces
- [`dea_panel()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)
  [`dea_malmquist()`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)
  [`plot(`*`<dea_malmquist>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_malmquist.md)
  : Panel data and the Malmquist productivity index
- [`dea_window()`](https://davidhbernstein.github.io/DEA/reference/dea_window.md)
  : Window analysis

## Methods

Extracting scores, peers, slacks and weights from a fit.

- [`efficiency()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  [`peers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  [`slacks()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  [`multipliers()`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  [`print(`*`<dea>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  [`summary(`*`<dea>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  [`plot(`*`<dea>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  [`fitted(`*`<dea>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  [`nobs(`*`<dea>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea-methods.md)
  : Methods for objects of class "dea"

## Simulation and data

- [`dea_sim()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  [`dea_rate()`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  [`print(`*`<dea_sim>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  [`plot(`*`<dea_sim>`*`)`](https://davidhbernstein.github.io/DEA/reference/dea_sim.md)
  : Simulate a technology with known efficiency, and the rate it can be
  estimated at
- [`charnes1981`](https://davidhbernstein.github.io/DEA/reference/charnes1981.md)
  : Program Follow Through: the original data envelopment analysis data
  set

## The package

- [`DEA-package`](https://davidhbernstein.github.io/DEA/reference/DEA-package.md)
  : Data Envelopment Analysis
