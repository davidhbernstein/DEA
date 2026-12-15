---
name: Bug report
about: A function errors, warns wrongly, or returns a wrong answer
title: ""
labels: bug
---

**What happened, and what you expected instead**

<!-- One or two sentences. If a score is wrong, say how you know:
     another package, a published table, or a hand calculation. -->

**A reproducible example**

Please build it on simulated data, so it runs on any machine without your
files. `dea_sim()` draws a sample with a known frontier:

```r
library(DEA)
s <- dea_sim(n = 50, p = 2, q = 1, seed = 1)
fit <- dea(s$x, s$y, rts = "vrs", orientation = "in")
# ... the call that goes wrong ...
```

If the problem only shows on your own data, a few rows of it with
`dput(head(data, 20))` will do.

**Versions**

Please paste the output of both:

```r
packageVersion("DEA")
sessionInfo()
```
