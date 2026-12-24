# gofmetric (development version)

* The tests are faster and need much less memory with large samples.
* The fast bootstrap of h0 = "normal" now works with data of any scale.

# gofmetric 1.0.0

* Require CompQuadForm >= 1.4.4, which fixes a bug that made
  gof_test(h0 = "mvnormal") very slow.
* First public release.
