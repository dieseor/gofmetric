test_that("Euclidean distance gives the 3-4-5 triangle length", {
  expect_equal(as.numeric(make_mvnormal_spec()$distance_matrix(c(0, 0), c(3, 4))), 5)
})

test_that("hyperbolic distance rejects invalid vector dimensions", {
  for (inputs in list(list(c(1, 0), c(1, 0, 0)),
                      list(c(1, 0, 0), c(1, 0, 0, 0)),
                      list(c(1, 0), c(1, 0, 0, 0)))) {
    expect_error(
      hyperbolic_geodesic_distance_h2(inputs[[1L]], inputs[[2L]]),
      "`x` and `y` must both have length 3.", fixed = TRUE
    )
  }
})

test_that("chordal half-width covers boundaries and clamps to the diameter", {
  expect_equal(s1_chordal_half_width(0), 0)
  expect_equal(s1_chordal_half_width(1), pi / 3)
  expect_equal(s1_chordal_half_width(2), pi)
  expect_equal(s1_chordal_half_width(c(-1, 3)), c(0, pi))
})

test_that("chordal events cover empty, full and intermediate circle arcs", {
  expect_identical(
    s1_event_segments_chordal(c(1, 0), 0),
    matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end")))
  )
  expect_equal(
    s1_event_segments_chordal(c(1, 0), 2),
    matrix(c(0, 2 * pi), ncol = 2, dimnames = list(NULL, c("start", "end")))
  )
  # Chord length 1 gives half-width pi/3 about angle pi/2.
  expect_equal(
    s1_event_segments_chordal(c(0, 1), 1),
    matrix(c(pi / 6, 5 * pi / 6), ncol = 2,
           dimnames = list(NULL, c("start", "end")))
  )
  # The same arc about angle 0 crosses the angular origin.
  expect_equal(
    s1_event_segments_chordal(c(1, 0), 1),
    rbind(c(0, pi / 3), c(5 * pi / 3, 2 * pi))
  )
})
