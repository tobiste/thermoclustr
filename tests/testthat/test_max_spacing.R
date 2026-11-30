# Fixed-spacing densification (max_spacing) and the fast Hausdorff routine

make_paths <- function(n = 8, seed = 1) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    t <- sort(c(0, runif(4, 1, 59), 60))
    data.frame(segment = i, time = t, temperature = c(20, sort(runif(4, 20, 150)), runif(1, 150, 160)) + rnorm(1, 0, 3))
  }))
}

test_that("subdivide_xy limits the spacing, keeps the endpoints and adds no information", {
  m <- cbind(c(0, 10, 25), c(0, 5, 5))
  s <- thermoclustr:::subdivide_xy(m, 1)
  expect_equal(s[1, ], m[1, ]); expect_equal(s[nrow(s), ], m[3, ])
  expect_lte(max(sqrt(rowSums(diff(s)^2))), 1 + 1e-12)
  expect_true(all(abs(s[, 2] - approx(m[, 1], m[, 2], s[, 1])$y) < 1e-12))
  expect_identical(thermoclustr:::subdivide_xy(m, 0), m)
  expect_identical(thermoclustr:::subdivide_xy(m, NULL), m)
})

test_that("fast Hausdorff equals the discrete Hausdorff distance between points", {
  x <- make_paths()
  g <- sf::st_geometry(suppressMessages(thermoclustr:::paths2lines(x, 0)))
  g <- sf::st_geometry(thermoclustr:::scale_path_geometry(sf::st_sf(geometry = g), c(1, 1), 1))
  d <- as.matrix(thermoclustr:::hausdorff_fast(g))
  m <- lapply(g, unclass)
  ref <- outer(seq_along(m), seq_along(m), Vectorize(function(i, j) {
    D <- as.matrix(dist(rbind(m[[i]], m[[j]])))[seq_len(nrow(m[[i]])), nrow(m[[i]]) + seq_len(nrow(m[[j]]))]
    max(apply(D, 1, min), apply(D, 2, min))
  }))
  expect_equal(unname(d), unname(ref), tolerance = 1e-10)
})

test_that("with spacing 1 the fast and the GEOS distances agree closely", {
  x <- make_paths()
  a <- path_diss(x, max_spacing = 1)$diss
  g <- suppressMessages(thermoclustr:::paths2lines(x, 0))
  g <- thermoclustr:::scale_path_geometry(g, c(1, 1), 1)
  b <- thermoclustr:::path_distances(g, "Hausdorff", 0, fast = FALSE)
  expect_lt(max(abs(a - b)), 0.05)
})

test_that("max_spacing = 0 reproduces the vertex-only distances", {
  x <- make_paths()
  a <- path_diss(x, max_spacing = 0)$diss
  g <- suppressMessages(thermoclustr:::paths2lines(x, 0))
  b <- thermoclustr:::path_distances(g, "Hausdorff", 0)
  expect_equal(as.vector(a), as.vector(b))
})

test_that("default distances do not depend on collinear extra vertices", {
  x <- make_paths()
  y <- do.call(rbind, lapply(split(x, x$segment), function(d) {
    k <- nrow(d); i <- 2
    mid <- data.frame(segment = d$segment[1], time = (d$time[i] + d$time[i + 1]) / 2,
                      temperature = (d$temperature[i] + d$temperature[i + 1]) / 2)
    rbind(d[seq_len(i), ], mid, d[(i + 1):k, ])
  }))
  expect_lt(max(abs(path_diss(x)$diss - path_diss(y)$diss)), 0.05)
})

test_that("parallel and serial agree with max_spacing", {
  x <- make_paths(6)
  expect_equal(as.vector(path_diss(x)$diss), as.vector(path_diss_parallel(x)$diss))
})

test_that("Frechet still runs (with a note)", {
  x <- make_paths(4)
  expect_s3_class(suppressMessages(path_diss(x, dist = "Frechet", max_spacing = 5)), "tTdiss")
})

test_that("continuous Frechet distance is exact for known cases", {
  fc <- thermoclustr:::frechet_continuous_cpp
  expect_equal(fc(cbind(c(0, 10), c(0, 0)), cbind(c(0, 10), c(3, 3))), 3)           # parallel lines
  expect_equal(fc(cbind(c(0, 5, 10), c(0, 0, 0)), cbind(c(0, 10), c(0, 0))), 0)     # collinear vertex
  expect_equal(fc(cbind(c(0, 10), c(0, 0)), cbind(c(0, 5, 10), c(0, 4, 0))), 4)     # tent
  expect_equal(fc(cbind(c(0, 10), c(0, 0)), cbind(c(10, 0), c(0, 0))), 10)          # reversed direction
  A <- cbind(c(0, 3, 9), c(0, 5, 1)); B <- cbind(c(1, 6, 8), c(2, 2, 4))
  expect_equal(fc(A, B), fc(B, A))
})

test_that("continuous Frechet lies between the discrete distance minus the spacing and the discrete distance", {
  x <- make_paths(6)
  g <- sf::st_geometry(thermoclustr:::scale_path_geometry(suppressMessages(thermoclustr:::paths2lines(x, 0)), c(1, 1), 1))
  m <- lapply(g, unclass)
  disc <- as.matrix(thermoclustr:::hausdorff_fast(g[1:6], "Frechet"))  # continuous on dense points == continuous on the polylines
  dd <- thermoclustr:::pairwise_discrete_frechet_cpp(m)
  cont <- thermoclustr:::pairwise_frechet_continuous_cpp(lapply(m, identity))
  expect_true(all(cont <= dd + 1e-9)); expect_true(all(cont >= dd - 1 - 1e-9))
  # path_diss() uses the continuous distance on the original vertices, independent of max_spacing
  a <- path_diss(x, "Frechet", max_spacing = 0)$diss; b <- path_diss(x, "Frechet", max_spacing = 1)$diss
  expect_equal(as.vector(a), as.vector(b))
})

test_that("Frechet is invariant to collinear vertices without any densification", {
  x <- make_paths(5)
  y <- do.call(rbind, lapply(split(x, x$segment), function(d) {
    k <- nrow(d)
    mid <- data.frame(segment = d$segment[1], time = (d$time[2] + d$time[3]) / 2, temperature = (d$temperature[2] + d$temperature[3]) / 2)
    rbind(d[1:2, ], mid, d[3:k, ])
  }))
  expect_equal(as.vector(path_diss(x, "Frechet")$diss), as.vector(path_diss(y, "Frechet")$diss), tolerance = 1e-7)
})