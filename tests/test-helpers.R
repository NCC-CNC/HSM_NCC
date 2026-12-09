test_that("seed_step sets the seed to seed + step", {
  seed_step(2026, 3)
  a <- runif(3)
  set.seed(2029)
  expect_identical(a, runif(3))
})

test_that("valid_predictor_cells drops cells with NA in any layer", {
  v1 <- seq_len(400)
  v1[c(1, 5)] <- NA
  v2 <- seq_len(400)
  v2[c(5, 10)] <- NA
  s <- raster::stack(make_layer(v1), make_layer(v2))
  expect_equal(valid_predictor_cells(s), setdiff(1:400, c(1, 5, 10)))
})

test_that("sample_background is seeded, without replacement and only from valid cells", {
  r <- make_layer(seq_len(400))
  valid <- seq(2, 400, by = 2)
  a <- sample_background(50, r, valid, seed = 2026, step = 3)
  b <- sample_background(50, r, valid, seed = 2026, step = 3)
  c <- sample_background(50, r, valid, seed = 2026, step = 4)
  expect_identical(a, b)
  expect_false(identical(a, c))
  expect_equal(nrow(a), 50)
  cells <- raster::cellFromXY(r, a)
  expect_true(all(cells %in% valid))
  expect_false(anyDuplicated(cells) > 0)
})

test_that("sample_background returns every valid cell when n is larger", {
  r <- make_layer(seq_len(400))
  valid <- 1:30
  xy <- sample_background(1000, r, valid, seed = 1, step = 3)
  expect_setequal(raster::cellFromXY(r, xy), valid)
})

test_that("select_noncollinear keeps uncorrelated layers", {
  set.seed(1)
  s <- raster::stack(lapply(1:3, function(k) make_layer(rnorm(400))))
  names(s) <- c("a", "b", "c")
  expect_equal(select_noncollinear(s), c("a", "b", "c"))
})

test_that("select_noncollinear keeps the group member least correlated with the rest", {
  set.seed(2)
  base <- rnorm(400)
  other <- rnorm(400)
  noise <- rnorm(400)
  # a and b correlate ~0.98 (one group); b also carries some of `other`, so a adds more independent
  # information and is kept, whatever the stack order
  a <- base
  b <- base + 0.2 * other + 0.05 * noise
  s1 <- raster::stack(make_layer(b), make_layer(a), make_layer(other))
  names(s1) <- c("b", "a", "other")
  expect_equal(select_noncollinear(s1), c("a", "other"))
})

test_that("select_noncollinear breaks ties by stack order", {
  set.seed(3)
  a <- rnorm(400)
  other <- rnorm(400)
  s1 <- raster::stack(make_layer(a), make_layer(2 * a), make_layer(other))
  names(s1) <- c("a", "a2", "other")
  expect_equal(select_noncollinear(s1), c("a", "other"))
  s2 <- raster::stack(make_layer(2 * a), make_layer(a), make_layer(other))
  names(s2) <- c("a2", "a", "other")
  expect_equal(select_noncollinear(s2), c("a2", "other"))
})

test_that("select_noncollinear ignores NA cells and does not depend on the seed", {
  set.seed(4)
  a <- rnorm(400)
  b <- a + rnorm(400, sd = 0.1)
  other <- rnorm(400)
  a[1:20] <- NA
  s <- raster::stack(make_layer(a), make_layer(b), make_layer(other))
  names(s) <- c("a", "b", "other")
  set.seed(10)
  r1 <- select_noncollinear(s)
  set.seed(99)
  r2 <- select_noncollinear(s)
  expect_identical(r1, r2)
  expect_length(r1, 2)
  expect_true("other" %in% r1)
})

test_that("the cutoff is |r| >= 0.70", {
  set.seed(5)
  x <- rnorm(4000)
  y <- rnorm(4000)
  # correlation ~0.8: one group at cutoff 0.70, two separate layers at 0.90
  z <- 0.8 * x + 0.6 * y
  s <- raster::stack(make_layer(x, 40, 100), make_layer(z, 40, 100))
  names(s) <- c("x", "z")
  expect_length(select_noncollinear(s, cutoff = 0.70), 1)
  expect_length(select_noncollinear(s, cutoff = 0.90), 2)
})

test_that("container_image reads SDM_IMAGE, NA when unset or 'unknown'", {
  withr::with_envvar(c(SDM_IMAGE = "region-docker.pkg.dev/project/sdm/sdm:abc123"),
                     expect_equal(container_image(), "region-docker.pkg.dev/project/sdm/sdm:abc123"))
  withr::with_envvar(c(SDM_IMAGE = NA), expect_true(is.na(container_image())))
  withr::with_envvar(c(SDM_IMAGE = "unknown"), expect_true(is.na(container_image())))
})
