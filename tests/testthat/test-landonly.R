# A cell missing dtm or any input a land cell needs is not modelled: every
# input there becomes NA, and other cells are unchanged.

crop20 <- function() {
  d <- terra::rast(dtmcaerth); e <- terra::ext(d)
  box <- terra::ext(terra::xmin(e), terra::xmin(e) + 20 * terra::res(d)[1],
                    terra::ymax(e) - 20 * terra::res(d)[2], terra::ymax(e))
  crp <- function(x) terra::crop(terra::rast(x), box)
  list(dtm = crp(dtmcaerth), vegp = lapply(vegp, crp), soilc = lapply(soilc, crp))
}

test_that(".landOnly sets every input NA where a required one is", {
  x <- crop20()
  x$soilc$soiltype[2, 3] <- NA
  x$dtm[5, 6] <- NA
  x$vegp$x[8, 8] <- NA  # not required: the cell stays land
  hor <- array(0.1, dim = c(20, 20, 4))
  li <- microclimf:::.landOnly(x$dtm, x$vegp, x$soilc, hor = hor, svf = x$dtm * 0 + 1)
  gone <- c(terra::cellFromRowCol(x$dtm, 2, 3), terra::cellFromRowCol(x$dtm, 5, 6))
  before <- c(x$vegp, x$soilc); after <- c(li$vegp, li$soilc)
  for (f in names(before)) {
    v <- terra::values(after[[f]], mat = TRUE)
    expect_true(all(is.na(v[gone, ])))
    expect_equal(v[-gone, ], terra::values(before[[f]], mat = TRUE)[-gone, ])
  }
  expect_true(all(is.na(li$hor[2, 3, ])) && all(is.na(li$hor[5, 6, ])))
  expect_equal(sum(is.na(li$hor)), 2 * 4)
  expect_false(is.na(terra::values(li$vegp$hgt)[terra::cellFromRowCol(x$dtm, 8, 8)]))
  # Nothing to drop: inputs returned as they were
  y <- crop20()
  expect_identical(microclimf:::.landOnly(y$dtm, y$vegp, y$soilc)$vegp, y$vegp)
})

test_that("rungridmodel() leaves out cells missing dtm or soil, others unchanged", {
  wx <- climdata[(170 * 24 + 1):(171 * 24), ]
  pm <- suppressWarnings(runpointmodel(wx, reqhgt = 0.05, dtm = dtmcaerth, vegp = vegp,
                                       soilc = soilc, matemp = 11, runchecks = FALSE))
  x <- crop20()
  tr <- microclimf:::.domainWideTerrain(x$dtm, NA, NA, NA, NA, NA, show = FALSE)  # from the whole dtm
  run <- function(x) suppressWarnings(rungridmodel(pm, reqhgt = 0.05, dtm = x$dtm, vegp = x$vegp,
                                                   soilc = x$soilc, out = c(Tz = TRUE),
                                                   hor = tan(terra::as.array(tr$horR) * pi / 180),
                                                   twi = tr$twiR, svf = tr$svfR, slr = tr$slrR,
                                                   apr = tr$aprR))$Tz
  full <- terra::values(run(x))
  x$soilc$soiltype[1:5, ] <- NA   # soil missing, dtm present
  x$dtm[, 16:20] <- NA            # dtm missing, vegetation and soil present
  part <- terra::values(run(x))
  gone <- rep(FALSE, 400)
  gone[terra::cellFromRowCol(x$dtm, rep(1:5, each = 20), rep(1:20, 5))] <- TRUE
  gone[terra::cellFromRowCol(x$dtm, rep(1:20, each = 5), rep(16:20, 20))] <- TRUE
  expect_true(all(is.na(part[gone, ])))
  expect_equal(part[!gone, ], full[!gone, ])
})
