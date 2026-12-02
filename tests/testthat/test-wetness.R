# How topographic wetness distributes the reference run's soil moisture.

d <- terra::rast(dtmcaerth)
e <- terra::ext(d)
box <- terra::ext(terra::xmin(e), terra::xmin(e) + 8 * terra::res(d)[1],
                  terra::ymax(e) - 8 * terra::res(d)[2], terra::ymax(e))
crp <- function(x) terra::crop(terra::rast(x), box)
dm <- crp(dtmcaerth); vg <- lapply(vegp, crp); sl <- lapply(soilc, crp)

test_that("a uniform index gives no shift, and an area narrower than the neighbourhood is measured against its mean", {
  a <- microclimf:::.wetnessAnomaly(dm, dm * 0 + 7)
  expect_true(all(terra::values(a) == 0, na.rm = TRUE))
  idx <- terra::mask(terra::init(dm, "col"), dm)
  a <- microclimf:::.wetnessAnomaly(dm, idx)
  expect_equal(terra::values(a)[, 1],
               terra::values(idx)[, 1] - terra::global(idx, mean, na.rm = TRUE)[1, 1])
  expect_equal(terra::values(microclimf:::.wetnessShift(dm, a, 2)), terra::values(a) / 2)
  # An anomaly handed back in, as rungridmodelbig() hands it to each tile, is kept.
  expect_identical(terra::values(microclimf:::.wetnessAnomaly(dm, a)), terra::values(a))
})

test_that("each cell is measured against its surroundings, not the whole area", {
  # A 3 km square at 100 m whose index rises by 1 per km from west to east.
  r <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 3000, ymin = 0, ymax = 3000,
                   crs = "EPSG:27700")
  idx <- 8 + terra::init(r, "x") / 1000
  a <- terra::values(microclimf:::.wetnessAnomaly(r, idx))[, 1]
  x <- terra::xyFromCell(r, seq_len(terra::ncell(r)))[, 1]
  interior <- x > 600 & x < 2400
  # Against the area's mean, the interior would range over -0.9 to +0.9.
  expect_lt(max(abs(a[interior])), 0.15)
})

test_that("unshifted cells keep the reference water content, and no cell is drier than air-dry soil or the reference", {
  m <- function(v) matrix(v, 1, 3)
  smax <- m(c(0.37, 0.45, 0.5)); psie <- m(c(0.73, 2.59, 3.73)); b <- m(c(1.69, 5.15, 7.63))
  theta0 <- c(0.2, 0.05)
  # The floor is set by the day's lowest relative humidity, at the air temperature of that hour.
  Ta <- c(20, 15); rh <- c(48, 90)
  psiAirDry <- 8.314 * (20 + 273.15) / 0.018015 * log(0.48)
  dry <- as.vector(smax) * (as.vector(psie) / -psiAirDry)^(1 / as.vector(b))
  # With no shift each cell takes the reference's water content.
  s0 <- microclimf:::soilmDistributeCpp(smax, psie, b, m(0), theta0, Ta, rh, 2)
  expect_equal(as.vector(s0[1, , 1]), rep(0.2, 3), tolerance = 1e-12)
  expect_equal(as.vector(s0[1, , 2]), rep(0.05, 3), tolerance = 1e-12)
  # A large negative shift stops at each soil's air-dry water content, or at the reference where drier.
  s1 <- microclimf:::soilmDistributeCpp(smax, psie, b, m(-30), theta0, Ta, rh, 2)
  expect_equal(as.vector(s1[1, , 1]), pmin(dry, 0.2), tolerance = 1e-12)
  expect_equal(as.vector(s1[1, , 2]), pmin(dry, 0.05), tolerance = 1e-12)
})

test_that("a uniform index gives every cell the reference run's water content", {
  wx <- climdata[(170 * 24 + 1):(172 * 24), ]
  pm <- subsetpointmodel(suppressWarnings(runpointmodel(wx, reqhgt = 0, dtm = dtmcaerth, vegp = vegp,
                                                        soilc = soilc, matemp = 11, runchecks = FALSE)), days = 2)
  idx <- terra::mask(dm * 0 + 5, dm)
  s <- terra::values(suppressWarnings(rungridmodel(pm, reqhgt = 0, dtm = dm, vegp = vg, soilc = sl, twi = idx,
                                                   out = c(soilm = TRUE)))$soilm)
  land <- !is.na(terra::values(dm)[, 1])
  expect_equal(s[land, ], matrix(pm$model$theta0, sum(land), ncol(s), byrow = TRUE), ignore_attr = TRUE)
})
