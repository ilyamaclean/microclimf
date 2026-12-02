# rungridmodelbig() with a mask: cells outside it are skipped, the rest unchanged.

test_that("masked cells are NA and the others equal an unmasked run", {
  wx <- climdata[(170 * 24 + 1):(172 * 24), ]
  pm <- subsetpointmodel(suppressWarnings(runpointmodel(wx, reqhgt = 0.05, dtm = dtmcaerth, vegp = vegp,
                                                        soilc = soilc, matemp = 11, runchecks = FALSE)), days = 2)
  d <- terra::rast(dtmcaerth); e <- terra::ext(d)
  box <- terra::ext(terra::xmin(e), terra::xmin(e) + 20 * terra::res(d)[1],
                    terra::ymax(e) - 20 * terra::res(d)[2], terra::ymax(e))
  crp <- function(x) terra::crop(terra::rast(x), box)
  dm <- crp(dtmcaerth); vg <- lapply(vegp, crp); sl <- lapply(soilc, crp)
  # The western half kept, the eastern half masked out
  mk <- dm * 0 + 1
  mk[, 11:20] <- NA
  run <- function(mask, dir) {
    suppressWarnings(rungridmodelbig(pm, reqhgt = 0.05, dtm = dm, vegp = vg, soilc = sl, mask = mask,
                                     out = c(Tz = TRUE), tilesize = 10, pathout = dir, silent = TRUE))
    files <- list.files(file.path(dir, "microut"), pattern = "rds$", full.names = TRUE)
    terra::merge(terra::sprc(lapply(files, function(f) terra::rast(readRDS(f)$result$Tz))))
  }
  full <- run(NULL, file.path(tempdir(), "mask_none"))
  part <- run(mk, file.path(tempdir(), "mask_half"))
  # The eastern tiles hold no unmasked cell and are not written
  expect_equal(length(list.files(file.path(tempdir(), "mask_half", "microut"))), 2)
  a <- terra::values(terra::crop(full, part)); b <- terra::values(part)
  keep <- !is.na(terra::values(terra::crop(mk, part))[, 1])
  expect_equal(b[keep, ], a[keep, ])
  expect_true(all(is.na(b[!keep, ])))
  expect_error(rungridmodelbig(pm, dtm = dm, vegp = vg, soilc = sl, mask = terra::aggregate(mk, 2),
                               pathout = tempdir(), silent = TRUE), "same extent")
})
