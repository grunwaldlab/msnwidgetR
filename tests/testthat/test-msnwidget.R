test_that("MSN widget packages the self-contained browser assets", {
  asset_dir <- dirname(system.file(
    "htmlwidgets", "lib", "msnwidget-0.0.0", "build-info.json",
    package = "msnwidgetR"
  ))
  js_path <- file.path(asset_dir, "msnwidget.umd.min.js")
  css_path <- file.path(asset_dir, "msnwidget.css")
  manifest_path <- file.path(asset_dir, "build-info.json")
  license_path <- file.path(asset_dir, "THIRD_PARTY_LICENSES.md")

  expect_true(file.exists(js_path))
  expect_gt(file.info(js_path)$size, 100000)
  expect_false(file.exists(file.path(asset_dir, "msnwidget.min.js")))
  expect_true(file.exists(css_path))
  expect_gt(file.info(css_path)$size, 1000)
  expect_true(file.exists(manifest_path))
  expect_true(file.exists(license_path))

  manifest <- jsonlite::fromJSON(manifest_path)
  expect_equal(manifest$package, "msnwidget")
  expect_true("msnwidget.umd.min.js" %in% names(manifest$outputSha256))
  expect_true("msnwidget.css" %in% names(manifest$outputSha256))
  expect_true("THIRD_PARTY_LICENSES.md" %in% names(manifest$outputSha256))
  widget_yaml <- system.file(
    "htmlwidgets", "msnwidget.yaml", package = "msnwidgetR"
  )
  expect_true(any(grepl(
    "msnwidget.umd.min.js", readLines(widget_yaml), fixed = TRUE
  )))
  expect_match(
    paste(readLines(js_path, warn = FALSE), collapse = ""),
    "msnwidget",
    fixed = TRUE
  )
})

test_that("R constructor produces an htmlwidget for bundled browser rendering", {
  widget <- msnwidget(
    data = paste(c(">sample-a", "ACGT", ">sample-b", "ACGA"), collapse = "\n"),
    kind = "fasta",
    metadata = data.frame(
      sample = c("sample-a", "sample-b"),
      population = c("north", "south")
    )
  )

  expect_s3_class(widget, "htmlwidget")
  expect_equal(widget$x$dataset$fasta, ">sample-a\nACGT\n>sample-b\nACGA")
  expect_length(widget$x$dataset$metadata, 2)
})

test_that("matrix paths use the declared jsonlite dependency", {
  matrix_file <- tempfile(fileext = ".json")
  on.exit(unlink(matrix_file), add = TRUE)
  writeLines(
    '{"ids":["a","b"],"matrix":[[0,0.2],[0.2,0]]}',
    matrix_file
  )

  widget <- msnwidget(data = matrix_file)

  expect_s3_class(widget, "htmlwidget")
  expect_equal(unlist(widget$x$dataset$distanceMatrix$ids), c("a", "b"))
})

test_that("matrix measure metadata is passed through without R-side scaling", {
  input <- list(
    ids = c("a", "b", "c"),
    matrix = list(
      c(0, 4, 8),
      c(4, 0, 6),
      c(8, 6, 0)
    ),
    type = "distance",
    title = "SNP differences",
    unit = "SNPs"
  )
  widget <- msnwidget(data = list(distanceMatrix = input))

  expect_s3_class(widget, "htmlwidget")
  expect_identical(widget$x$dataset$distanceMatrix$type, "distance")
  expect_identical(widget$x$dataset$distanceMatrix$title, "SNP differences")
  expect_identical(widget$x$dataset$distanceMatrix$unit, "SNPs")
  expect_equal(unlist(widget$x$dataset$distanceMatrix$matrix), c(0, 4, 8, 4, 0, 6, 8, 6, 0))
})

test_that("sequence measure options pass through unchanged to the widget", {
  measure <- list(mode = "count", title = "Different bases", unit = "bases")
  widget <- msnwidget(
    data = ">a\nACGT\n>b\nACGA",
    kind = "fasta",
    options = list(measure = measure)
  )

  expect_identical(widget$x$options$measure, measure)
})
