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

test_that("gzip-compressed VCF paths are read by the R wrapper", {
  vcf_file <- tempfile(fileext = ".vcf.gz")
  on.exit(unlink(vcf_file), add = TRUE)
  connection <- gzfile(vcf_file, open = "wt")
  writeLines(c(
    "##fileformat=VCFv4.2",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb",
    "1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1"
  ), connection)
  close(connection)

  widget <- msnwidget(data = vcf_file)

  expect_s3_class(widget, "htmlwidget")
  expect_identical(widget$x$dataset$vcf, paste(c(
    "##fileformat=VCFv4.2",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb",
    "1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1"
  ), collapse = "\n"))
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

test_that("native dist objects become labeled, unscaled distance matrix payloads", {
  values <- matrix(c(0, 2.5, 7, 2.5, 0, 4.25, 7, 4.25, 0), 3,
                   dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  input <- stats::as.dist(values)
  widget <- msnwidget(data = input)

  expect_identical(widget$x$dataset$distanceMatrix$type, "distance")
  expect_equal(unclass(unlist(widget$x$dataset$distanceMatrix$ids)), c("a", "b", "c"))
  expect_equal(unname(do.call(rbind, widget$x$dataset$distanceMatrix$matrix)), unname(values))

  wrapped <- msnwidget(data = list(
    name = "Wrapped",
    distanceMatrix = input,
    metadata = data.frame(id = c("a", "b", "c"), group = c("x", "y", "z"))
  ))
  expect_identical(wrapped$x$dataset$name, "Wrapped")
  expect_length(wrapped$x$dataset$metadata, 3)
  expect_error(msnwidget(data = input, kind = "fasta"), 'kind.*"matrix"')
  expect_error(msnwidget(data = structure(c(NA_real_, 1, 2), Size = 3L,
                                          Labels = c("a", "b", "c"),
                                          class = "dist")), "finite")
  expect_error(msnwidget(data = structure(numeric(), Size = 2L,
                                          Labels = c("a", "a"), class = "dist")),
               "unique")
  expect_error(msnwidget(data = structure(-1, Size = 2L, Labels = c("a", "b"),
                                          class = "dist")), "nonnegative")
  expect_error(msnwidget(data = structure(Inf, Size = 2L, Labels = c("a", "b"),
                                          class = "dist")), "finite")
  expect_error(msnwidget(data = structure(1, Size = 3L, Labels = c("a", "b", "c"),
                                          class = "dist")), "packed value length")
  expect_error(msnwidget(data = structure(1, Size = 2L, Labels = c("", "b"),
                                          class = "dist")), "nonempty")

  unlabeled <- stats::dist(matrix(c(0, 1, 1, 0), 2))
  fallback <- msnwidget(data = unlabeled)
  expect_equal(unclass(unlist(fallback$x$dataset$distanceMatrix$ids)), c("1", "2"))
  singleton <- structure(numeric(), Size = 1L, Labels = "only", class = "dist")
  expect_equal(nrow(do.call(rbind, msnwidget(data = singleton)$x$dataset$distanceMatrix$matrix)), 1)
  wrapped_dist <- msnwidget(data = list(distanceMatrix = list(
    matrix = input, ids = c("a", "b", "c"), type = "distance"
  )))
  expect_equal(unclass(unlist(wrapped_dist$x$dataset$distanceMatrix$ids)),
               c("a", "b", "c"))
  expect_error(msnwidget(data = list(distanceMatrix = list(
    matrix = input, ids = c("b", "a", "c"), type = "distance"
  ))), "match.*in order")
})

test_that("native numeric matrices validate IDs and preserve declared semantics", {
  x <- matrix(c(2.125, 0, 0, 2.125), 2,
              dimnames = list(c("b", "a"), c("a", "b")))
  widget <- msnwidget(data = x, metadata = data.frame(id = c("b", "a"), group = 1:2))
  expect_equal(unclass(unlist(widget$x$dataset$distanceMatrix$ids)), c("b", "a"))
  expect_equal(do.call(rbind, widget$x$dataset$distanceMatrix$matrix),
               matrix(c(0, 2.125, 2.125, 0), 2))
  expect_identical(widget$x$dataset$distanceMatrix$type, "distance")

  integer_matrix <- matrix(c(0L, 4L, 4L, 0L), 2,
                           dimnames = list(c("i1", "i2"), c("i1", "i2")))
  expect_equal(do.call(rbind, msnwidget(data = integer_matrix)$x$dataset$distanceMatrix$matrix),
               matrix(c(0, 4, 4, 0), 2))

  similarity <- matrix(c(1, .75, .75, 1), 2,
                       dimnames = list(c("s1", "s2"), c("s1", "s2")))
  wrapped <- msnwidget(data = list(distanceMatrix = list(
    matrix = similarity, type = "similarity", title = "Identity", unit = "fraction"
  )))
  expect_identical(wrapped$x$dataset$distanceMatrix$type, "similarity")
  expect_identical(wrapped$x$dataset$distanceMatrix$title, "Identity")
  expect_identical(wrapped$x$dataset$distanceMatrix$unit, "fraction")

  expect_error(msnwidget(data = matrix(0, 2, 2)), "row names")
  mismatch <- x
  colnames(mismatch) <- c("a", "other")
  expect_error(msnwidget(data = mismatch), "same sample IDs")
  duplicate_ids <- x
  rownames(duplicate_ids) <- c("a", "a")
  expect_error(msnwidget(data = duplicate_ids), "unique")
  expect_error(msnwidget(data = matrix(numeric(), 0, 0,
                                       dimnames = list(character(), character()))),
               "nonempty")
  expect_error(msnwidget(data = matrix(1:6, 2, 3,
                                       dimnames = list(c("a", "b"), c("a", "b", "c")))),
               "same sample IDs")
  asymmetric <- matrix(c(0, 2.125, 2.125, 0), 2,
                       dimnames = list(c("a", "b"), c("a", "b")))
  asymmetric[1, 2] <- 3
  expect_error(msnwidget(data = asymmetric), "symmetric")
  invalid_numeric <- matrix(c(0, NA_real_, NA_real_, 0), 2,
                            dimnames = list(c("a", "b"), c("a", "b")))
  expect_error(msnwidget(data = invalid_numeric), "finite")
  nonnumeric <- matrix(c("0", "1", "1", "0"), 2,
                       dimnames = list(c("a", "b"), c("a", "b")))
  expect_error(msnwidget(data = nonnumeric), "integer or double")
  expect_error(msnwidget(data = matrix(c(0, -1, -1, 0), 2,
                                       dimnames = list(c("a", "b"), c("a", "b")))),
               "nonnegative")
  wrong_similarity_diagonal <- similarity
  wrong_similarity_diagonal[1, 1] <- 0
  expect_error(msnwidget(data = list(distanceMatrix = list(
    matrix = wrong_similarity_diagonal, type = "similarity"
  ))), "diagonal")
  out_of_range_similarity <- similarity
  out_of_range_similarity[1, 2] <- out_of_range_similarity[2, 1] <- 1.2
  expect_error(msnwidget(data = list(distanceMatrix = list(
    matrix = out_of_range_similarity, type = "similarity"
  ))), "between 0 and 1")
  expect_error(msnwidget(data = list(distanceMatrix = list(
    matrix = similarity, ids = c("s2", "s1"), type = "similarity"
  ))), "match.*in order")

  one <- matrix(0, 1, 1, dimnames = list("only", "only"))
  one_payload <- msnwidget(data = one)$x$dataset$distanceMatrix
  expect_length(one_payload$ids, 1)
  expect_length(one_payload$matrix, 1)
  expect_length(one_payload$matrix[[1]], 1)
})

test_that("native matrices serialize one-element IDs and rows as JSON arrays", {
  matrix_input <- matrix(0, 1, 1, dimnames = list("only", "only"))
  widget <- msnwidget(data = matrix_input)
  path <- tempfile(fileext = ".html")
  on.exit(unlink(path), add = TRUE)
  htmlwidgets::saveWidget(widget, path, selfcontained = FALSE)
  html <- paste(readLines(path, warn = FALSE), collapse = "\n")
  expect_match(html, '"ids":\\["only"\\]')
  expect_match(html, '"matrix":\\[\\[0\\]\\]')
  expect_match(html, '"type":"distance"')

  precise <- matrix(c(0, 1.23456789012345, 1.23456789012345, 0), 2,
                    dimnames = list(c("a", "b"), c("a", "b")))
  precision_path <- tempfile(fileext = ".html")
  on.exit(unlink(precision_path), add = TRUE)
  htmlwidgets::saveWidget(msnwidget(data = precise), precision_path,
                          selfcontained = FALSE)
  precision_html <- paste(readLines(precision_path, warn = FALSE), collapse = "\n")
  expect_match(precision_html, "1\\.23456789012345")
})

test_that("DNAbin FASTA text survives htmlwidget serialization", {
  skip_if_not_installed("ape")
  dna <- ape::as.DNAbin(list(alpha = c("a", "n", "g"), beta = c("a", "c", "r")))
  widget <- msnwidget(data = dna)
  path <- tempfile(fileext = ".html")
  on.exit(unlink(path), add = TRUE)
  htmlwidgets::saveWidget(widget, path, selfcontained = FALSE)
  html <- paste(readLines(path, warn = FALSE), collapse = "\n")
  expect_match(html, '"fasta":">alpha\\\\nANG\\\\n>beta\\\\nACR"')
})

test_that("named aligned DNAbin inputs become FASTA without changing IDs or symbols", {
  skip_if_not_installed("ape")
  dna <- ape::as.DNAbin(list(
    alpha = c("a", "n", "g", "-"),
    beta = c("a", "c", "r", "-")
  ))
  widget <- msnwidget(data = dna, options = list(measure = list(mode = "count")))
  expect_identical(widget$x$dataset$fasta, ">alpha\nANG-\n>beta\nACR-")
  expect_identical(widget$x$options$measure$mode, "count")

  dna_matrix <- ape::as.DNAbin(rbind(alpha = c("a", "c"), beta = c("g", "t")))
  matrix_widget <- msnwidget(data = dna_matrix, kind = "fasta")
  expect_identical(matrix_widget$x$dataset$fasta, ">alpha\nAC\n>beta\nGT")
  wrapped <- msnwidget(datasets = list(list(
    name = "DNA", fasta = dna, metadata = data.frame(id = c("alpha", "beta"), group = 1:2)
  )))
  expect_identical(wrapped$x$datasets[[1]]$name, "DNA")
  expect_length(wrapped$x$datasets[[1]]$metadata, 2)

  expect_error(msnwidget(data = dna, kind = "matrix"), 'kind.*"fasta"')
  expect_error(msnwidget(data = ape::as.DNAbin(list(c("a", "c"), c("g", "t")))),
               "named list")
  duplicate <- ape::as.DNAbin(list(a = c("a", "c"), a = c("g", "t")))
  expect_error(msnwidget(data = duplicate), "unique")
  whitespace <- ape::as.DNAbin(list("bad id" = c("a", "c"), good = c("g", "t")))
  expect_error(msnwidget(data = whitespace), "whitespace")
  unequal <- ape::as.DNAbin(list(a = c("a", "c"), b = "g"))
  expect_error(msnwidget(data = unequal), "equally aligned")
  empty <- ape::as.DNAbin(list(a = character()))
  expect_error(msnwidget(data = empty), "nonempty")
  invalid <- ape::as.DNAbin(list(a = c("a", "z"), b = c("c", "g")))
  expect_error(msnwidget(data = invalid), "sample \"a\"")
})

test_that("native inputs work in disconnected and selectable collections", {
  skip_if_not_installed("ape")
  dna <- ape::as.DNAbin(list(a = c("a", "c"), b = c("a", "t")))
  distance <- stats::dist(structure(matrix(c(0, 2, 2, 0), 2,
                                           dimnames = list(c("c", "d"), c("c", "d")))))
  combined <- msnwidget(data = list(dna, distance))
  expect_length(combined$x$dataset$datasets, 2)
  expect_true(all(vapply(combined$x$dataset$datasets, function(x) {
    !is.null(x$fasta) || !is.null(x$distanceMatrix)
  }, logical(1))))

  selectable <- msnwidget(datasets = list(
    list(name = "alignment", fasta = dna),
    list(name = "distances", distanceMatrix = distance)
  ))
  expect_equal(vapply(selectable$x$datasets, `[[`, character(1), "name"),
               c("alignment", "distances"))
  expect_error(msnwidget(data = list(dna, structure(list(), class = "invalid"))),
               "entry 2")
})
