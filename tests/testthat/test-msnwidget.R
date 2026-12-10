test_that("the widget always emits one datasets payload", {
  expected_sizing <- .msnwidget_sizing()
  empty <- msnwidget()
  expect_identical(empty$x$datasets, list())
  expect_identical(empty$width, expected_sizing$width)
  expect_identical(empty$height, expected_sizing$height)

  one <- msnwidget(data = msn_fasta(">a\nACGT\n>b\nACGA"))
  expect_s3_class(one, "htmlwidget")
  expect_identical(one$width, expected_sizing$width)
  expect_identical(one$height, expected_sizing$height)
  expect_length(one$x$datasets, 1)
  expect_identical(one$x$datasets[[1]]$name, "Dataset 1")
  expect_identical(one$x$datasets[[1]]$fasta, ">a\nACGT\n>b\nACGA")

  expect_error(msnwidget(metadata = data.frame(id = "a")), "without `data`")
  expect_identical(msnwidget(data = ">a\nACGT")$x$datasets[[1]]$fasta,
                   ">a\nACGT")
  expect_error(msnwidget(data = ">a\nACGT", name = "legacy"), "unused argument")
  expect_error(msnwidget(datasets = list()), "unused argument")
  expect_error(msnwidget(data = ">a\nACGT", kind = "fasta"), "unused argument")
})

test_that("RStudio Viewer sizing fills the preview without padding", {
  sizing <- .msnwidget_sizing(in_rstudio = TRUE)
  expect_null(sizing$width)
  expect_null(sizing$height)
  expect_true(sizing$policy$viewer$fill)
  expect_identical(sizing$policy$viewer$padding, 0)
  expect_identical(sizing$policy$viewer$defaultWidth, "100%")
  expect_identical(sizing$policy$viewer$defaultHeight, "100%")

  documentation <- .msnwidget_sizing(in_rstudio = FALSE)
  expect_identical(documentation$width, "100%")
  expect_identical(documentation$height, "70vh")
})

test_that("plain outer lists mean selectable datasets and nested lists combine", {
  a <- msn_fasta(">a\nACGT\n>b\nACGA")
  b <- msn_fasta(">a\nACGT\n>c\nACGG")

  unnamed <- msnwidget(data = list(a, b))
  expect_equal(vapply(unnamed$x$datasets, `[[`, character(1), "name"),
               c("Dataset 1", "Dataset 2"))

  named <- msnwidget(data = list(Spring = a, Autumn = b))
  expect_equal(vapply(named$x$datasets, `[[`, character(1), "name"),
               c("Spring", "Autumn"))

  combined <- msnwidget(data = list(Combined = list(a, b), Separate = a))
  expect_equal(vapply(combined$x$datasets, `[[`, character(1), "name"),
               c("Combined", "Separate"))
  expect_length(combined$x$datasets[[1]]$datasets, 2)
  expect_identical(combined$x$datasets[[2]]$fasta, a$value)

  unnamed_combined <- msnwidget(data = list(list(a, b), a))
  expect_identical(unnamed_combined$x$datasets[[1]]$name, "Dataset 1")
  expect_length(unnamed_combined$x$datasets[[1]]$datasets, 2)
  singleton_combined <- msnwidget(data = list(Only = list(a)))
  expect_length(singleton_combined$x$datasets[[1]]$datasets, 1)
  expect_identical(singleton_combined$x$datasets[[1]]$name, "Only")

  expect_length(msnwidget(data = list())$x$datasets, 0)
  expect_error(msnwidget(data = list(A = list())), "empty combined group")
  expect_error(msnwidget(data = list(A = list(a, list(b)))),
                         "data\\$A\\[\\[2\\]\\].*nesting depth")
  expect_error(msnwidget(data = list(A = a, A = b)), "unique")
  expect_error(msnwidget(data = setNames(list(a, b), c("A", ""))), "nonblank")
  expect_error(msnwidget(data = structure(list(a), class = "odd_list")),
               "Unsupported data class: odd_list")
  expect_error(msnwidget(data = list(A = structure(list(a), class = "odd_list"))),
               "data\\$A.*Unsupported data class: odd_list")
  expect_error(msnwidget(data = list(A = data.frame(id = "a"))), "data frame")
  expect_error(msnwidget(data = structure(1, class = "odd_object")),
               "Unsupported data class: odd_object")
  expect_error(msnwidget(data = list(A = a, B = structure(1, class = "odd_object"))),
               "data\\$B.*Unsupported data class: odd_object")
})

test_that("metadata matches named datasets by key and unnamed datasets by position", {
  a <- msn_fasta(">a\nACGT\n>b\nACGA")
  b <- msn_fasta(">c\nACGT\n>d\nACGA")
  spring <- data.frame(id = c("a", "b"), season = "spring")
  autumn <- data.frame(id = c("c", "d"), season = "autumn")

  named <- msnwidget(
    data = list(Spring = a, Autumn = b),
    metadata = list(Autumn = autumn, Spring = spring)
  )
  spring_rows <- named$x$datasets[[1]]$metadata
  autumn_rows <- named$x$datasets[[2]]$metadata
  expect_identical(spring_rows[[1]]$season, "spring")
  expect_identical(autumn_rows[[1]]$season, "autumn")

  partial <- msnwidget(data = list(Spring = a, Autumn = b),
                       metadata = list(Spring = spring))
  expect_null(partial$x$datasets[[2]]$metadata)

  unnamed <- msnwidget(data = list(a, b), metadata = list(autumn, spring))
  expect_identical(unnamed$x$datasets[[1]]$metadata[[1]]$season, "autumn")
  expect_identical(unnamed$x$datasets[[2]]$metadata[[1]]$season, "spring")
  with_null <- msnwidget(data = list(a, b), metadata = list(NULL, autumn))
  expect_null(with_null$x$datasets[[1]]$metadata)
  expect_identical(with_null$x$datasets[[2]]$metadata[[1]]$season, "autumn")

  combined <- msnwidget(
    data = list(Combo = list(a, b)),
    metadata = list(Combo = list(spring, autumn))
  )
  expect_identical(combined$x$datasets[[1]]$datasets[[1]]$metadata[[1]]$season, "spring")
  expect_identical(combined$x$datasets[[1]]$datasets[[2]]$metadata[[1]]$season, "autumn")

  group_table <- data.frame(id = c("a", "b"), group = c("X", "Y"))
  group_metadata <- msnwidget(
    data = list(Combo = list(a, b)),
    metadata = list(Combo = group_table)
  )
  expect_length(group_metadata$x$datasets[[1]]$metadata, 2)

  repeated_a <- msn_fasta(">same\nACGT\n>other-a\nACGA")
  repeated_b <- msn_fasta(">same\nACGT\n>other-b\nACGG")
  combined_shared <- msnwidget(
    data = list(Shared = list(repeated_a, repeated_b)),
    metadata = list(Shared = data.frame(id = "same", group = "shared"))
  )
  expect_identical(combined_shared$x$datasets[[1]]$metadata[[1]]$id, "same")
  expect_length(combined_shared$x$datasets[[1]]$datasets, 2)

  per_source_shared <- msnwidget(
    data = list(Shared = list(repeated_a, repeated_b)),
    metadata = list(Shared = list(
      data.frame(id = "same", group = "first"),
      data.frame(id = "same", group = "second")
    ))
  )
  expect_identical(
    per_source_shared$x$datasets[[1]]$datasets[[1]]$metadata[[1]]$group,
    "first"
  )
  expect_identical(
    per_source_shared$x$datasets[[1]]$datasets[[2]]$metadata[[1]]$group,
    "second"
  )

  color <- msnwidget(data = list(A = a, B = b), metadata = list(
    A = data.frame(id = c("a", "b"), color_by = "season", season = "spring"),
    B = data.frame(id = c("c", "d"), color_by = "region", region = "north")
  ))
  expect_equal(unclass(color$x$options$color_by_list), c("season", "region"))
  expect_false("color_by" %in% names(color$x$datasets[[1]]$metadata[[1]]))
  expect_identical(color$x$datasets[[1]]$metadata[[1]]$season, "spring")

  expect_error(msnwidget(data = list(A = a, B = b), metadata = list(spring, autumn)),
               "requires named `metadata`")
  expect_error(msnwidget(data = list(a, b), metadata = list(A = spring, B = autumn)),
               "requires an unnamed")
  expect_error(msnwidget(data = list(A = a), metadata = spring),
               "requires named `metadata`")
  expect_error(msnwidget(data = list(A = a), metadata = list(Other = spring)),
               "Unknown metadata")
  expect_error(msnwidget(data = list(A = a, B = b), metadata = list(A = spring, A = autumn)),
               "unique")
  expect_error(msnwidget(data = list(a, b), metadata = list(spring)),
               "same length")
  expect_error(msnwidget(data = list(Combo = list(a, b)),
                         metadata = list(Combo = list(spring))),
               "one metadata table/path per combined source")
})

test_that("file paths, typed sequence inputs, and native distance inputs normalize", {
  fasta_file <- tempfile(fileext = ".fasta")
  writeLines(c(">alpha", "ACGT", ">beta", "ACGA"), fasta_file)
  on.exit(unlink(fasta_file), add = TRUE)
  expect_identical(msnwidget(data = fasta_file)$x$datasets[[1]]$fasta,
                   ">alpha\nACGT\n>beta\nACGA")

  vcf <- paste(c(
    "##fileformat=VCFv4.2",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb",
    "1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1"
  ), collapse = "\n")
  expect_identical(msnwidget(data = msn_vcf(vcf))$x$datasets[[1]]$vcf, vcf)

  compressed <- tempfile(fileext = ".vcf.gz")
  con <- gzfile(compressed, "wt")
  writeLines(vcf, con)
  close(con)
  on.exit(unlink(compressed), add = TRUE)
  expect_identical(msnwidget(data = compressed)$x$datasets[[1]]$vcf, vcf)

  zip <- tempfile(fileext = ".zip")
  utils::zip(zip, fasta_file, flags = "-j")
  on.exit(unlink(zip), add = TRUE)
  expect_error(msnwidget(data = zip), "Could not infer input type")

  matrix_file <- tempfile(fileext = ".json")
  writeLines('{"ids":["a","b"],"matrix":[[0,0.2],[0.2,0]]}', matrix_file)
  on.exit(unlink(matrix_file), add = TRUE)
  expect_equal(unlist(msnwidget(data = matrix_file)$x$datasets[[1]]$distanceMatrix$ids),
               c("a", "b"))

  d <- stats::dist(structure(matrix(c(0, 2, 2, 0), 2,
                                    dimnames = list(c("a", "b"), c("a", "b")))))
  expect_identical(msnwidget(data = d)$x$datasets[[1]]$distanceMatrix$type, "distance")

  similarity <- matrix(c(1, .75, .75, 1), 2,
                       dimnames = list(c("a", "b"), c("a", "b")))
  sim <- msnwidget(data = msn_matrix(similarity, "similarity",
                                     title = "Identity", unit = "fraction"))
  expect_identical(sim$x$datasets[[1]]$distanceMatrix$type, "similarity")
  expect_identical(sim$x$datasets[[1]]$distanceMatrix$title, "Identity")
  expect_identical(sim$x$datasets[[1]]$distanceMatrix$unit, "fraction")

  invalid <- matrix(c(0, 1, 1, 0), 2,
                    dimnames = list(c("a", "b"), c("a", "b")))
  invalid[1, 2] <- 3
  expect_error(msnwidget(data = invalid), "symmetric")
  expect_error(msnwidget(data = msn_matrix(as.matrix(d), "similarity")), "diagonal")
})

test_that("the published P. rubi demo data is bundled and wired for display", {
  vcf_path <- system.file("extdata", "prubi_gbs.vcf.gz", package = "msnwidgetR")
  metadata_path <- system.file(
    "extdata", "population_data.gbs.txt", package = "msnwidgetR"
  )
  expect_true(file.exists(vcf_path))
  expect_true(file.exists(metadata_path))

  metadata <- read.delim(
    metadata_path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  metadata$color_by <- "State"
  widget <- msnwidget(
    data = vcf_path,
    metadata = metadata,
    options = list(
      distanceCutoff = 10,
      measure = list(
        mode = "count",
        title = "Different genotype calls",
        unit = "genotype calls"
      )
    )
  )

  dataset <- widget$x$datasets[[1]]
  lines <- strsplit(dataset$vcf, "\n", fixed = TRUE)[[1]]
  header <- strsplit(lines[grep("^#CHROM\t", lines)[1]], "\t", fixed = TRUE)[[1]]
  expect_length(header[-seq_len(9)], 94)
  expect_equal(sum(!startsWith(lines, "#")), 615)
  expect_length(dataset$metadata, 94)
  expect_identical(dataset$metadata[[1]]$State, metadata$State[[1]])
  expect_false("color_by" %in% names(dataset$metadata[[1]]))
  expect_identical(unclass(widget$x$options$color_by_list), "State")
  expect_match(
    htmlwidgets:::toJSON(widget$x),
    '"color_by_list":\\["State"\\]'
  )
  expect_identical(widget$x$options$distanceCutoff, 10)
  expect_identical(widget$x$options$measure$mode, "count")
})

test_that("DNAbin is recognized as a typed input before list classification", {
  skip_if_not_installed("ape")
  dna <- ape::as.DNAbin(list(alpha = c("a", "c"), beta = c("g", "t")))
  widget <- msnwidget(data = dna)
  expect_identical(widget$x$datasets[[1]]$fasta, ">alpha\nAC\n>beta\nGT")
})

test_that("genclone inputs use an explicit distance and preserve individual metadata", {
  skip_if_not_installed("poppr")
  loadNamespace("poppr")
  data(monpop, package = "poppr")
  x <- monpop[seq_len(8)]
  converted <- msnwidget(data = x)
  dataset <- converted$x$datasets[[1]]
  expect_identical(dataset$distanceMatrix$title, "Allelic dissimilarity")
  expect_equal(length(dataset$distanceMatrix$ids), 8)
  expect_true(all(vapply(dataset$metadata, function(row) !is.null(row$id), logical(1))))

  repeat_lengths <- c(CHMFc4 = 7, CHMFc5 = 2, CHMFc12 = 4, SEA = 4,
                      SED = 4, SEE = 2, SEG = 6, SEI = 3, SEL = 4,
                      SEN = 2, SEP = 4, SEQ = 2, SER = 4)
  bruvo <- msnwidget(data = list(
    Bruvo = msn_genclone(x, method = "bruvo", replen = repeat_lengths)
  ))
  expect_identical(bruvo$x$datasets[[1]]$distanceMatrix$title, "Bruvo distance")
  expect_error(msn_genclone(x, method = "bruvo"), "`replen` is required")
  expect_error(msn_genclone(x, method = "bruvo", replen = c(a = 2)), "exactly these loci")
  expect_error(msn_genclone(x, method = "bruvo", replen = as.character(repeat_lengths)),
               "positive integer lengths")
  expect_error(msn_genclone(x, replen = repeat_lengths), "only to Bruvo")
})

test_that("widget options and browser assets remain available", {
  widget <- msnwidget(data = msn_fasta(">a\nACGT\n>b\nACGA"),
                      options = list(measure = list(mode = "count")))
  expect_identical(widget$x$options$measure$mode, "count")

  asset_dir <- system.file("htmlwidgets/lib/msnwidget-0.0.0",
                           package = "msnwidgetR")
  expect_true(file.exists(file.path(asset_dir, "msnwidget.umd.min.js")))
  expect_false(file.exists(file.path(asset_dir, "msnwidget.min.js")))
  expect_true(file.exists(file.path(asset_dir, "msnwidget.css")))
  bundle <- readLines(file.path(asset_dir, "msnwidget.umd.min.js"), warn = FALSE)
  expect_true(any(grepl(">Repulsion <input", bundle, fixed = TRUE)))
  expect_true(any(grepl(">Max range <input", bundle, fixed = TRUE)))
  expect_true(any(grepl("repulsion-distance", bundle, fixed = TRUE)))
  expect_true(any(grepl("Refresh layout", bundle, fixed = TRUE)))
  expect_true(any(grepl("refresh-layout", bundle, fixed = TRUE)))
  expect_true(any(grepl('max="1025"', bundle, fixed = TRUE)))
  expect_true(any(grepl('aria-valuetext="Unlimited"', bundle, fixed = TRUE)))
  expect_false(any(grepl("repulsion-unlimited", bundle, fixed = TRUE)))
  expect_true(any(grepl("Invalid gzip member boundary.", bundle, fixed = TRUE)))
  expect_true(any(grepl('min="0.05"', bundle, fixed = TRUE)))
})
