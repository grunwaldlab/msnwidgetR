#' Create a typed FASTA input for [msnwidget()].
#' @param text Inline FASTA text.
#' @return A typed FASTA input.
#' @export
msn_fasta <- function(text) .new_msn_input("fasta", text)

#' Create a typed VCF input for [msnwidget()].
#' @param text Inline VCF text.
#' @return A typed VCF input.
#' @export
msn_vcf <- function(text) .new_msn_input("vcf", text)

#' Create a typed pairwise matrix input for [msnwidget()].
#' @param x A named numeric matrix or base `dist`.
#' @param type `"distance"` or `"similarity"`.
#' @param title Optional measure title.
#' @param unit Optional measure unit.
#' @return A typed matrix input.
#' @export
msn_matrix <- function(x, type = c("distance", "similarity"), title = NULL, unit = NULL) {
  type <- match.arg(type)
  if (!is.matrix(x) && !inherits(x, "dist")) {
    stop("`x` must be a numeric matrix or `dist` object.", call. = FALSE)
  }
  if (inherits(x, "dist") && type != "distance") {
    stop("A `dist` object can only represent distance.", call. = FALSE)
  }
  .native_matrix_descriptor(x, type, title, unit)
  structure(list(x = x, type = type, title = title, unit = unit),
            class = "msn_matrix")
}

#' Create a typed `poppr::genclone` input for [msnwidget()].
#' @param x A `genclone` object.
#' @param method `"allelic_dissimilarity"` (default) or `"bruvo"`.
#' @param replen Named repeat lengths, required for Bruvo distance.
#' @param percent Divide allelic dissimilarity by ploidy times loci.
#' @return A typed genclone input.
#' @export
msn_genclone <- function(x, method = c("allelic_dissimilarity", "bruvo"),
                         replen = NULL, percent = FALSE) {
  method <- match.arg(method)
  if (!isS4(x) || !methods::is(x, "genclone")) {
    stop("`x` must inherit from the S4 class `genclone`.", call. = FALSE)
  }
  if (!is.logical(percent) || length(percent) != 1L || is.na(percent)) {
    stop("`percent` must be TRUE or FALSE.", call. = FALSE)
  }
  if (method == "bruvo") {
    if (is.null(replen)) stop("`replen` is required for Bruvo distance.", call. = FALSE)
    if (percent) stop("`percent` applies only to allelic dissimilarity.", call. = FALSE)
    loci <- adegenet::locNames(x)
    if (!is.numeric(replen) || is.null(names(replen)) || anyNA(replen) || any(!is.finite(replen)) ||
        any(replen <= 0) || any(replen != floor(replen)) ||
        anyDuplicated(names(replen)) ||
        !setequal(names(replen), loci)) {
      stop("`replen` must be positive integer lengths named for exactly these loci: ",
           paste(loci, collapse = ", "), ".", call. = FALSE)
    }
  } else if (!is.null(replen)) {
    stop("`replen` applies only to Bruvo distance.", call. = FALSE)
  }
  structure(list(x = x, method = method, replen = replen, percent = percent),
            class = "msn_genclone")
}

.new_msn_input <- function(type, value) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
    stop("Input text must be one nonempty character string.", call. = FALSE)
  }
  structure(list(value = value), class = paste0("msn_", type))
}

#' Create an interactive minimum spanning network widget
#'
#' `data` accepts one supported source or a list of selectable sources. A nested
#' plain list is one selectable view containing disconnected sources. Outer
#' list names label selectable views and associate metadata by name; unnamed
#' lists use `Dataset 1`, `Dataset 2`, etc. See the
#' [getting started guide](https://grunwaldlab.github.io/msnwidgetR/articles/getting_started.html).
#'
#' Obvious scalar FASTA/VCF text is inferred by content; use `msn_fasta()` or
#' `msn_vcf()` when input text is ambiguous or nested among other sources.
#' Supported sources include FASTA/VCF text or paths, distance JSON paths,
#' numeric distance matrices, `dist`, aligned `ape::DNAbin`, and typed inputs
#' created by `msn_fasta()`, `msn_vcf()`, `msn_matrix()`, or `msn_genclone()`.
#' A `genclone` is converted to allelic dissimilarity by default; wrap it in
#' [msn_genclone()] to request Bruvo distance with named locus repeat lengths.
#' In RStudio's Viewer, widgets fill the available window without padding.
#' In rendered HTML documents, they fill the available width and default to
#' `70vh` height.
#'
#' @param data One source or a plain list of selectable sources. A plain list
#'   nested as an outer element combines those sources in one disconnected view.
#' @param metadata One table/path for a single source, or a list corresponding
#'   to the outer `data` list. Named data require named metadata matched by key;
#'   unnamed data require an equally long unnamed metadata list.
#' @param options Browser widget options passed to JavaScript.
#' @return An `htmlwidget` containing the interactive MSN.
#' @examples
#' msnwidget(data = ">a\nACGT\n>b\nACGA")
#' msnwidget(data = list(
#'   One = msn_fasta(">a\nACGT\n>b\nACGA"),
#'   Two = msn_vcf("##fileformat=VCFv4.2\n...")
#' ))
#' @export
msnwidget <- function(data = NULL, metadata = NULL, options = list()) {
  if (!is.list(options) || is.data.frame(options) || isS4(options)) {
    stop("`options` must be a plain list.", call. = FALSE)
  }
  groups <- .normalize_msn_input_groups(data)
  group_metadata <- .match_msn_metadata(metadata, groups)
  color_fields <- character()
  datasets <- lapply(seq_along(groups), function(i) {
    group <- groups[[i]]
    metadata_i <- group_metadata[[i]]
    if (group$combined) {
      parts <- lapply(seq_along(group$inputs), function(j) {
        input <- .normalize_msn_leaf(group$inputs[[j]], paste0(group$path, "[[", j, "]]"))
        if (!is.null(metadata_i$parts[[j]])) input$metadata <- metadata_i$parts[[j]]
        extracted_part <- .extract_msn_color_by(input$metadata)
        input$metadata <- extracted_part$metadata
        color_fields <<- unique(c(color_fields, extracted_part$fields))
        input
      })
      result <- list(name = group$name, datasets = parts)
      if (!is.null(metadata_i$group)) result$metadata <- metadata_i$group
    } else {
      result <- .normalize_msn_leaf(group$inputs[[1L]], group$path)
      result$name <- group$name
      if (!is.null(metadata_i$group)) result$metadata <- metadata_i$group
    }
    extracted <- .extract_msn_color_by(result$metadata)
    result$metadata <- extracted$metadata
    color_fields <<- unique(c(color_fields, extracted$fields))
    result
  })
  # htmlwidgets JSON conversion unboxes length-one vectors unless wrapped in I().
  # The JavaScript option expects an array even when exactly one field is allowed.
  options$color_by_list <- if (length(color_fields)) I(color_fields) else NULL
  sizing <- .msnwidget_sizing()
  htmlwidgets::createWidget(
    name = "msnwidget",
    x = list(datasets = datasets, options = options),
    package = "msnwidgetR",
    width = sizing$width,
    height = sizing$height,
    sizingPolicy = sizing$policy
  )
}

.msnwidget_sizing <- function(in_rstudio = interactive() && nzchar(Sys.getenv("RSTUDIO"))) {
  if (isTRUE(in_rstudio)) {
    return(list(
      width = NULL,
      height = NULL,
      policy = htmlwidgets::sizingPolicy(
        viewer.fill = TRUE,
        viewer.padding = 0,
        viewer.defaultWidth = "100%",
        viewer.defaultHeight = "100%"
      )
    ))
  }
  list(
    width = "100%",
    height = "70vh",
    policy = htmlwidgets::sizingPolicy()
  )
}

.normalize_msn_input_groups <- function(data) {
  if (is.null(data)) return(list())
  if (.is_supported_msn_leaf(data)) {
    groups <- list(list(name = "Dataset 1", path = "data", combined = FALSE, inputs = list(data)))
    attr(groups, "outer_list") <- FALSE
    return(groups)
  }
  .assert_plain_list(data, "data")
  names_data <- names(data)
  named <- !is.null(names_data)
  if (!length(data)) {
    groups <- list()
    attr(groups, "input_names") <- if (named) names_data else NULL
    attr(groups, "outer_list") <- TRUE
    return(groups)
  }
  if (named) .validate_msn_names(names_data, "data")
  groups <- lapply(seq_along(data), function(i) {
    label <- if (named) names_data[[i]] else paste("Dataset", i)
    path <- if (named) paste0("data$", label) else paste0("data[[", i, "]]")
    value <- data[[i]]
    if (.is_plain_list(value)) {
      if (!length(value)) stop(path, " is an empty combined group.", call. = FALSE)
      nested <- which(vapply(value, .is_plain_list, logical(1)))
      if (length(nested)) {
        stop(path, "[[", nested[[1L]], "]] exceeds the supported nesting depth.", call. = FALSE)
      }
      list(name = label, path = path, combined = TRUE, inputs = unname(value))
    } else {
      list(name = label, path = path, combined = FALSE, inputs = list(value))
    }
  })
  labels <- vapply(groups, `[[`, character(1), "name")
  if (anyDuplicated(labels)) stop("Dataset display names must be unique.", call. = FALSE)
  attr(groups, "input_names") <- if (named) names_data else NULL
  attr(groups, "outer_list") <- TRUE
  groups
}

.is_supported_msn_leaf <- function(x) {
  inherits(x, "dist") || inherits(x, "DNAbin") ||
    (isS4(x) && methods::is(x, "genclone")) ||
    (is.character(x) && length(x) == 1L && !is.object(x)) ||
    (is.matrix(x) && !is.object(x)) ||
    inherits(x, c("msn_fasta", "msn_vcf", "msn_matrix", "msn_genclone"))
}

.is_plain_list <- function(x) {
  !isS4(x) && !is.object(x) && is.list(x)
}

.assert_plain_list <- function(x, path) {
  if (.is_plain_list(x)) return(invisible(NULL))
  classes <- class(x)
  label <- if (length(classes)) paste(classes, collapse = "/") else typeof(x)
  stop(path, ": Unsupported data class: ", label, ".", call. = FALSE)
}

.validate_msn_names <- function(x, path) {
  if (length(x) == 0L || anyNA(x) || any(!nzchar(trimws(x))) || anyDuplicated(x)) {
    stop(path, " names must be nonblank, non-missing, and unique.", call. = FALSE)
  }
}

.normalize_msn_leaf <- function(x, path) {
  if (inherits(x, "msn_fasta")) return(list(fasta = x$value))
  if (inherits(x, "msn_vcf")) return(list(vcf = x$value))
  if (inherits(x, "msn_matrix")) {
    return(list(distanceMatrix = .native_matrix_descriptor(
      x$x, x$type, x$title, x$unit
    )))
  }
  if (inherits(x, "msn_genclone")) return(.genclone_to_msn_dataset(x, path))
  if (isS4(x) && methods::is(x, "genclone")) {
    return(.genclone_to_msn_dataset(
      list(x = x, method = "allelic_dissimilarity", replen = NULL, percent = FALSE),
      path
    ))
  }
  if (isS4(x)) {
    stop(path, ": Unsupported data class: ", paste(class(x), collapse = "/"), ".", call. = FALSE)
  }
  if (inherits(x, "DNAbin")) return(list(fasta = .dnabin_to_fasta(x)))
  if (inherits(x, "dist")) return(list(distanceMatrix = .dist_to_msn_matrix(x)))
  if (is.matrix(x)) return(list(distanceMatrix = .numeric_matrix_to_msn_payload(x)))
  if (is.data.frame(x)) stop(path, " is a data frame; use it as `metadata`, not genetic input.", call. = FALSE)
  if (is.list(x)) {
    stop(path, ": Unsupported data class: ", paste(class(x), collapse = "/"), ".", call. = FALSE)
  }
  if (is.character(x) && length(x) == 1L && !is.na(x)) {
    if (file.exists(x)) return(.read_msn_dataset_path(x))
    if (grepl("^\\s*#", x) && grepl("#CHROM", x, fixed = TRUE)) return(list(vcf = x))
    if (grepl("(^|\\n)\\s*>", x)) return(list(fasta = x))
    stop(path, " is ambiguous character input; use msn_fasta() or msn_vcf() for inline text.", call. = FALSE)
  }
  stop(path, ": Unsupported data class: ", paste(class(x), collapse = "/"), ".", call. = FALSE)
}

.match_msn_metadata <- function(metadata, groups) {
  result <- lapply(groups, function(group) list(group = NULL, parts = NULL))
  if (is.null(metadata)) return(result)
  if (is.null(groups) || !length(groups)) {
    stop("`metadata` cannot be supplied without `data`.", call. = FALSE)
  }
  input_names <- attr(groups, "input_names")
  outer_list <- isTRUE(attr(groups, "outer_list"))
  if (length(groups) == 1L && !outer_list && !groups[[1L]]$combined &&
      (.is_metadata_table(metadata))) {
    result[[1L]]$group <- .normalize_msn_metadata(metadata)
    return(result)
  }

  metadata_is_table <- .is_metadata_table(metadata)
  if (length(groups) == 1L && !outer_list && groups[[1L]]$combined && metadata_is_table) {
    result[[1L]]$group <- .normalize_msn_metadata(metadata)
    return(result)
  }
  if (!.is_plain_list(metadata)) {
    if (!is.null(input_names)) {
      stop("Named `data` requires named `metadata` so tables can be matched by key.", call. = FALSE)
    }
    if (outer_list) {
      stop("Unnamed `data` requires an unnamed `metadata` list.", call. = FALSE)
    }
    stop("For multiple inputs, `metadata` must be a plain list matching `data`.", call. = FALSE)
  }

  data_named <- !is.null(input_names)
  metadata_names <- names(metadata)
  metadata_named <- !is.null(metadata_names)
  if (data_named) {
    if (!metadata_named) {
      stop("Named `data` requires named `metadata` so tables can be matched by key.", call. = FALSE)
    }
    .validate_msn_names(metadata_names, "metadata")
    unknown <- setdiff(metadata_names, input_names)
    if (length(unknown)) {
      stop("Unknown metadata name(s): ", paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    for (i in seq_along(groups)) {
      key <- input_names[[i]]
      if (!key %in% metadata_names) next
      result[[i]] <- .metadata_for_group(metadata[[key]], groups[[i]], paste0("metadata$", key))
    }
  } else {
    if (metadata_named) {
      stop("Unnamed `data` requires an unnamed `metadata` list.", call. = FALSE)
    }
    if (length(metadata) != length(groups)) {
      stop("Unnamed `metadata` must have the same length as `data`.", call. = FALSE)
    }
    for (i in seq_along(groups)) {
      result[[i]] <- .metadata_for_group(metadata[[i]], groups[[i]], paste0("metadata[[", i, "]]"))
    }
  }
  result
}

.metadata_for_group <- function(value, group, path) {
  if (is.null(value)) return(list(group = NULL, parts = NULL))
  if (.is_metadata_table(value)) {
    return(list(group = .normalize_msn_metadata(value), parts = NULL))
  }
  if (group$combined && .is_plain_list(value)) {
    if (!length(value) || length(value) != length(group$inputs)) {
      stop(path, " must contain one metadata table/path per combined source.", call. = FALSE)
    }
    return(list(group = NULL, parts = lapply(seq_along(value), function(j) {
      if (is.null(value[[j]])) return(NULL)
      if (!.is_metadata_table(value[[j]])) {
        stop(path, "[[", j, "]] must be a metadata data frame or file path.", call. = FALSE)
      }
      .normalize_msn_metadata(value[[j]])
    })))
  }
  stop(path, " must be a metadata data frame or delimited-file path.", call. = FALSE)
}

.is_metadata_table <- function(x) {
  is.data.frame(x) ||
    (is.character(x) && length(x) == 1L && !is.na(x) && file.exists(x))
}

.genclone_to_msn_dataset <- function(input, path) {
  if (!requireNamespace("poppr", quietly = TRUE) ||
      !requireNamespace("adegenet", quietly = TRUE)) {
    stop("Converting `genclone` requires optional packages `poppr` and `adegenet`; install them with install.packages(c(\"poppr\", \"adegenet\")).", call. = FALSE)
  }
  object <- input$x
  loci <- adegenet::locNames(object)
  if (identical(input$method, "bruvo")) {
    replen <- input$replen
    if (!is.numeric(replen) || is.null(names(replen)) || anyNA(replen) ||
        any(!is.finite(replen)) || any(replen <= 0) || any(replen != floor(replen)) ||
        anyDuplicated(names(replen)) || !setequal(names(replen), loci)) {
      stop(path, ": `replen` must be positive integer lengths named for exactly these loci: ",
           paste(loci, collapse = ", "), ".", call. = FALSE)
    }
    distances <- poppr::bruvo.dist(object, replen = replen[loci])
  } else {
    distances <- poppr::diss.dist(object, percent = input$percent)
  }
  payload <- tryCatch(
    .dist_to_msn_matrix(distances),
    error = function(error) {
      stop(path, ": genclone distance conversion failed: ",
           conditionMessage(error), call. = FALSE)
    }
  )
  matrix <- do.call(rbind, payload$matrix)
  distance_ids <- as.character(unlist(payload$ids, use.names = FALSE))
  rownames(matrix) <- colnames(matrix) <- distance_ids
  ids <- adegenet::indNames(object)
  .validate_native_ids(ids, "genclone individual names")
  if (!setequal(distance_ids, ids)) {
    stop(path, ": converted distance IDs do not match `genclone` individual names.", call. = FALSE)
  }
  matrix <- matrix[ids, ids, drop = FALSE]
  rownames(matrix) <- colnames(matrix) <- ids
  payload <- .numeric_matrix_to_msn_payload(
    matrix,
    type = "distance",
    title = if (input$method == "bruvo") "Bruvo distance" else "Allelic dissimilarity",
    unit = if (input$method == "bruvo") "Bruvo distance" else if (input$percent) "proportion" else "allelic differences"
  )
  strata <- tryCatch(as.data.frame(adegenet::strata(object)), error = function(e) NULL)
  if (is.null(strata) || !nrow(strata)) {
    strata <- data.frame(population = as.character(adegenet::pop(object)), stringsAsFactors = FALSE)
  }
  if (nrow(strata) != length(ids)) {
    stop(path, ": `genclone` strata do not match its individual IDs.", call. = FALSE)
  }
  metadata <- data.frame(id = ids, strata, check.names = FALSE, stringsAsFactors = FALSE)
  list(distanceMatrix = payload, metadata = .normalize_msn_metadata(metadata))
}

.validate_native_ids <- function(ids, source) {
  valid <- is.character(ids) && length(ids) > 0L && !anyNA(ids) &&
    all(nzchar(ids)) && !anyDuplicated(ids)
  if (!valid) {
    stop(source, " must have nonempty, unique, non-missing sample IDs.", call. = FALSE)
  }
  ids
}

.dist_to_msn_matrix <- function(x) {
  size <- attr(x, "Size", exact = TRUE)
  values <- unclass(x)
  if (length(size) != 1L || is.na(size) || !is.finite(size) ||
      size < 1 || size != as.integer(size)) {
    stop("`dist` input has an invalid Size attribute or packed value length.", call. = FALSE)
  }
  labels <- attr(x, "Labels", exact = TRUE)
  if (is.null(labels)) {
    labels <- as.character(seq_len(size))
  } else {
    labels <- .validate_native_ids(labels, "`dist` Labels")
    if (length(labels) != size) {
      stop("`dist` Labels length must match its Size.", call. = FALSE)
    }
  }
  if (length(values) != size * (size - 1L) / 2L) {
    stop("`dist` input has an invalid Size attribute or packed value length.", call. = FALSE)
  }
  if (!is.numeric(values) || anyNA(values) || any(!is.finite(values)) || any(values < 0)) {
    stop("`dist` values must be finite, nonnegative numbers without missing values.", call. = FALSE)
  }
  matrix <- as.matrix(structure(values, class = "dist", Size = size, Labels = labels,
                                Diag = FALSE, Upper = FALSE, method = attr(x, "method")))
  .numeric_matrix_to_msn_payload(matrix)
}

.native_matrix_ids <- function(x) {
  if (!is.matrix(x) || !is.numeric(x) || is.complex(x)) {
    stop("Native distance matrices must be integer or double matrices.", call. = FALSE)
  }
  ids <- rownames(x)
  columns <- colnames(x)
  ids <- .validate_native_ids(ids, "Native matrix row names")
  columns <- .validate_native_ids(columns, "Native matrix column names")
  if (length(ids) != nrow(x) || length(columns) != ncol(x) ||
      !setequal(ids, columns)) {
    stop("Native matrix row and column names must contain the same sample IDs.", call. = FALSE)
  }
  ids
}

.numeric_matrix_to_msn_payload <- function(x, type = "distance", title = NULL, unit = NULL) {
  ids <- .native_matrix_ids(x)
  if (nrow(x) != ncol(x) || !nrow(x)) {
    stop("Native distance matrices must be nonempty and square.", call. = FALSE)
  }
  x <- x[ids, ids, drop = FALSE]
  if (anyNA(x) || any(!is.finite(x))) {
    stop("Native distance matrices must contain only finite numeric values.", call. = FALSE)
  }
  if (!identical(type, "distance") && !identical(type, "similarity")) {
    stop('Native matrix type must be "distance" or "similarity".', call. = FALSE)
  }
  if (!is.null(title) && (!is.character(title) || length(title) != 1L || is.na(title))) {
    stop("Matrix title must be one non-missing string.", call. = FALSE)
  }
  if (!is.null(unit) && (!is.character(unit) || length(unit) != 1L || is.na(unit))) {
    stop("Matrix unit must be one non-missing string.", call. = FALSE)
  }
  if (!identical(x, t(x))) {
    stop("Native distance matrices must be exactly symmetric after matching row and column IDs.", call. = FALSE)
  }
  expected_diagonal <- if (identical(type, "similarity")) 1 else 0
  if (any(diag(x) != expected_diagonal)) {
    stop("Native ", type, " matrix must have a diagonal of ", expected_diagonal, ".", call. = FALSE)
  }
  if (identical(type, "distance") && any(x < 0)) {
    stop("Native distance matrices must be nonnegative.", call. = FALSE)
  }
  if (identical(type, "similarity") && any(x < 0 | x > 1)) {
    stop("Native similarity matrices must contain values between 0 and 1.", call. = FALSE)
  }
  rows <- lapply(seq_len(nrow(x)), function(i) I(as.numeric(x[i, ])))
  payload <- list(ids = I(ids), matrix = rows, type = type)
  if (!is.null(title)) payload$title <- title
  if (!is.null(unit)) payload$unit <- unit
  payload
}

.native_matrix_descriptor <- function(x, type = "distance", title = NULL, unit = NULL) {
  if (inherits(x, "dist")) {
    if (!identical(type, "distance")) {
      stop("A `dist` object represents distances and cannot be declared as similarity.", call. = FALSE)
    }
    payload <- .dist_to_msn_matrix(x)
    if (!is.null(title)) payload$title <- title
    if (!is.null(unit)) payload$unit <- unit
    return(payload)
  }
  .numeric_matrix_to_msn_payload(x, type, title, unit)
}

.dnabin_to_fasta <- function(x) {
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("Converting `DNAbin` requires the optional `ape` package; install it with install.packages(\"ape\").", call. = FALSE)
  }
  ids <- names(x)
  if (is.null(ids) && is.matrix(x)) ids <- rownames(x)
  if (is.null(ids) || !length(ids)) {
    stop("`DNAbin` input must be a named list of sequences or a matrix with row names.", call. = FALSE)
  }
  .validate_native_ids(ids, "`DNAbin` sample names")
  if (any(grepl("[[:space:][:cntrl:]]", ids))) {
    stop("`DNAbin` sample names cannot contain whitespace or control characters; rename them to preserve FASTA IDs.", call. = FALSE)
  }
  sequences <- tryCatch(
    as.character(x),
    error = function(error) stop("Could not decode `DNAbin` sequences: ", conditionMessage(error), call. = FALSE)
  )
  if (is.matrix(sequences)) {
    if (nrow(sequences) != length(ids)) {
      stop("`DNAbin` matrix row names must match its number of sequences.", call. = FALSE)
    }
    sequences <- lapply(seq_len(nrow(sequences)), function(i) sequences[i, ])
  } else if (!is.list(sequences)) {
    stop("`DNAbin` must contain aligned sequences; wrap one sequence in a named list or one-row alignment.", call. = FALSE)
  }
  if (length(sequences) != length(ids) || !length(sequences)) {
    stop("`DNAbin` sample names must match the number of sequences.", call. = FALSE)
  }
  widths <- lengths(sequences)
  if (!length(widths) || any(widths == 0L) || length(unique(widths)) != 1L) {
    stop("`DNAbin` sequences must be nonempty and equally aligned.", call. = FALSE)
  }
  valid_symbols <- strsplit("ACGTNRYWSKMBDHV?.-", "", fixed = TRUE)[[1L]]
  records <- vapply(seq_along(sequences), function(i) {
    if (anyNA(sequences[[i]])) {
      stop("`DNAbin` sequence for sample \"", ids[i], "\" contains missing symbols.", call. = FALSE)
    }
    sequence <- toupper(paste(sequences[[i]], collapse = ""))
    if (any(!strsplit(sequence, "", fixed = TRUE)[[1L]] %in% valid_symbols)) {
      stop("`DNAbin` sequence for sample \"", ids[i], "\" contains missing or unsupported symbols.", call. = FALSE)
    }
    paste0(">", ids[i], "\n", sequence)
  }, character(1))
  paste(records, collapse = "\n")
}

.normalize_msn_metadata <- function(metadata) {
  if (is.data.frame(metadata)) {
    records <- lapply(seq_len(nrow(metadata)), function(i) {
      as.list(metadata[i, , drop = FALSE])
    })
    return(records)
  }

  if (is.character(metadata) && length(metadata) == 1L && file.exists(metadata)) {
    separator <- if (grepl("\\.csv$", metadata, ignore.case = TRUE)) "," else "\t"
    table <- utils::read.table(metadata, header = TRUE, sep = separator,
                               check.names = FALSE, quote = "\"",
                               comment.char = "", stringsAsFactors = FALSE,
                               na.strings = c("", "NA"))
    return(lapply(seq_len(nrow(table)), function(i) as.list(table[i, , drop = FALSE])))
  }
  stop("Metadata must be a data frame or a path to a delimited text file.", call. = FALSE)
}

.extract_msn_color_by <- function(metadata) {
  fields <- character()
  extract <- function(value) {
    if (is.data.frame(value)) {
      if (!"color_by" %in% names(value)) {
        return(value)
      }
      entries <- as.character(value$color_by)
      fields <<- unique(c(fields, unlist(strsplit(entries[!is.na(entries)], "[;,]"))))
      value$color_by <- NULL
      return(value)
    }
    if (!is.list(value) || !length(value)) return(value)
    if (!is.null(value$data) && length(value) <= 4L) {
      if (is.character(value$data) && any(grepl("(^|[\t,])color_by([\t,]|$)", value$data[1L]))) {
        parsed <- utils::read.table(
          text = paste(value$data, collapse = "\n"),
          header = TRUE,
          sep = if (grepl("\t", value$data[1L], fixed = TRUE)) "\t" else ",",
          quote = "\"",
          comment.char = "",
          check.names = FALSE,
          stringsAsFactors = FALSE,
          na.strings = c("", "NA")
        )
        result <- extract(parsed)
        value$data <- lapply(seq_len(nrow(result)), function(i) as.list(result[i, , drop = FALSE]))
        return(value)
      }
      value$data <- extract(value$data)
      return(value)
    }
    if (all(vapply(value, function(row) is.list(row) && any(c("id", "color_by") %in% names(row)), logical(1)))) {
      return(lapply(value, function(row) {
        if (!is.null(row$color_by)) {
          entries <- as.character(row$color_by)
          fields <<- unique(c(fields, unlist(strsplit(entries[!is.na(entries)], "[;,]"))))
          row$color_by <- NULL
        }
        row
      }))
    }
    lapply(value, extract)
  }
  cleaned <- extract(metadata)
  fields <- trimws(fields[nzchar(trimws(fields))])
  list(metadata = cleaned, fields = unique(fields))
}

.read_msn_dataset_path <- function(path) {
  lower <- tolower(path)
  kind <- if (grepl("\\.vcf(\\.gz)?$", lower)) {
      "vcf"
    } else if (grepl("\\.(fa|fasta|fas|fna)(\\.gz)?$", lower)) {
      "fasta"
    } else if (grepl("\\.(json|matrix)$", lower)) {
      "matrix"
    } else NULL
  if (is.null(kind)) {
    stop("Could not infer input type from: ", path, call. = FALSE)
  }
  if (kind == "matrix") {
    input <- jsonlite::fromJSON(path, simplifyVector = FALSE)
    if (!is.list(input) || is.null(input$ids) || is.null(input$matrix)) {
      stop("Distance JSON must contain `ids` and `matrix`.", call. = FALSE)
    }
    return(list(distanceMatrix = input))
  }

  if (grepl("\\.(vcf|fa|fasta|fas|fna)\\.gz$", lower)) {
    connection <- gzfile(path, open = "rt")
    on.exit(close(connection), add = TRUE)
    text <- paste(readLines(connection, warn = FALSE), collapse = "\n")
  } else {
    text <- paste(readLines(path, warn = FALSE), collapse = "\n")
  }

  stats::setNames(list(text), kind)
}
