# Internal null-coalescing helper.
`%||%` <- function(x, y) if (is.null(x)) y else x

#' Create an interactive minimum spanning network widget
#'
#' Create an interactive minimum spanning network (MSN) widget from sequence,
#' variant, or pairwise distance data. The widget is implemented by the
#' JavaScript package
#' [`msnwidget`](https://github.com/grunwaldlab/msnwidget) and can be displayed
#' in RStudio, R Markdown, Quarto, or saved as an HTML document.
#'
#' For a tutorial and runnable examples, see the
#' [getting started guide](https://grunwaldlab.github.io/msnwidgetR/articles/getting_started.html)
#' and [examples](https://grunwaldlab.github.io/msnwidgetR/articles/examples.html).
#'
#' @param name Optional display name for the dataset shown in the widget.
#' @param data Input text, a file path, a vector of paths, a dataset object, a
#'   named `dist`, a named numeric distance matrix, or an aligned `ape::DNAbin`.
#'   Unlabeled `dist` objects use the IDs `"1"`, `"2"`, etc. Numeric matrices
#'   must be named, square, symmetric distance matrices with zero diagonals.
#'   Use a dataset descriptor with `distanceMatrix = list(matrix = x,
#'   type = "similarity")` for similarity data or to attach matrix title/unit
#'   annotations. Native distances are passed through without scaling.
#'   Multiple paths are combined into one disconnected dataset.
#' @param kind Input format for a character `data` value. Supported values are
#'   `"fasta"`, `"vcf"`, and `"matrix"`. A compatible `"matrix"` or `"fasta"`
#'   hint may also be used with native objects. For legacy matrix payloads, the
#'   diagonal determines distance versus similarity when `type` is omitted.
#' @param metadata Optional data frame, metadata path, or named list of data
#'   frames/paths. ID columns are detected in JavaScript by matching cells to
#'   loaded sample IDs. Metadata rows without matching samples may be reported
#'   by the widget.
#' @param options A list of widget options, such as network metric and
#'   algorithm. The generic JavaScript widget also accepts
#'   `measure = list(mode = "count", title = ..., unit = ...)` (or
#'   `mode = "proportion"`) for FASTA/VCF sequence networks; this setting is
#'   passed through unchanged. Consult the JavaScript package documentation for
#'   supported options and their scientific interpretation.
#' @param datasets Optional list of datasets. Each dataset is a named list with
#'   a display `name`, one supported input field (`fasta`, `vcf`, or
#'   `distanceMatrix`), and optional `metadata`. Native aligned `DNAbin`
#'   objects may be supplied in `fasta`; `dist` or numeric matrices may be
#'   supplied in `distanceMatrix`. Use this argument to provide multiple
#'   selectable datasets in one widget.
#'
#' @return An `htmlwidget` containing the interactive MSN visualization. It can
#'   be displayed in an interactive R session or embedded in HTML output.
#'
#' @examples
#' fasta <- c(">sample-a", "ACGT", ">sample-b", "ACGA")
#' metadata <- data.frame(id = c("sample-a", "sample-b"), group = c("A", "B"))
#' msnwidget(
#'   data = paste(fasta, collapse = "\n"),
#'   kind = "fasta",
#'   metadata = metadata
#' )
#'
#' # Native distance objects and alignments can be supplied directly:
#' # msnwidget(data = stats::dist(named_features))
#' # msnwidget(data = ape::read.dna("aligned.fasta", format = "fasta"))
#'
#' @export

msnwidget <- function(name = NULL, data = NULL, kind = NULL, metadata = NULL, options = NULL, datasets = NULL) {
  if (!is.null(datasets) && !is.null(data)) {
    stop("Supply either `data` or `datasets`, not both.", call. = FALSE)
  }

  if (is.null(options)) {
    options <- list()
  } else if (!is.list(options) || is.data.frame(options)) {
    stop("`options` must be a list.", call. = FALSE)
  }
  color_by_list <- character()
  if (!is.null(datasets)) {
    if (!is.list(datasets)) {
      stop("`datasets` must be a list.", call. = FALSE)
    }
    normalized <- lapply(datasets, .normalize_msn_dataset)
    extracted <- lapply(normalized, function(dataset) .extract_msn_color_by(dataset$metadata))
    output <- list(datasets = Map(function(dataset, result) {
      dataset$metadata <- result$metadata
      dataset
    }, normalized, extracted))
    color_by_list <- unique(unlist(lapply(extracted, `[[`, "fields")))
  } else if (is.null(data)) {
    output <- list(dataset = list(name = name %||% "Dataset"))
  } else if (.is_msn_collection(data)) {
    parts <- .normalize_msn_collection(data, kind)
    extracted <- .extract_msn_color_by(.normalize_msn_metadata(metadata))
    output <- list(dataset = list(
      name = name %||% "Combined dataset",
      datasets = parts,
      metadata = extracted$metadata
    ))
    color_by_list <- extracted$fields
  } else if (is.character(data) && is.null(dim(data)) && length(data) > 1L && identical(kind, "fasta")) {
    fasta_inputs <- lapply(data, function(item) .normalize_msn_dataset(item, kind)$fasta)
    extracted <- .extract_msn_color_by(.normalize_msn_metadata(metadata))
    output <- list(dataset = list(
      name = name %||% "Combined dataset",
      fasta = .combine_msn_fasta(fasta_inputs),
      metadata = extracted$metadata
    ))
    color_by_list <- extracted$fields
  } else if (is.character(data) && is.null(dim(data)) && length(data) > 1L) {
    extracted <- .extract_msn_color_by(.normalize_msn_metadata(metadata))
    output <- list(dataset = list(
      name = name %||% "Combined dataset",
      datasets = lapply(data, function(item) .normalize_msn_dataset(item, kind)),
      metadata = extracted$metadata
    ))
    color_by_list <- extracted$fields
  } else {
    output <- list(dataset = .normalize_msn_dataset(data, kind, metadata))
    output$dataset$name <- name %||% output$dataset$name %||% "Dataset"
    extracted <- .extract_msn_color_by(output$dataset$metadata)
    output$dataset$metadata <- extracted$metadata
    color_by_list <- extracted$fields
  }

  options$color_by_list <- if (length(color_by_list)) color_by_list else NULL

  htmlwidgets::createWidget(
    name = "msnwidget",
    x = c(output, list(options = options)),
    package = "msnwidgetR"
  )
}

.normalize_msn_dataset <- function(data, kind = NULL, metadata = NULL) {
  supported_kinds <- c("fasta", "vcf", "matrix")

  if (is.data.frame(data)) {
    stop("`data` must be text, a file path, or a dataset list; use `metadata` for data frames.", call. = FALSE)
  }

  if (inherits(data, "DNAbin")) {
    .check_native_kind(kind, "fasta", "ape::DNAbin")
    dataset <- list(fasta = .dnabin_to_fasta(data))
  } else if (inherits(data, "dist")) {
    .check_native_kind(kind, "matrix", "`dist`")
    dataset <- list(distanceMatrix = .dist_to_msn_matrix(data))
  } else if (is.matrix(data)) {
    .check_native_kind(kind, "matrix", "numeric matrix")
    dataset <- list(distanceMatrix = .numeric_matrix_to_msn_payload(data))
  } else if (is.list(data) && .is_msn_dataset(data)) {
    dataset <- data
    if (!is.null(kind)) {
      stop("Do not supply `kind` when `data` is already a dataset list.", call. = FALSE)
    }
    if (!is.null(dataset$fasta) && inherits(dataset$fasta, "DNAbin")) {
      dataset$fasta <- .dnabin_to_fasta(dataset$fasta)
    }
    if (!is.null(dataset$distanceMatrix) &&
        (inherits(dataset$distanceMatrix, "dist") ||
         (is.matrix(dataset$distanceMatrix) &&
          (is.integer(dataset$distanceMatrix) || is.double(dataset$distanceMatrix))))) {
      dataset$distanceMatrix <- .native_matrix_descriptor(
        dataset$distanceMatrix, type = "distance"
      )
    }
    if (is.list(dataset$distanceMatrix) &&
        (inherits(dataset$distanceMatrix$matrix, "dist") ||
         is.matrix(dataset$distanceMatrix$matrix))) {
      matrix_input <- dataset$distanceMatrix$matrix
      type <- dataset$distanceMatrix$type %||% "distance"
      if (!is.null(dataset$distanceMatrix$ids)) {
        derived_ids <- if (inherits(matrix_input, "dist")) {
          payload <- .dist_to_msn_matrix(matrix_input)
          as.character(unlist(payload$ids, use.names = FALSE))
        } else {
          .native_matrix_ids(matrix_input)
        }
        if (!identical(as.character(unlist(dataset$distanceMatrix$ids)), derived_ids)) {
          stop("`distanceMatrix$ids` must match the native matrix row names in order.", call. = FALSE)
        }
      }
      dataset$distanceMatrix <- .native_matrix_descriptor(
        matrix_input,
        type = type,
        title = dataset$distanceMatrix$title,
        unit = dataset$distanceMatrix$unit
      )
    }
  } else if (is.character(data) && length(data) == 1L && file.exists(data)) {
    dataset <- .read_msn_dataset_path(data, kind)
  } else if (is.character(data) && length(data) == 1L && !is.null(kind)) {
    if (!kind %in% supported_kinds) {
      stop("Unsupported `kind`: ", kind, call. = FALSE)
    }
    dataset <- stats::setNames(list(data), switch(kind, fasta = "fasta", vcf = "vcf", matrix = "distanceMatrix"))
  } else {
    stop("`data` must be input text, a file path, or a dataset list.", call. = FALSE)
  }

  if (!is.null(metadata)) {
    dataset$metadata <- .normalize_msn_metadata(metadata)
  } else if (!is.null(dataset$metadata)) {
    dataset$metadata <- .normalize_msn_metadata(dataset$metadata)
  }
  dataset
}

.is_msn_collection <- function(data) {
  is.list(data) && !is.data.frame(data) && !is.matrix(data) && !inherits(data, "DNAbin") &&
    !.is_msn_dataset(data) && length(data) > 0L
}

.normalize_msn_collection <- function(data, kind = NULL) {
  lapply(seq_along(data), function(i) {
    tryCatch(
      .normalize_msn_dataset(data[[i]], kind),
      error = function(error) {
        stop("Invalid dataset entry ", i, ": ", conditionMessage(error), call. = FALSE)
      }
    )
  })
}

.check_native_kind <- function(kind, expected, class_name) {
  if (is.null(kind)) return(invisible(NULL))
  if (length(kind) != 1L || is.na(kind) || !identical(kind, expected)) {
    stop("`kind` for ", class_name, " input must be \"", expected, "\".", call. = FALSE)
  }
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

.is_msn_dataset <- function(data) {
  is.list(data) && any(c("name", "fasta", "vcf", "distanceMatrix", "samples", "datasets") %in% names(data))
}

.normalize_msn_metadata <- function(metadata) {
  if (is.data.frame(metadata)) {
    records <- lapply(seq_len(nrow(metadata)), function(i) {
      as.list(metadata[i, , drop = FALSE])
    })
    return(records)
  }

  if (is.character(metadata) && length(metadata) == 1L && file.exists(metadata)) {
    return(list(list(
      name = basename(metadata),
      data = paste(readLines(metadata, warn = FALSE), collapse = "\n")
    )))
  }

  if (is.list(metadata) && length(metadata)) {
    return(lapply(metadata, function(item) {
      if (is.data.frame(item)) {
        return(list(name = "Metadata", data = lapply(seq_len(nrow(item)), function(i) as.list(item[i, , drop = FALSE]))))
      }
      if (is.character(item) && length(item) == 1L && file.exists(item)) {
        return(list(name = basename(item), data = paste(readLines(item, warn = FALSE), collapse = "\n")))
      }
      item
    }))
  }

  metadata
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

.combine_msn_fasta <- function(inputs) {
  parse <- function(text) {
    lines <- unlist(strsplit(sub("^\\ufeff", "", paste(text, collapse = "\n")), "\\r?\\n"))
    headers <- which(grepl("^>", lines))
    if (!length(headers)) stop("FASTA input must contain sequence headers.", call. = FALSE)
    ends <- c(headers[-1L] - 1L, length(lines))
    records <- lapply(seq_along(headers), function(i) {
      header <- sub("^>", "", trimws(lines[headers[i]]))
      id <- strsplit(header, "[[:space:]]+")[[1L]][1L]
      sequence <- paste(gsub("[[:space:]]", "", lines[(headers[i] + 1L):ends[i]]), collapse = "")
      if (!nzchar(id) || !nzchar(sequence)) stop("FASTA records must have IDs and nonempty sequences.", call. = FALSE)
      list(id = id, header = header, sequence = sequence)
    })
    ids <- vapply(records, `[[`, character(1), "id")
    if (anyDuplicated(ids)) stop("FASTA sample IDs must be unique within each input.", call. = FALSE)
    records
  }

  records <- lapply(inputs, parse)
  ids <- vapply(records[[1L]], `[[`, character(1), "id")
  if (any(vapply(records[-1L], function(set) !setequal(ids, vapply(set, `[[`, character(1), "id")), logical(1)))) {
    stop("FASTA alignments being concatenated must contain the same sample IDs.", call. = FALSE)
  }
  by_id <- lapply(records, function(set) stats::setNames(set, vapply(set, `[[`, character(1), "id")))
  paste(vapply(ids, function(id) {
    header <- by_id[[1L]][[id]]$header
    sequence <- paste(vapply(by_id, function(set) set[[id]]$sequence, character(1)), collapse = "")
    paste0(">", header, "\n", sequence)
  }, character(1)), collapse = "\n")
}

.read_msn_dataset_path <- function(path, kind = NULL) {
  lower <- tolower(path)
  if (is.null(kind)) {
    kind <- if (grepl("\\.vcf(\\.gz)?$", lower)) {
      "vcf"
    } else if (grepl("\\.(fa|fasta|fas|fna)(\\.gz)?$", lower)) {
      "fasta"
    } else if (grepl("\\.(json|matrix)$", lower)) {
      "matrix"
    } else {
      NULL
    }
  }
  if (is.null(kind)) {
    stop("Could not infer input type from: ", path, call. = FALSE)
  }
  if (kind == "matrix") {
    return(list(distanceMatrix = jsonlite::fromJSON(path, simplifyVector = FALSE)))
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
