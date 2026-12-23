# Evaluate `expr` with a fixed seed and restore the caller's random number stream
# afterwards. With `seed = NULL` the expression draws from the current stream.
with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = env, inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = env)
    } else if (exists(".Random.seed", envir = env, inherits = FALSE)) {
      rm(".Random.seed", envir = env)
    }
  })
  set.seed(seed)
  expr
}

# Drop the geometry column of an 'sf' object without loading 'sf'.
drop_geometry <- function(x) {
  if (!inherits(x, "sf")) return(x)
  keep <- setdiff(names(x), attr(x, "sf_column"))
  rn <- attr(x, "row.names")
  out <- .subset(x, keep)
  attr(out, "row.names") <- rn
  class(out) <- "data.frame"
  out
}

# Coordinates of an 'sf' object with POINT geometries (NULL for anything else).
sf_xy <- function(x) {
  if (!inherits(x, "sf")) return(NULL)
  g <- .subset2(x, attr(x, "sf_column"))
  if (!inherits(g, "sfc_POINT")) return(NULL)
  xy <- vapply(unclass(g), function(p) {
    v <- as.numeric(unclass(p))
    if (length(v) >= 2L) v[1:2] else c(NA_real_, NA_real_)
  }, numeric(2))
  t(xy)
}

# Settlement ids as character strings. Numbers are written out in full, one by one
# (100000, not "1e+05"), so that numeric and character ids of the same settlement match.
id_chr <- function(ids) {
  if (is.numeric(ids)) {
    return(vapply(ids, function(v) if (is.na(v)) NA_character_ else
      format(v, scientific = FALSE, trim = TRUE, digits = 15), ""))
  }
  as.character(ids)
}

# Sort key for ids: numeric when every id reads as a number, otherwise the ids
# themselves (sorted in the C locale with method = "radix").
id_key <- function(ids) {
  num <- suppressWarnings(as.numeric(as.character(ids)))
  if (!anyNA(num)) num else as.character(ids)
}

sort_ids <- function(ids) ids[order(id_key(ids), method = "radix")]

list_ids <- function(v, max = 10L) {
  v <- unique(as.character(v))
  more <- length(v) - max
  paste0(paste(first_n(v, max), collapse = ", "), if (more > 0) sprintf(" and %d more", more) else "")
}

first_n <- function(v, n) v[seq_len(min(length(v), n))]

check_number <- function(v, name, lower = -Inf, upper = Inf, integer = FALSE) {
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < lower || v > upper ||
      (integer && v != round(v))) {
    range <- if (is.finite(lower) && is.finite(upper)) sprintf(" in [%s, %s]", lower, upper)
             else if (is.finite(lower)) sprintf(" >= %s", lower) else ""
    stop(sprintf("'%s' must be a single %s%s.", name, if (integer) "whole number" else "number", range),
         call. = FALSE)
  }
  v
}

# Services inventory as a numeric matrix: settlements in rows (row names = ids),
# functions in columns; outlet counts or 0/1 presence.
as_services <- function(services, name = "services") {
  services <- drop_geometry(services)
  if (is.data.frame(services)) {
    ids <- if ("id" %in% names(services)) id_chr(services[["id"]]) else row.names(services)
    services <- services[setdiff(names(services), "id")]
    ok <- vapply(services, function(v) is.numeric(v) || is.logical(v), TRUE)
    if (!all(ok)) {
      stop(sprintf("Columns of '%s' must be numeric or logical; not: %s.", name,
                   list_ids(names(services)[!ok])), call. = FALSE)
    }
    M <- matrix(as.numeric(unlist(services, use.names = FALSE)), nrow = length(ids),
                dimnames = list(ids, names(services)))
  } else if (is.matrix(services) && (is.numeric(services) || is.logical(services))) {
    M <- services
    storage.mode(M) <- "double"
    if (is.null(rownames(M))) rownames(M) <- as.character(seq_len(nrow(M)))
  } else {
    stop(sprintf("'%s' must be a numeric or logical matrix or data frame.", name), call. = FALSE)
  }
  if (nrow(M) < 1L || ncol(M) < 1L) stop(sprintf("'%s' needs at least one row and one column.", name), call. = FALSE)
  if (is.null(colnames(M))) colnames(M) <- paste0(if (name == "services") "f" else "s", seq_len(ncol(M)))
  if (anyNA(M)) {
    stop(sprintf("Missing values in '%s'; code an absent function or a zero score as 0.", name), call. = FALSE)
  }
  if (any(!is.finite(M)) || any(M < 0)) stop(sprintf("'%s' must hold finite values >= 0.", name), call. = FALSE)
  if (anyDuplicated(rownames(M))) {
    stop(sprintf("Duplicated settlement ids in '%s': %s.", name,
                 list_ids(rownames(M)[duplicated(rownames(M))])), call. = FALSE)
  }
  if (anyDuplicated(colnames(M))) stop(sprintf("Column names of '%s' must be unique.", name), call. = FALSE)
  M
}

# A vector with one value per element of `ids` (settlements or sectors). A named
# vector is matched by its names, which must cover the ids; an unnamed one by position.
match_vector <- function(v, ids, name, what = "settlement") {
  if (!is.numeric(v)) stop(sprintf("'%s' must be numeric.", name), call. = FALSE)
  nm <- names(v)
  if (!is.null(nm)) {
    miss <- setdiff(ids, nm)
    if (length(miss)) {
      stop(sprintf("'%s' is named but has no value for: %s (use unname() to match by position).",
                   name, list_ids(miss)), call. = FALSE)
    }
    if (anyDuplicated(nm[nm %in% ids])) stop(sprintf("'%s' has duplicated names.", name), call. = FALSE)
    return(unname(as.numeric(v[ids])))
  }
  if (length(v) != length(ids)) {
    stop(sprintf("'%s' must have one value per %s (%d, in order) or be named by %s.", name, what,
                 length(ids), what), call. = FALSE)
  }
  unname(as.numeric(v))
}

# A matrix with the dimensions of `X`: rows and columns with names are put in the
# order of the names of `X` (they must be the same set); without names, by position.
align_matrix <- function(M, X, name) {
  M <- as.matrix(drop_geometry(M))
  if (!identical(dim(M), dim(X))) {
    stop(sprintf("'%s' must have the dimensions of 'scores' (%d x %d).", name, nrow(X), ncol(X)),
         call. = FALSE)
  }
  rn <- rownames(M)
  if (!is.null(rn)) {
    if (anyDuplicated(rn) || !setequal(rn, rownames(X))) {
      stop(sprintf(paste("The row names of '%s' are not the settlement ids of 'scores'",
                         "(use unname() to match by position)."), name), call. = FALSE)
    }
    M <- M[rownames(X), , drop = FALSE]
  }
  cn <- colnames(M)
  if (!is.null(cn)) {
    if (anyDuplicated(cn) || !setequal(cn, colnames(X))) {
      stop(sprintf(paste("The column names of '%s' are not the sectors of 'scores'",
                         "(use unname() to match by position)."), name), call. = FALSE)
    }
    M <- M[, colnames(X), drop = FALSE]
  }
  M
}

# Square origin-destination matrix with matching row and column names (origins in rows).
check_flow_matrix <- function(od) {
  if (is.data.frame(od)) od <- as.matrix(od)
  if (!is.matrix(od) || !is.numeric(od)) stop("'od' must be a numeric matrix (see flow_matrix()).", call. = FALSE)
  n <- nrow(od)
  if (n < 1L || n != ncol(od)) stop("'od' must be a square matrix with at least one row.", call. = FALSE)
  if (any(!is.finite(od)) || any(od < 0)) stop("'od' must hold finite flows >= 0.", call. = FALSE)
  rn <- rownames(od)
  cn <- colnames(od)
  if (!is.null(rn) && !is.null(cn) && !identical(rn, cn)) {
    stop("Row and column names of 'od' must be the same settlement ids in the same order.", call. = FALSE)
  }
  ids <- if (!is.null(rn)) rn else if (!is.null(cn)) cn else as.character(seq_len(n))
  storage.mode(od) <- "double"
  dimnames(od) <- list(ids, ids)
  od
}

# Functional polycentricity and top share of a vector of in-strengths.
polycentricity_of <- function(s) {
  s <- as.numeric(s)
  n <- length(s)
  pc <- if (n >= 2L && max(s) > 0) 1 - stats::sd(s) / stats::sd(c(max(s), 0)) else NA_real_
  list(functional_polycentricity = pc, top_share = if (sum(s) > 0) max(s) / sum(s) else NA_real_)
}

# Read a flows table: settlement indices of origins and destinations, weights,
# optional sector, and the settlement ids.
parse_flows <- function(flows, ids, origin, destination, weight, sector = NULL) {
  flows <- drop_geometry(flows)
  if (!is.data.frame(flows)) stop("'flows' must be a data frame.", call. = FALSE)
  for (col in c(origin, destination, sector)) {
    if (!col %in% names(flows)) stop(sprintf("Column '%s' not found in 'flows'.", col), call. = FALSE)
  }
  o <- flows[[origin]]
  d <- flows[[destination]]
  if (anyNA(o) || anyNA(d)) stop("Missing origins or destinations in 'flows'.", call. = FALSE)
  o <- id_chr(o)
  d <- id_chr(d)
  if (is.null(weight)) {
    w <- rep(1, nrow(flows))
  } else if (identical(weight, "weight") && !"weight" %in% names(flows)) {
    message("'flows' has no column 'weight'; every row counts as one trip.")
    w <- rep(1, nrow(flows))
  } else {
    if (!weight %in% names(flows)) stop(sprintf("Column '%s' not found in 'flows'.", weight), call. = FALSE)
    w <- flows[[weight]]
    if (!is.numeric(w)) stop(sprintf("Column '%s' of 'flows' must be numeric.", weight), call. = FALSE)
    if (anyNA(w)) {
      stop(sprintf("Missing weights in 'flows' (rows %s).", list_ids(which(is.na(w)))), call. = FALSE)
    }
    if (any(!is.finite(w)) || any(w < 0)) stop("Flow weights must be finite and >= 0.", call. = FALSE)
  }
  if (is.null(ids)) {
    ids <- sort_ids(unique(c(o, d)))
  } else {
    ids <- id_chr(ids)
    if (anyNA(ids) || anyDuplicated(ids)) stop("'ids' must be unique and not missing.", call. = FALSE)
  }
  io <- match(o, ids)
  id <- match(d, ids)
  unknown <- c(o[is.na(io)], d[is.na(id)])
  if (length(unknown)) {
    stop(sprintf("Unknown settlement ids in 'flows': %s.", list_ids(unknown)), call. = FALSE)
  }
  sec <- NULL
  if (!is.null(sector)) {
    sec <- flows[[sector]]
    if (anyNA(sec)) stop("Missing sectors in 'flows'.", call. = FALSE)
    sec <- as.character(sec)
  }
  list(o = io, d = id, w = as.numeric(w), sector = sec, ids = ids)
}

# Nearest point of set 2 for every point of set 1, in row blocks so that memory
# stays linear in the number of points. `exclude` gives, for each point of set 1,
# the index in set 2 that must not be chosen (itself), or NA.
nearest_point <- function(x1, y1, x2, y2, exclude = NULL) {
  n1 <- length(x1)
  n2 <- length(x2)
  d <- rep(NA_real_, n1)
  idx <- rep(NA_integer_, n1)
  if (!n1 || !n2) return(list(dist = d, index = idx))
  block <- max(1L, floor(1e6 / n2))
  for (s in seq(1L, n1, by = block)) {
    r <- s:min(n1, s + block - 1L)
    D <- outer(x1[r], x2, "-")^2 + outer(y1[r], y2, "-")^2
    if (!is.null(exclude)) {
      ex <- exclude[r]
      has <- which(!is.na(ex))
      D[cbind(has, ex[has])] <- Inf
    }
    j <- max.col(-D, ties.method = "first")
    dj <- D[cbind(seq_along(r), j)]
    fin <- is.finite(dj)
    idx[r] <- ifelse(fin, j, NA_integer_)
    d[r] <- ifelse(fin, sqrt(dj), NA_real_)
  }
  list(dist = d, index = idx)
}

check_xy <- function(x, y) {
  if (!is.numeric(x) || !is.numeric(y) || length(x) != length(y)) {
    stop("'x' and 'y' must be numeric vectors of the same length.", call. = FALSE)
  }
  if (any(!is.finite(x)) || any(!is.finite(y))) stop("Coordinates must be finite.", call. = FALSE)
  invisible(TRUE)
}

# Area of the convex hull (shoelace formula on centred coordinates).
hull_area <- function(x, y) {
  h <- grDevices::chull(x, y)
  hx <- x[h] - mean(x[h])
  hy <- y[h] - mean(y[h])
  abs(sum(hx * c(hy[-1L], hy[1L]) - c(hx[-1L], hx[1L]) * hy)) / 2
}

# "1 terminal centre", "3 terminal centres".
count_of <- function(n, noun) sprintf("%d %s%s", n, noun, if (n == 1) "" else "s")

# Named numbers of different magnitudes for print methods, each to four significant
# digits (whole numbers in full, with thousands separators).
values <- function(v) {
  out <- vapply(v, function(z) {
    if (is.na(z)) return("NA")
    if (z == round(z) && abs(z) < 1e15) return(format(z, big.mark = ",", scientific = FALSE))
    format(signif(z, 4), big.mark = ",", scientific = abs(z) < 1e-3)
  }, "")
  noquote(out)
}

# Number for print methods: fixed decimals, NA shown as "NA".
num <- function(v, digits = 3) ifelse(is.na(v), "NA", formatC(v, digits = digits, format = "f"))
