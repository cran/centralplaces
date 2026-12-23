#' Guttman scalogram of a services inventory
#'
#' Orders the presence matrix of central functions into a scalogram and
#' measures how well it forms a cumulative (Guttman) scale: a settlement that
#' offers \eqn{r} functions should offer exactly the \eqn{r} most ubiquitous
#' ones.
#'
#' Presence is \eqn{b_{ij} = 1[t_{ij} > 0]}{b = 1[t > 0]}. Rows are ordered by
#' decreasing number of functions \eqn{r_i}{r_i} (ties: more outlets first, then
#' the id, numerically when every id is a number), columns by decreasing
#' ubiquity \eqn{n_j}{n_j} (ties: more outlets first, then the name), so the
#' order does not depend on the input order.
#'
#' Errors follow the Goodenough-Edwards rule: a settlement with \eqn{r_i}{r_i}
#' functions should hold the \eqn{r_i}{r_i} most ubiquitous ones, and its errors
#' are the cells that differ from that ideal row (a Hamming distance, always
#' even). When functions tie in ubiquity at the boundary, several ideal rows
#' exist: with \eqn{H}{H} the functions more ubiquitous than the
#' \eqn{r_i}{r_i}-th most ubiquitous one, \eqn{B}{B} the functions tied with it,
#' \eqn{k_i = r_i - |H|}{k_i = r_i - |H|} and \eqn{R_i}{R_i} the functions the
#' settlement holds, the ideal row holds \eqn{H}{H} and \eqn{k_i}{k_i} functions
#' of \eqn{B}{B}. Ties in ubiquity are resolved in the settlement's favour
#' (the ideal row takes the tied functions it holds first), which makes the
#' count independent of column order:
#' \deqn{E_i = 2 \left( |H \setminus R_i| + \max(0, k_i - |B \cap R_i|) \right).}{E_i = 2 (|H minus R_i| + max(0, k_i - |B intersect R_i|)).}
#' With \eqn{N} settlements, \eqn{M} functions, \eqn{E = \sum_i E_i}{E = sum of E_i}
#' errors and \eqn{p_j = n_j / N}{p_j = n_j / N},
#' \deqn{\mathrm{CR} = 1 - \frac{E}{N M}, \qquad
#'   \mathrm{MMR} = \frac{1}{M} \sum_{j} \max(p_j, 1 - p_j), \qquad
#'   \mathrm{CS} = \frac{\mathrm{CR} - \mathrm{MMR}}{1 - \mathrm{MMR}}}{CR = 1 - E / (N M);
#'   MMR = mean over j of max(p_j, 1 - p_j); CS = (CR - MMR) / (1 - MMR)}
#' (coefficient of reproducibility, Guttman 1944; minimum marginal
#' reproducibility and coefficient of scalability, Menzel 1953). A CR of at
#' least 0.9 is the usual benchmark for a scale. CS corrects CR for the
#' reproducibility that the marginals alone would give; it is computed in the
#' item-based form above, \eqn{1 - E / \sum_j \min(n_j, N - n_j)}{1 - E / sum_j min(n_j, N - n_j)},
#' while Menzel (1953) divides by the smaller of this item-based maximum and
#' the person-based maximum \eqn{\sum_i \min(r_i, M - r_i)}{sum_i min(r_i, M - r_i)}
#' (both agree when the item-based one is the smaller, as on the demo
#' region). A CS of at least 0.6 is often taken as the threshold for a
#' scalable set of items; below it, much of CR reflects how common or rare
#' the functions are rather than a cumulative order. CS is \code{NA} when every
#' function is everywhere or nowhere.
#'
#' @param services Matrix or data frame of the services inventory: one row per
#'   settlement, one column per function, holding outlet counts (numbers
#'   \eqn{\ge 0}{>= 0}) or presence (logical). Settlement ids come from a column
#'   \code{id} when there is one, otherwise from the row names. An 'sf' object
#'   is accepted (its geometry is dropped).
#' @return An object of class \code{cp_scalogram}, a list with
#'   \item{matrix}{ordered 0/1 presence matrix;}
#'   \item{counts}{the outlet counts in the same order;}
#'   \item{errors}{logical matrix of the error cells (against the ideal row
#'     chosen in each settlement's favour);}
#'   \item{row_totals, outlets, row_errors}{number of functions, number of
#'     outlets and number of errors per settlement (scalogram order);}
#'   \item{col_totals}{ubiquity of each function (scalogram order);}
#'   \item{n_errors, CR, MMR, CS}{total errors and the three coefficients.}
#'   \code{as.data.frame()} returns the per-settlement table in scalogram order;
#'   \code{print()} and \code{plot()} return \code{x} invisibly.
#' @references
#' Guttman, L. (1944). A basis for scaling qualitative data. *American
#' Sociological Review*, 9(2), 139-150. \doi{10.2307/2086306}
#'
#' Menzel, H. (1953). A new coefficient for scalogram analysis. *Public Opinion
#' Quarterly*, 17(2), 268-280. \doi{10.1086/266460}
#' @seealso [centrality_scores()], [function_thresholds()]
#' @examples
#' # a perfect cumulative pattern, then one settlement with a gap
#' s <- rbind(a = c(1, 1, 1, 1), b = c(1, 1, 1, 0), c = c(1, 1, 0, 0),
#'            d = c(1, 1, 0, 0), e = c(1, 0, 0, 0))
#' colnames(s) <- c("grocery", "school", "bank", "hospital")
#' scalogram(s)
#' s["d", ] <- c(1, 0, 0, 1)  # a hospital but no school
#' sc <- scalogram(s)
#' sc$n_errors
#' sc$CR
#'
#' region <- demo_region()
#' sc <- scalogram(region$services)
#' sc
#' plot(sc)
#' @export
scalogram <- function(services) {
  counts <- as_services(services)
  B <- counts > 0
  n <- nrow(B)
  m <- ncol(B)
  r <- rowSums(B)
  outlets <- rowSums(counts)
  ub <- colSums(B)
  ro <- order(-r, -outlets, id_key(rownames(B)), method = "radix")
  co <- order(-ub, -colSums(counts), colnames(B), method = "radix")
  Bo <- B[ro, co, drop = FALSE]
  u <- ub[co]
  rr <- r[ro]
  # Goodenough-Edwards ideal row: the r_i most ubiquitous functions; among functions
  # tied with the r_i-th, the ones the settlement holds are taken first
  ideal <- matrix(FALSE, n, m)
  for (i in which(rr > 0)) {
    higher <- u > u[rr[i]]
    tied <- which(u == u[rr[i]])
    tied <- c(tied[Bo[i, tied]], tied[!Bo[i, tied]])
    ideal[i, higher] <- TRUE
    ideal[i, tied[seq_len(rr[i] - sum(higher))]] <- TRUE
  }
  err <- Bo != ideal
  dimnames(err) <- dimnames(Bo)
  row_err <- rowSums(err)
  E <- sum(row_err)
  p <- ub / n
  CR <- 1 - E / (n * m)
  MMR <- mean(pmax(p, 1 - p))
  CS <- if (MMR < 1) (CR - MMR) / (1 - MMR) else NA_real_
  M <- Bo * 1L
  storage.mode(M) <- "integer"
  structure(list(matrix = M, counts = counts[ro, co, drop = FALSE], errors = err,
                 row_totals = r[ro], outlets = outlets[ro], row_errors = row_err,
                 col_totals = ub[co], n_errors = E, CR = CR, MMR = MMR, CS = CS),
            class = "cp_scalogram")
}

#' @rdname scalogram
#' @param x A \code{cp_scalogram} object.
#' @param ... Passed by \code{plot()} to [graphics::image()]; the
#'   \code{print()} and \code{as.data.frame()} methods ignore them.
#' @export
print.cp_scalogram <- function(x, ...) {
  cat(sprintf("Scalogram: %d settlements x %d functions, %d Guttman errors\n",
              nrow(x$matrix), ncol(x$matrix), x$n_errors))
  cat(sprintf("  reproducibility CR = %s, minimum marginal MMR = %s, scalability CS = %s\n",
              num(x$CR), num(x$MMR), num(x$CS)))
  top <- first_n(names(x$col_totals), 3L)
  low <- rev(first_n(rev(names(x$col_totals)), 3L))
  cat(sprintf("  most ubiquitous: %s; rarest: %s\n", paste(top, collapse = ", "),
              paste(low, collapse = ", ")))
  invisible(x)
}

#' @rdname scalogram
#' @param row.names,optional Not used; present for compatibility with the
#'   generic.
#' @export
as.data.frame.cp_scalogram <- function(x, row.names = NULL, optional = FALSE, ...) {
  data.frame(id = rownames(x$matrix), n_functions = unname(x$row_totals),
             n_outlets = unname(x$outlets), errors = unname(x$row_errors),
             stringsAsFactors = FALSE)
}

#' @rdname scalogram
#' @param col Four colours: absent, present, absent although the ideal row
#'   holds it, present although the ideal row does not hold it.
#' @param labels Draw function names under the columns (and settlement ids
#'   beside the rows when there are at most 50 settlements).
#' @param main Plot title.
#' @export
plot.cp_scalogram <- function(x, col = c("white", "grey30", "#FDB863", "#E66101"),
                              labels = ncol(x$matrix) <= 60L, main = "Scalogram", ...) {
  code <- x$matrix + 2L * x$errors
  n <- nrow(code)
  m <- ncol(code)
  row_labels <- labels && n <= 50L
  op <- graphics::par(mar = c(if (labels) 8 else 2, if (row_labels) 5 else 2, 2.5, 1))
  on.exit(graphics::par(op))
  graphics::image(seq_len(m), seq_len(n), t(code[n:1, , drop = FALSE]), col = col,
                  zlim = c(0, 3), axes = FALSE, xlab = "", ylab = "", main = main, ...)
  if (labels) {
    graphics::axis(1, at = seq_len(m), labels = colnames(code), las = 2, cex.axis = 0.7,
                   tick = FALSE)
  }
  if (row_labels) {
    graphics::axis(2, at = n:1, labels = rownames(code), las = 1, cex.axis = 0.7, tick = FALSE)
  }
  graphics::box()
  invisible(x)
}
