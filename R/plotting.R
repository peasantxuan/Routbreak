# Base graphics for Routbreak results ------------------------------------

.plot_communities <- function(community) {
  n <- length(community)
  if (!is.character(community) || n < 1L || anyNA(community) ||
      any(community == "") || anyDuplicated(community)) {
    stop("Plot data must have non-missing, unique community identifiers.",
         call. = FALSE)
  }
  invisible(community)
}

.plot_numeric <- function(x, name, n, lower = -Inf, upper = Inf) {
  if (!is.numeric(x) || length(x) != n || any(!is.finite(x)) ||
      any(x < lower | x > upper)) {
    stop(sprintf("Plot field `%s` must contain %d finite values in [%s, %s].",
                 name, n, lower, upper), call. = FALSE)
  }
  invisible(x)
}

.plot_axis <- function(community) {
  n <- length(community)
  graphics::axis(1, at = seq_len(n), labels = community,
                 las = if (n > 8L || any(nchar(community) > 10L)) 2 else 1,
                 cex.axis = if (n > 20L) 0.6 else if (n > 8L) 0.75 else 0.9)
}

.plot_frame <- function(args, dots) {
  if (length(dots)) {
    if (is.null(names(dots)) || any(!nzchar(names(dots)))) {
      stop("Additional graphical arguments must be named.", call. = FALSE)
    }
    protected <- c("x", "y", "xlim", "ylim", "type", "xaxt", "yaxt")
    if (any(names(dots) %in% protected)) {
      stop("`...` cannot override plot data, axis limits, or plot type.",
           call. = FALSE)
    }
    args[names(dots)] <- dots
  }
  do.call(graphics::plot.default, args)
}

#' Plot a community outbreak-risk table
#'
#' Uses base R graphics to display the outbreak probabilities or compare the
#' outbreak, local, total, and reference reproduction ratios returned by
#' [rob_table()]. Rows retain their source-community ordering. Probability
#' axes stay between zero and one. These are point estimates, not uncertainty
#' intervals.
#'
#' @param x A `routbreak_table` returned by [rob_table()].
#' @param type Either `"probability"` or `"ratios"`.
#' @param ... Named graphical parameters for the initial base plot frame,
#'   such as `main`. Plot data, type, and axis limits cannot be overridden.
#' @return Invisibly returns `x`.
#' @examples
#' R <- matrix(c(1.2, 0.2, 0.3, 0.8), 2, byrow = TRUE,
#'             dimnames = list(c("A", "B"), c("A", "B")))
#' risk <- rob_table(R)
#' plot(risk, type = "probability")
#' plot(risk, type = "ratios")
#' @seealso [rob_table()], [plot.routbreak_rob_estimate()]
#' @method plot routbreak_table
#' @export
plot.routbreak_table <- function(x, type = c("probability", "ratios"), ...) {
  type <- match.arg(type)
  required <- c("community", "outbreak_probability", "R_ob", "R_local",
                "R_total", "R_ref")
  if (!is.data.frame(x) || !all(required %in% names(x))) {
    stop("`x` must be a complete outbreak-risk table from `rob_table()`.",
         call. = FALSE)
  }
  .plot_communities(x$community)
  n <- nrow(x)
  .plot_numeric(x$outbreak_probability, "outbreak_probability", n, 0, 1)
  for (field in required[-c(1L, 2L)]) {
    .plot_numeric(x[[field]], field, n, 0)
  }
  if (any(x$R_ref != x$R_ref[1L])) {
    stop("`R_ref` must be the same for every community.", call. = FALSE)
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mar = c(if (n > 8L) 8 else 5, 4.4,
                        if (type == "ratios") 4.2 else 1.5, 0.8))
  position <- seq_len(n)
  horizontal_limits <- c(0.5, n + 0.5)
  dots <- list(...)

  if (type == "probability") {
    p <- x$outbreak_probability
    upper <- min(1, max(0.10, ceiling(max(p) * 1.2 / 0.05) * 0.05))
    .plot_frame(list(x = position, y = p, xlim = horizontal_limits,
                     ylim = c(0, upper), type = "p", pch = 19,
                     col = "#0072B2", xaxt = "n", yaxt = "n",
                     xlab = "Introduction community",
                     ylab = "Outbreak probability"), dots)
    .plot_axis(x$community)
    ticks <- pretty(c(0, upper), n = 6)
    graphics::axis(2, at = ticks[ticks >= 0 & ticks <= upper], las = 1)
  } else {
    values <- unlist(x[c("R_ob", "R_local", "R_total", "R_ref")],
                     use.names = FALSE)
    limits <- range(values)
    padding <- max(0.08 * diff(limits), 0.02)
    ratio_limits <- limits + c(-padding, padding)
    ratio_limits[1L] <- max(0, ratio_limits[1L])
    .plot_frame(list(x = position, y = x$R_ob,
                     xlim = horizontal_limits,
                     ylim = ratio_limits, type = "n",
                     xaxt = "n", xlab = "Introduction community",
                     ylab = "Reproduction ratio"), dots)
    colors <- c("#0072B2", "#D55E00", "#6A51A3")
    line_types <- c(1, 2, 3)
    markers <- c(16, 17, 15)
    for (k in seq_along(colors)) {
      graphics::lines(position, x[[c("R_ob", "R_local", "R_total")[k]]],
                      type = "b", col = colors[k], lty = line_types[k],
                      pch = markers[k], lwd = 2)
    }
    graphics::abline(h = x$R_ref[1L], col = "#009E73", lty = 4, lwd = 2)
    .plot_axis(x$community)
    graphics::legend(
      "top", inset = c(0, -0.28), xpd = NA, horiz = TRUE, bty = "n",
      cex = if (n > 12L) 0.75 else 0.85,
      legend = c(expression(R[ob]), expression(R[local]),
                 expression(R[total]), expression(R[ref])),
      col = c(colors, "#009E73"), lty = c(line_types, 4),
      pch = c(markers, NA), lwd = 2
    )
  }
  invisible(x)
}

#' Plot posterior outbreak-risk estimates
#'
#' Plots posterior medians and equal-tail credible intervals stored in an
#' [estimate_rob()] result. It does not draw new posterior matrices. The
#' interval level is taken from the fitted result; intervals remain conditional
#' on its model, prior, observations, and successful numerical draws.
#'
#' @param x A `routbreak_rob_estimate` returned by [estimate_rob()].
#' @param type Either `"R_ob"` or `"probability"`.
#' @param ... Named graphical parameters for the initial base plot frame,
#'   such as `main`. Plot data, type, and axis limits cannot be overridden.
#' @return Invisibly returns `x`.
#' @examples
#' S <- matrix(12, 1, 1, dimnames = list("A", "A"))
#' fit <- infer_R_sufficient(S, c(A = 10), prior_shape = 1, prior_rate = 1)
#' posterior <- estimate_rob(fit, draws = 20, seed = 1)
#' plot(posterior, type = "probability")
#' @seealso [estimate_rob()], [plot.routbreak_table()]
#' @method plot routbreak_rob_estimate
#' @export
plot.routbreak_rob_estimate <- function(x, type = c("R_ob", "probability"), ...) {
  type <- match.arg(type)
  if (!inherits(x, "routbreak_rob_estimate") ||
      !is.data.frame(x$summary) || !is.numeric(x$level) ||
      length(x$level) != 1L || !is.finite(x$level) ||
      x$level <= 0 || x$level >= 1) {
    stop("`x` must be a valid result from `estimate_rob()`.", call. = FALSE)
  }
  s <- x$summary
  if (!"community" %in% names(s)) {
    stop("Posterior summary is missing `community`.", call. = FALSE)
  }
  .plot_communities(s$community)
  n <- nrow(s)
  fields <- if (type == "R_ob") {
    c("R_ob_median", "R_ob_lower", "R_ob_upper")
  } else {
    c("outbreak_probability_median", "outbreak_probability_lower",
      "outbreak_probability_upper")
  }
  if (!all(fields %in% names(s))) {
    stop("Posterior summary is missing the requested interval fields.",
         call. = FALSE)
  }
  upper_bound <- if (type == "probability") 1 else Inf
  for (field in fields) {
    .plot_numeric(s[[field]], field, n, 0, upper_bound)
  }
  median <- s[[fields[1L]]]
  lower <- s[[fields[2L]]]
  upper <- s[[fields[3L]]]
  if (any(lower > median | median > upper)) {
    stop("Posterior credible limits must bracket their medians.",
         call. = FALSE)
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mar = c(if (n > 8L) 8 else 5, 4.4, 2.5, 0.8))
  position <- seq_len(n)
  if (type == "probability") {
    y_limits <- c(0, min(1, max(0.10, max(upper) * 1.1)))
    y_label <- "Outbreak probability"
  } else {
    extent <- range(c(lower, upper))
    padding <- max(0.08 * diff(extent), 0.02)
    y_limits <- extent + c(-padding, padding)
    y_limits[1L] <- max(0, y_limits[1L])
    y_label <- expression(R[ob])
  }
  .plot_frame(list(x = position, y = median,
                   xlim = c(0.5, n + 0.5), ylim = y_limits,
                   type = "n", xaxt = "n", xlab = "Introduction community",
                   ylab = y_label,
                   main = sprintf("%g%% credible intervals", 100 * x$level)),
              list(...))
  graphics::segments(position, lower, position, upper, col = "#0072B2",
                     lwd = 2)
  graphics::segments(position - 0.06, lower, position + 0.06, lower,
                     col = "#0072B2", lwd = 2)
  graphics::segments(position - 0.06, upper, position + 0.06, upper,
                     col = "#0072B2", lwd = 2)
  graphics::points(position, median, pch = 19, col = "#D55E00", cex = 1.2)
  .plot_axis(s$community)
  invisible(x)
}
