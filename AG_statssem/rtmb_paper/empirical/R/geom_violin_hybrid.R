## geom_violin_hybrid(): violins for data with point masses. Values equal to
## one of a set of `discrete` values (e.g. the two ends of a clamped range)
## are left out of the kernel density estimate and drawn instead as circles
## whose areas are proportional to the fraction of the group at each value.
##
## geom_violin_hybrid(mapping, data, discrete = c(lo, hi), ...)
##   discrete: point-mass values, in data units (converted to the scale's
##     transformed units, so e.g. scale_y_log10() works)
##   tol: relative tolerance for matching a discrete value
##   bw, adjust, kernel, trim, n: as for stats::density() / geom_violin()
##   min_n: no violin for fewer than this many continuous values (default
##     2; they still count in the continuous fraction)
##   scale: "area" (default): violin areas proportional to the fraction of
##     the group that is continuous (so violins and circles show shares of
##     the same total), relative to the largest in the panel; "width": every
##     violin at full width
##   circles: "commensurate" (default): on the page, each circle's area is
##     to its group's violin area as its proportion is to the group's
##     continuous fraction, whatever the panel's size and aspect ratio
##     (computed at draw time); groups with no violin use the panel's
##     typical area per unit proportion. "fixed": circle diameter
##     max_size * sqrt(proportion) mm
##   max_size: see circles = "fixed" (also the fallback when no group in
##     the panel has a violin)
##   fit_slot: if TRUE (default), a group whose largest commensurate circle
##     would be wider than the group's slot (width) is shrunk as a whole,
##     violin and circles by the same area factor, until that circle fits
##     (with scale = "width" and a small continuous fraction, the violin then
##     becomes a thin line)
##   width: maximum violin width (default 0.9 x the x resolution)
## Violins are vertical (discrete x, continuous y); use coord_flip() for
## horizontal ones (commensurate circles assume a linear coord, e.g.
## cartesian or flipped). The stat sets xmin/xmax, so position_dodge() moves
## each violin and its circles together. Aesthetics: colour, fill, alpha,
## linewidth, linetype (violin) and stroke (circles, which use the same
## colour, fill and alpha).
##
## Run this file with Rscript for the tests and example figures:
##   Rscript empirical/R/geom_violin_hybrid.R [output file, default
##   geom_violin_hybrid_examples.pdf in tempdir()]

library(ggplot2)

StatViolinHybrid <- ggproto("StatViolinHybrid", Stat,
  required_aes = c("x", "y"),
  non_missing_aes = "weight",
  dropped_aes = "weight",
  extra_params = "na.rm",

  setup_params = function(data, params) {
    params$width <- params$width %||% (resolution(data$x %||% 0, discrete = TRUE) * 0.9)
    params
  },

  ## (`scale` is used only by compute_panel(), but it has to be an argument
  ## here too: compute_panel() takes `...`, so ggplot2 passes the stat only
  ## the parameters named in compute_group()'s arguments; extra_params
  ## aren't passed)
  compute_group = function(data, scales, discrete = numeric(), tol = 1e-8, bw = "nrd0",
                           adjust = 1, kernel = "gaussian", trim = TRUE, n = 512, min_n = 2,
                           width = NULL, scale = "area") {
    ## discrete values on the transformed scale (e.g. log10 for scale_y_log10)
    d <- discrete
    if (length(d) && !is.null(scales$y) && !is.null(scales$y$transform)) {
      d <- scales$y$transform(d)
    }
    y <- data$y[is.finite(data$y)]
    is_d <- vapply(d, function(v) abs(y - v) <= tol * pmax(1, abs(v)), logical(length(y)))
    is_d <- matrix(is_d, nrow = length(y))
    prop <- if (length(y)) colMeans(is_d) else rep(0, length(d))
    yc <- y[!rowSums(is_d)]
    cont_frac <- if (length(y)) length(yc) / length(y) else 0
    x <- data$x[1]
    common <- data.frame(x = x, width = width, xmin = x - width / 2, xmax = x + width / 2,
                         n = length(y), cont_frac = cont_frac)
    viol <- if (length(yc) >= max(2, min_n) && diff(range(yc)) > 0) {
      dens <- stats::density(yc, bw = bw, adjust = adjust, kernel = kernel, n = n,
                             from = if (trim) min(yc), to = if (trim) max(yc),
                             cut = if (trim) 0 else 3)
      data.frame(common, part = "violin", y = dens$x, density = dens$y, prop = NA_real_)
    }
    pts <- if (length(d)) data.frame(common, part = "point", y = d, density = NA_real_,
                                     prop = prop)
    rbind(viol, pts)
  },

  compute_panel = function(self, data, scales, scale = "area", ...) {
    data <- ggproto_parent(Stat, self)$compute_panel(data, scales, ...)
    v <- data$part == "violin"
    if (any(v)) {
      ## widths: area mode scales each violin by its continuous fraction
      dens <- data$density[v] * if (scale == "area") data$cont_frac[v] else 1
      if (scale == "area") {
        data$violinwidth[v] <- dens / max(dens)
      } else {
        grp_max <- ave(dens, data$group[v], FUN = max)
        data$violinwidth[v] <- dens / grp_max
      }
    }
    data$violinwidth[!v] <- NA
    data
  }
)

GeomViolinHybrid <- ggproto("GeomViolinHybrid", Geom,
  required_aes = c("x", "y"),
  default_aes = aes(colour = "grey20", fill = "white", linewidth = 0.5, linetype = 1,
                    alpha = NA, shape = 21, stroke = 0.5),
  draw_key = draw_key_polygon,

  ## violins are drawn here; the circles are added at draw time by
  ## makeContent.violinhybrid(), when the panel's size is known
  draw_panel = function(data, panel_params, coord, circles = "commensurate", max_size = 8,
                        fit_slot = TRUE) {
    groups <- split(data, data$group)
    violins <- list(); polys_npc <- list(); centres_npc <- list(); slots_npc <- list()
    for (g in names(groups)) {
      ## the two ends of the group's slot (xmin to xmax), for fitting circles
      s <- groups[[g]][c(1, 1), ]
      s$x <- c(s$xmin[1], s$xmax[1])
      slots_npc[[g]] <- coord$transform(s, panel_params)[c("x", "y")]
      v <- groups[[g]][groups[[g]]$part == "violin", , drop = FALSE]
      if (nrow(v) < 2) next
      v <- v[order(v$y), ]
      left <- transform(v, x = x - violinwidth * (x - xmin))
      right <- transform(v, x = x + violinwidth * (xmax - x))[rev(seq_len(nrow(v))), ]
      poly <- rbind(left, right, left[1, ])
      violins[[g]] <- GeomPolygon$draw_panel(poly, panel_params, coord)
      polys_npc[[g]] <- coord$transform(poly, panel_params)[c("x", "y")]
      ## the point on the centre line opposite each vertex (for shrinking)
      centres_npc[[g]] <- coord$transform(transform(poly, x = groups[[g]]$x[1]),
                                          panel_params)[c("x", "y")]
    }
    pts <- data[data$part == "point" & data$prop > 0, , drop = FALSE]
    pts <- if (nrow(pts)) coord$transform(pts, panel_params)
    grid::gTree(violin_grobs = violins, polys_npc = polys_npc, centres_npc = centres_npc,
                slots_npc = slots_npc, pts = pts, circles = circles, max_size = max_size,
                fit_slot = fit_slot, cl = "violinhybrid")
  }
)

## area (mm^2) of a polygon given in npc of the current viewport (shoelace
## formula)
polygon_area_mm <- function(p) {
  x <- grid::convertX(grid::unit(p$x, "npc"), "mm", valueOnly = TRUE)
  y <- grid::convertY(grid::unit(p$y, "npc"), "mm", valueOnly = TRUE)
  abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y)) / 2
}

## circles = "commensurate": circle area / violin area = proportion /
## continuous fraction, on the page (each group's violin is its own
## reference; groups without a violin use the panel median of area per unit
## proportion, which in scale = "area" mode is nearly the same for all
## groups). circles = "fixed": diameter max_size * sqrt(proportion) mm.
## The computed areas are kept in $areas_mm (for checks).
## distance (mm) between two points given in npc of the current viewport
npc_dist_mm <- function(p) {
  x <- grid::convertX(grid::unit(p$x, "npc"), "mm", valueOnly = TRUE)
  y <- grid::convertY(grid::unit(p$y, "npc"), "mm", valueOnly = TRUE)
  sqrt(diff(x)^2 + diff(y)^2)
}

## fit_slot: a group whose largest circle would be wider than its slot is
## shrunk as a whole (violin narrowed towards its centre line, circles
## reduced by the same area factor) until that circle just fits, so areas
## stay commensurate within the group
makeContent.violinhybrid <- function(x) {
  pts <- x$pts
  circle <- NULL
  shrink <- setNames(rep(1, length(x$polys_npc)), names(x$polys_npc))
  if (!is.null(pts) && nrow(pts)) {
    if (x$circles == "commensurate") {
      viol_area <- vapply(x$polys_npc, polygon_area_mm, numeric(1))
      cont_frac <- vapply(names(x$polys_npc), function(g) {
        pts$cont_frac[as.character(pts$group) == g][1] %||% NA_real_
      }, numeric(1))
      ## area per unit proportion, by group (from the stat: every row of a
      ## group carries its continuous fraction)
      k <- viol_area / cont_frac
      k_panel <- stats::median(k[is.finite(k)])
      k_pt <- k[as.character(pts$group)]
      k_pt[!is.finite(k_pt)] <- k_panel
      if (!is.finite(k_panel)) k_pt[] <- pi * (x$max_size / 2)^2
      r <- sqrt(k_pt * pts$prop / pi)
      if (x$fit_slot) {
        grp <- as.character(pts$group)
        slot <- vapply(x$slots_npc[grp], npc_dist_mm, numeric(1))
        f_pt <- pmin(1, slot / (2 * ave(r, grp, FUN = max)))^2
        r <- r * sqrt(f_pt)
        f_grp <- tapply(f_pt, grp, min)
        g_v <- intersect(names(f_grp), names(shrink))
        shrink[g_v] <- f_grp[g_v]
        viol_area <- viol_area * shrink
      }
      x$areas_mm <- list(violin = viol_area, cont_frac = cont_frac,
                         circle = pi * r^2, prop = pts$prop, group = pts$group)
    } else {
      r <- x$max_size * sqrt(pts$prop) / 2
    }
    circle <- grid::circleGrob(
      x = grid::unit(pts$x, "npc"), y = grid::unit(pts$y, "npc"), r = grid::unit(r, "mm"),
      gp = grid::gpar(col = pts$colour, fill = alpha(pts$fill, pts$alpha),
                      lwd = pts$stroke * .stroke / 2))
  }
  violins <- x$violin_grobs
  for (g in names(violins)[shrink < 1]) {
    p <- x$polys_npc[[g]]; ctr <- x$centres_npc[[g]]
    vg <- violins[[g]]
    vg$x <- grid::unit(ctr$x + shrink[[g]] * (p$x - ctr$x), grid::unitType(vg$x)[1])
    vg$y <- grid::unit(ctr$y + shrink[[g]] * (p$y - ctr$y), grid::unitType(vg$y)[1])
    violins[[g]] <- vg
  }
  ## (violin grobs unnamed: grid keys a gTree's children by name, so
  ## groups sharing one would overwrite each other)
  grid::setChildren(x, do.call(grid::gList, c(unname(violins), list(circle))))
}
registerS3method("makeContent", "violinhybrid", makeContent.violinhybrid,
                 envir = asNamespace("grid"))

stat_violin_hybrid <- function(mapping = NULL, data = NULL, geom = "violin_hybrid",
                               position = "dodge", ..., discrete = numeric(), tol = 1e-8,
                               bw = "nrd0", adjust = 1, kernel = "gaussian", trim = TRUE,
                               n = 512, min_n = 2, scale = c("area", "width"), width = NULL,
                               na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  layer(stat = StatViolinHybrid, data = data, mapping = mapping, geom = geom,
        position = position, show.legend = show.legend, inherit.aes = inherit.aes,
        params = list(discrete = discrete, tol = tol, bw = bw, adjust = adjust, kernel = kernel,
                      trim = trim, n = n, min_n = min_n, scale = match.arg(scale), width = width,
                      na.rm = na.rm, ...))
}

geom_violin_hybrid <- function(mapping = NULL, data = NULL, stat = "violin_hybrid",
                               position = "dodge", ..., discrete = numeric(), tol = 1e-8,
                               bw = "nrd0", adjust = 1, kernel = "gaussian", trim = TRUE,
                               n = 512, min_n = 2, scale = c("area", "width"), width = NULL,
                               circles = c("commensurate", "fixed"), max_size = 8,
                               fit_slot = TRUE, na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  layer(stat = stat, data = data, mapping = mapping, geom = GeomViolinHybrid,
        position = position, show.legend = show.legend, inherit.aes = inherit.aes,
        params = list(discrete = discrete, tol = tol, bw = bw, adjust = adjust, kernel = kernel,
                      trim = trim, n = n, min_n = min_n, scale = match.arg(scale), width = width,
                      circles = match.arg(circles), max_size = max_size, fit_slot = fit_slot,
                      na.rm = na.rm, ...))
}

## Tests and examples ---------------------------------------------------------

if (sys.nframe() == 0L) {
  theme_set(theme_bw())
  set.seed(20261101)
  args <- commandArgs(trailingOnly = TRUE)
  out_file <- if (length(args)) args[1] else file.path(tempdir(), "geom_violin_hybrid_examples.pdf")
  okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7")

  ## (1) Normal draws clamped to [-2, 2]: about 2.3% at each end for group a;
  ## group b is shifted, so most of its mass piles up at 2; group c has no
  ## clamped values; group d is entirely at the clamp values
  clamp <- function(v, lo, hi) pmin(pmax(v, lo), hi)
  dd <- rbind(data.frame(g = "a", y = clamp(rnorm(5000), -2, 2)),
              data.frame(g = "b", y = clamp(rnorm(5000, 1.5), -2, 2)),
              data.frame(g = "c", y = runif(5000, -1, 1)),
              data.frame(g = "d", y = sample(c(-2, 2), 5000, replace = TRUE, prob = c(0.3, 0.7))))
  p1 <- ggplot(dd, aes(g, y)) +
    geom_violin_hybrid(discrete = c(-2, 2), fill = "grey80") +
    labs(title = "clamped Normal draws, discrete = c(-2, 2)",
         subtitle = "a: ~2% at each end; b: shifted (~36% at 2); c: none clamped; d: all clamped (30:70)")

  ## tests: the proportions and continuous fractions computed by the stat
  ld <- layer_data(p1)
  pt <- ld[ld$part == "point", ]
  obs <- with(dd, tapply(y, g, function(v) c(mean(v == -2), mean(v == 2))))
  stopifnot(isTRUE(all.equal(pt$prop, unname(unlist(obs)))),
            all(abs(tapply(ld$cont_frac, ld$group, unique) +
                      tapply(pt$prop, pt$group, sum) - 1) < 1e-12),
            !any(ld$part == "violin" & ld$group == 4),
            ## the KDE excludes the clamped values: the violin of a stays inside (-2, 2)
            all(abs(ld$y[ld$part == "violin"]) < 2))
  ## area scaling: the widest violin in the panel has violinwidth 1
  stopifnot(abs(max(ld$violinwidth, na.rm = TRUE) - 1) < 1e-12)
  ## commensurate circles: draw the plot at two page sizes/aspect ratios and
  ## check circle area / violin area = proportion / continuous fraction
  check_page_areas <- function(p, width, height) {
    pdf(NULL, width = width, height = height)
    on.exit(dev.off())
    print(p)
    forced <- grid::grid.force(grid::grid.grab())
    vh <- grid::getGrob(forced, "violinhybrid", grep = TRUE, global = TRUE)
    if (inherits(vh, "grob")) vh <- list(vh)
    a <- vh[[1]]$areas_mm
    has_v <- as.character(a$group) %in% names(a$violin)
    ratio_page <- a$circle[has_v] / a$violin[as.character(a$group[has_v])]
    ratio_data <- a$prop[has_v] / a$cont_frac[as.character(a$group[has_v])]
    stopifnot(isTRUE(all.equal(ratio_page, ratio_data)))
    a$circle
  }
  ## scale = "width": every violin reaches full width
  ld3 <- layer_data(ggplot(dd, aes(g, y)) + geom_violin_hybrid(discrete = c(-2, 2), scale = "width"))
  vw <- tapply(ld3$violinwidth, ld3$group, max, na.rm = TRUE)
  stopifnot(all(abs(vw[is.finite(vw)] - 1) < 1e-12))
  c1 <- check_page_areas(p1, 7, 5)
  c2 <- check_page_areas(p1, 4, 8)
  ## (the same proportions, but different page areas)
  stopifnot(!isTRUE(all.equal(c1, c2)))
  cat("tests passed\n")

  ## (2) the use in the contrast plots: prior and posterior draws of a log
  ## rate ratio, dodged, on a log10 axis with clamping to [1e-3, 1e5], with
  ## coord_flip(); the discrete values are given in data units
  lo <- 1e-3; hi <- 1e5
  pp <- rbind(
    data.frame(method = "method A", type = "prior", ratio = exp(rnorm(4000, 0, 3))),
    data.frame(method = "method A", type = "posterior", ratio = exp(rnorm(4000, 2, 1))),
    data.frame(method = "method B", type = "prior",
               ratio = exp(c(rnorm(2400, 0, 2), rep(Inf, 800), rep(-Inf, 800)))),
    data.frame(method = "method B", type = "posterior",
               ratio = exp(c(rnorm(1000, 1, 1), rep(Inf, 3000)))))
  pp$ratio <- clamp(pp$ratio, lo, hi)
  pp$type <- factor(pp$type, levels = c("posterior", "prior"))
  p2 <- ggplot(pp, aes(method, ratio, fill = method, alpha = type)) +
    geom_hline(yintercept = 1, linetype = "dotted") +
    geom_violin_hybrid(discrete = c(lo, hi), position = position_dodge(width = 0.8),
                       width = 0.8, colour = NA) +
    scale_y_log10(breaks = 10^(-3:5), labels = c("0\n(<0.001)", 10^(-2:4), "Inf\n(>100K)")) +
    scale_fill_manual(values = okabe_ito[c(4, 3)], guide = "none") +
    scale_alpha_manual(values = c(prior = 0.3, posterior = 0.85), breaks = c("prior", "posterior"),
                       name = NULL) +
    guides(alpha = guide_legend(override.aes = list(fill = "grey30"))) +
    coord_flip() +
    labs(x = NULL, y = "rate ratio (log scale)",
         title = "prior/posterior, log10 axis, clamped at 1e-3 and 1e5",
         subtitle = "B prior: 20% at each end; B posterior: 75% at Inf")

  ## (3) scale = "width": each violin at full width, whatever its fraction
  p3 <- p1 + aes(fill = g) + geom_violin_hybrid(discrete = c(-2, 2), scale = "width") +
    scale_fill_manual(values = okabe_ito, guide = "none") +
    labs(title = 'scale = "width"', subtitle = NULL)
  p3$layers <- p3$layers[2]

  pdf(out_file, width = 7, height = 5)
  print(p1); print(p2); print(p3)
  invisible(dev.off())
  cat("examples written to", out_file, "\n")
}
