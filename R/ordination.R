##MAna module: ordination.R
##One of the R/ modules concatenated into the single-file distribution
##  func.R by tools/build_func.R; edit the modules, then rebuild.


##nmds.plot: NMDS ordination with confidence ellipses
##Usage: nmds.plot(df, color, shape, method = "bray", ...)
##Returns a ggplot object; `method` is the distance passed to metaMDS.
##' NMDS ordination with confidence ellipses.
##' @param df profile table (rows = samples, columns = features).
##' @param color aesthetic: one value per sample.
##' @param shape aesthetic: one value per sample.
##' @param method distance passed to vegan::metaMDS (default "bray").
##' @param shape_palette point shapes (default c(10, 15)).
##' @param pal palette (default "Dark2").
##' @param conf confidence level of the ellipses (default 0.95).
##' @param alpha point transparency (default 0.8).
##' @param lab.shape optional legend label for shape.
##' @param lab.color optional legend label for color.
##' @return A mana_ordination (a ggplot with `points` and `stress` attributes).
##' @examples
##' ex <- mana_example()
##' nmds.plot(ex$profile, color = ex$factor, shape = ex$factor)
nmds.plot <-
  function(df,
           color,
           shape,
           method = "bray",
           shape_palette = c(10, 15),
           pal = "Dark2",
           conf = 0.95,
           alpha = 0.8,
           lab.shape = NULL,
           lab.color = NULL)
  {
    need.packages(c("vegan", "ggplot2"))
    check.profile(df)
    if (length(color) != nrow(df)) {
      stop("color must have length nrow(df)", call. = FALSE)
    }
    if (length(shape) != nrow(df)) {
      stop("shape must have length nrow(df)", call. = FALSE)
    }

    temp <- vegan::metaMDS(df, distance = method)
    mds <- as.data.frame(temp$points)
    mds$color <- color
    mds$shape <- shape
    result <- ggplot2::ggplot(mds,
                     ggplot2::aes(
                       x = MDS1,
                       y = MDS2,
                       color = color,
                       shape = shape
                     )) +
      ggplot2::scale_shape_manual(values = shape_palette) +
      ggplot2::scale_color_brewer(palette = pal) +
      ggplot2::geom_point(size = 2, alpha = alpha) +
      ggplot2::stat_ellipse(level = conf) +
      ggplot2::labs(
        x = "MDS1",
        y = "MDS2",
        color = lab.color,
        shape = lab.shape,
        title = paste("Stress =", round(temp$stress, 4))
      )
    return(mana_ordination(result, points = mds, stress = temp$stress, method = paste0("metaMDS (", method, ")"), call = match.call()))
  }

##pcoa.plot: PCoA ordination with confidence ellipses
##Usage: pcoa.plot(df, color, shape, method = "bray", ...)
##Returns a ggplot object.
##' PCoA ordination with confidence ellipses.
##' @param df profile table (rows = samples, columns = features).
##' @param color aesthetic: one value per sample.
##' @param shape aesthetic: one value per sample.
##' @param method distance passed to vegan::vegdist (default "bray").
##' @param pal palette (default "Dark2").
##' @param shape_palette point shapes (default c(10, 15)).
##' @param conf confidence level of the ellipses (default 0.95).
##' @param alpha point transparency (default 0.8).
##' @param lab.shape optional legend label for shape.
##' @param lab.color optional legend label for color.
##' @return A mana_ordination (a ggplot with `points` and `eig` attributes).
##' @examples
##' ex <- mana_example()
##' pcoa.plot(ex$profile, color = ex$factor, shape = ex$factor)
pcoa.plot <-
  function(df,
           color,
           shape,
           method = "bray",
           pal = "Dark2",
           shape_palette = c(10, 15),
           conf = 0.95,
           alpha = 0.8,
           lab.shape = NULL,
           lab.color = NULL)
  {
    need.packages(c("vegan", "ggplot2"))
    check.profile(df)
    if (length(color) != nrow(df)) {
      stop("color must have length nrow(df)", call. = FALSE)
    }
    if (length(shape) != nrow(df)) {
      stop("shape must have length nrow(df)", call. = FALSE)
    }

    dm <- vegan::vegdist(df, method = method)
    pco_list <- stats::cmdscale(dm, k = 2, eig = TRUE)
    eig <- signif(pco_list$eig / sum(pco_list$eig) * 100, 2)
    pco_label <- paste("PCo", 1:2, ": ", eig[1:2], "%", sep = "")
    pco <- data.frame(
      Dim1 = pco_list$points[, 1],
      Dim2 = pco_list$points[, 2],
      color = color,
      shape = shape
    )

    result <-
      ggplot2::ggplot(pco, ggplot2::aes(
        x = Dim1,
        y = Dim2,
        color = color,
        shape = shape
      )) +
      ggplot2::scale_shape_manual(values = shape_palette) +
      ggplot2::scale_color_brewer(palette = pal) +
      ggplot2::geom_point(size = 2, alpha = alpha) +
      ggplot2::stat_ellipse(level = conf) +
      ggplot2::labs(
        x = pco_label[1],
        y = pco_label[2],
        color = lab.color,
        shape = lab.shape
      )

    return(mana_ordination(result, points = pco, eig = pco_list$eig, method = paste0("PCoA (", method, ")"), call = match.call()))
  }
