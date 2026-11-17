test_that("frequency heatmap preserves dense high values and missing gaps", {
  fr <- data.frame(
    genomic_pos = c(100, 101, 500, 900),
    meth_frac = c(1, 0, 0.5, 0.1),
    sample = "s1", mod_name = "5mC", yplot = c(1, 0, 0.5, 0.1))
  fr <- rbind(fr, transform(fr, sample = "s2"))
  ramp <- c("#4DBBD5", "white", "#E64B35")
  for (split in c(FALSE, TRUE)) {
    for (window in list(c(0, 1), c(0, 0.1))) {
      p <- ggplot2::ggplot() + panel_mod_freq(
        fr, 100, 1000, 0, 1, 1, freq_style = "heatmap",
        split_tracks = split, freq_ht_color = ramp, freq_ht_range = window)
      built <- ggplot2::ggplot_build(p)
      scale <- built$plot$scales$get_scales("fill")
      # A value above the colour window saturates at the high endpoint.
      expect_equal(toupper(scale$map(1)), ramp[3])
      expect_equal(toupper(scale$map(0)), ramp[1])
      cells <- Filter(function(d) "fill" %in% names(d) && nrow(d) == 4L,
                      built$data)
      expect_length(cells, 2)
      for (d in cells) {
        expect_equal(toupper(d$fill[1]), ramp[3])
        expect_true(all(head(d$xmax, -1L) <= tail(d$xmin, -1L)))
        expect_true(all(d$xmin >= 100 & d$xmax <= 1000))
        expect_lt(d$xmax[2], d$xmin[3])
      }
    }
  }
})

test_that("spike uses stems with the same frequencies and lanes as bars", {
  fr <- data.frame(
    genomic_pos = rep(c(100, 300, 500), 2),
    meth_frac = c(0, 0.5, 1, 1, 0.2, 0.8),
    sample = rep(c("s1", "s2"), each = 3), mod_name = "5mC",
    yplot = c(0, 0.5, 1, 1, 0.2, 0.8))
  for (split in c(FALSE, TRUE)) {
    build <- function(style, linewidth = 0.4) {
      p <- ggplot2::ggplot() + panel_mod_freq(
        fr, 0, 1000, 0, 1, 1, freq_style = style, split_tracks = split,
        freq_linewidth = linewidth, bar_w = 10)
      Filter(function(d) nrow(d) == 3L, ggplot2::ggplot_build(p)$data)
    }
    bars <- build("bar")
    stems <- build("spike")
    wide <- build("spike", 1.5)
    for (i in 1:2) {
      expect_equal(stems[[i]]$y, bars[[i]]$ymin)
      expect_equal(stems[[i]]$yend, bars[[i]]$ymax)
      expect_equal(stems[[i]]$x, stems[[i]]$xend)
      expect_equal(stems[[i]]$linewidth, rep(0.4, 3))
      expect_equal(wide[[i]]$linewidth, rep(1.5, 3))
    }
  }
})
