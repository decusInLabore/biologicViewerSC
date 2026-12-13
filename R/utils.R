###############################################################################
## Internal utilities                                                        ##
###############################################################################

#' Print a progress message (silenced with options(biologicViewerSC.verbose = FALSE))
#' @noRd
bvscMessage <- function(...) {
    if (isTRUE(getOption("biologicViewerSC.verbose", TRUE))) message(...)
    invisible(NULL)
}

#' Time an expression and report it
#' @noRd
bvscStep <- function(label, expr) {
    t0 <- proc.time()[["elapsed"]]
    bvscMessage("* ", label, " ...")
    res <- force(expr)
    bvscMessage("  done in ", format(round(proc.time()[["elapsed"]] - t0, 1), nsmall = 1), " s")
    invisible(res)
}

#' Random password independent of R's RNG state (set.seed() does not affect it)
#' @noRd
randomPassword <- function(n = 20) {
    chars <- c(letters, LETTERS, 0:9)
    con <- file("/dev/urandom", "rb")
    on.exit(close(con))
    bytes <- as.integer(readBin(con, "raw", n * 2))
    bytes <- bytes[bytes < 248][seq_len(n)]  # 248 = 4 * 62, avoids modulo bias
    if (anyNA(bytes)) return(randomPassword(n))
    paste(chars[bytes %% 62 + 1], collapse = "")
}

#' Check a SQL identifier (table / schema name) before it is used in a query
#' @noRd
checkSqlIdentifier <- function(x, what = "identifier") {
    if (length(x) != 1 || is.na(x) || !grepl("^[A-Za-z0-9_]+$", x) || nchar(x) > 64) {
        stop("Invalid ", what, " '", x, "': use 1-64 letters, digits or underscores.", call. = FALSE)
    }
    x
}

###############################################################################
## Colours: Francis Crick Institute palette                                  ##
###############################################################################

#' Crick base palette for categories
#'
#' Base colours of the Francis Crick Institute PowerPoint theme, in the order in
#' which they are assigned to new categories: Crick blue, purple, green,
#' light blue, yellow, black.
#' @format A character vector of 6 hex colours.
#' @export
crickGroupBase <- c("#3264B9", "#C669FF", "#B9E66E", "#7DD2FF", "#FAE618", "#000000")

#' Hex colour to hue, lightness, saturation (as python colorsys)
#' @noRd
hex2hls <- function(hex) {
    rgb <- unname(grDevices::col2rgb(hex)[, 1]) / 255
    mx <- max(rgb); mn <- min(rgb); l <- (mx + mn) / 2
    if (mx == mn) return(c(h = 0, l = l, s = 0))
    d <- mx - mn
    s <- if (l <= 0.5) d / (mx + mn) else d / (2 - mx - mn)
    rc <- (mx - rgb[1]) / d; gc <- (mx - rgb[2]) / d; bc <- (mx - rgb[3]) / d
    h <- if (rgb[1] == mx) bc - gc else if (rgb[2] == mx) 2 + rc - bc else 4 + gc - rc
    c(h = (h / 6) %% 1, l = l, s = s)
}

#' Hue, lightness, saturation to hex colour (as python colorsys)
#' @noRd
hls2hex <- function(h, l, s) {
    v <- function(m1, m2, hue) {
        hue <- hue %% 1
        if (hue < 1 / 6) return(m1 + (m2 - m1) * hue * 6)
        if (hue < 0.5) return(m2)
        if (hue < 2 / 3) return(m1 + (m2 - m1) * (2 / 3 - hue) * 6)
        m1
    }
    if (s == 0) { r <- g <- b <- l } else {
        m2 <- if (l <= 0.5) l * (1 + s) else l + s - l * s
        m1 <- 2 * l - m2
        r <- v(m1, m2, h + 1 / 3); g <- v(m1, m2, h); b <- v(m1, m2, h - 1 / 3)
    }
    clamp <- function(x) floor(max(0, min(1, x)) * 255 + 0.5)
    sprintf("#%02X%02X%02X", clamp(r), clamp(g), clamp(b))
}

#' Colours for n categories from the Crick palette
#'
#' Returns `n` colours. The first six are [crickGroupBase]. Categories 7-16
#' get darker, then lighter, variants of the same hues. More than 16
#' categories (for example many clusters) fall back to an evenly spaced hue
#' palette (`scales::hue_pal()`), because further variants would be hard to
#' tell apart.
#'
#' @param n Number of colours.
#' @return Character vector of hex colours.
#' @export
#' @examples
#' crickGroupPalette(8)
crickGroupPalette <- function(n) {
    if (n <= 0) return(character(0))
    if (n > 16) return(scales::hue_pal()(n))
    out <- crickGroupBase[seq_len(min(n, 6))]
    k <- 0
    while (length(out) < n) {
        hls <- hex2hls(crickGroupBase[k %% 5 + 1])     # black is skipped for variants
        lNew <- if ((k %/% 5) %% 2 == 0) max(0.18, hls[["l"]] - 0.22) else min(0.85, hls[["l"]] + 0.15)
        out <- c(out, hls2hex(hls[["h"]], lNew, hls[["s"]]))
        k <- k + 1
    }
    out
}

#' Shades of one base colour (for the samples of one sample group)
#'
#' @param base Hex base colour.
#' @param n Number of shades.
#' @return Character vector of `n` hex colours with the hue of `base`.
#' @export
#' @examples
#' crickSampleShades("#3264B9", 3)
crickSampleShades <- function(base, n) {
    if (n == 1) return(toupper(base))
    if (toupper(base) == "#000000") {
        g <- seq(0, 0.55, length.out = n)
        return(vapply(g, function(v) hls2hex(0, v, 0), ""))
    }
    hls <- hex2hls(base)
    w <- min(0.45, 0.15 * (n - 1), 0.78 - 0.22)
    lo <- min(max(hls[["l"]] - w / 2, 0.22), 0.78 - w)
    vapply(seq(lo, lo + w, length.out = n), function(v) hls2hex(hls[["h"]], v, hls[["s"]]), "")
}
