# read.delim and fread can move a decimal by one bit. Use libc strtod for the
# printed probabilities, via the Perl included in the reference container.
binary64 <- function(x) {
    stopifnot(is.character(x), !anyNA(x), all(nzchar(x)))
    if (!length(x)) return(numeric())
    input <- tempfile()
    output <- tempfile()
    on.exit(unlink(c(input, output)))
    writeLines(x, input)
    code <- 'chomp; my ($v, $rest) = strtod($_); die "invalid number" if $rest; print pack("d", $v)'
    status <- system2("perl", c("-MPOSIX=strtod", "-ne", shQuote(code), shQuote(input)), stdout = output)
    stopifnot(status == 0L, file.size(output) == 8 * length(x))
    v <- readBin(output, "double", n = length(x))
    stopifnot(all(is.finite(v)))
    v
}
