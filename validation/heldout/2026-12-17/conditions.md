Reference protocol (fixed before running the original)

Linux x86-64, AMD EPYC 9V74, C.UTF-8, single-thread OpenMP, BLAS and
PLINK. Use container/original at v2.2.3, the specified Docker base and
exact conda builds, with the CRAN archive for 0.12.35. Set R seed 741826.
Use the netlib libraries. Compare the promised R components in interface
order as dimensions, flattened column-major binary64 (including signed
zero, NA and NaN), indices and membership order, convergence and error
text including punctuation. R console progress, advisory warnings and
object attributes such as row labels are outside the value contract.
Check CLI exits, errors and promised correction notices. Ignore timings,
log/progress lines, gzip headers and CLI-only metadata with no original
counterpart. Compare LD bytes and ordered IDs, numeric CLI output after
decoding, region counts and status, member lists, coverage and purity.
Run exact and default separately. Preserve every difference, including
default coverage changes and malformed input. Compare both to the same
reference. Use no tolerance.
