# The maths functions susie_fast carries

R takes `exp`, `log` and `pow` from the C library of the operating system. The reference of
susie_fast is R on Linux x86-64, so `src/gmath.rs` has the three functions of the GNU C
library (glibc 2.28 and newer), and susie_fast gives the same numbers on every platform.

* **Source.** glibc 2.39, `sysdeps/ieee754/dbl-64/e_exp.c`, `e_log.c`, `e_pow.c` and their
  data files (LGPL-2.1-or-later; the routines are Szabolcs Nagy's, also published by ARM
  under the MIT licence). `pow` is carried for the exponent -1 only, the one susieR uses.
* **Tables.** `make_tables.py <directory with glibc's e_exp_data.c, e_log_data.c, e_pow_log_data.c>`
  writes the block between `BEGIN TABLES` and `END TABLES` of `src/gmath.rs`.
* **Fused multiply-add.** glibc's functions come in a variant for processors with fused
  multiply-add (every x86-64 processor since 2013, every arm64 processor), and that variant
  is the reference. Where the compiler fused a multiplication and an addition decides the
  last bit in rare cases, so the places were read from the disassembly of the library
  (`objdump -d libm.so.6`, the functions the resolvers of `exp`, `log` and `pow` return on a
  processor with FMA) and written out with `mul_add`.
* **Test.** `cargo test --release gmath` compares each function with the system's on two
  million arguments per range, when the system library is glibc.
  `GMATH_TEST_N=200000000 cargo test --release gmath` does it with 200 million per range.
* **Adding a function.** Port it the same way, read the placement of the fused operations
  from the disassembly, add ranges to the test, and add a line to the fingerprint of
  `selftest` (`src/cli.rs`, `tests/golden/libm_fingerprint.txt`).
