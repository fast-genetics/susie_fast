# Third-party work this program is built on

susie_fast is distributed under the GNU General Public License, version 3 or later (see
`LICENSE`). Parts of it follow the code of other projects closely. Their notices are below.

## susieR

`src/susie.rs` reimplements, operation for operation, the summary-statistics code path of the
R package susieR (https://github.com/stephenslab/susieR), versions 0.12.35 and 0.14.2.
susieR is distributed under the BSD 3-clause licence:

    Copyright (c) 2017-2022, Gao Wang, Peter Carbonetto, Yuxin Zou, Kaiqian Zhang,
    Matthew Stephens

    Redistribution and use in source and binary forms, with or without modification, are
    permitted provided that the following conditions are met:

    Redistributions of source code must retain the above copyright notice, this list of
    conditions and the following disclaimer.

    Redistributions in binary form must reproduce the above copyright notice, this list of
    conditions and the following disclaimer in the documentation and/or other materials
    provided with the distribution.

    Neither the name of the copyright holders nor the names of its contributors may be used
    to endorse or promote products derived from this software without specific prior written
    permission.

    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY
    EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF
    MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
    COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
    EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
    SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
    HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR
    TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
    SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

## R

Three pieces are ports of routines of R (https://www.r-project.org), Copyright (C) The R Core
Team and The R Foundation, distributed under the GNU General Public License, version 2 or
later:

* in fast_core's `fast_rstats` (it was `src/brent.rs` here): `Brent_fmin` of `src/library/stats/src/optimize.c` (itself a translation of
  Richard Brent's `fmin`), which `optim(method = "Brent")` runs.
* in fast_core's `fast_rlib` (it was `src/rrng.rs` here): the seeding of `set.seed()`, `sample()` with rejection sampling, and the
  Mersenne Twister generator MT19937 that R includes, Copyright (C) 1997-2002 Makoto Matsumoto
  and Takuji Nishimura.
* `src/rmath.rs`: small pieces of R's arithmetic (the normal log density, `R_pow`, `median`).

## PLINK 2

plink_fast's `fast_plink2` (which was `src/panel.rs` here) computes the unphased correlation the way `plink2 --r-unphased` does
(https://www.cog-genomics.org/plink/2.0/, Chang et al. 2015, GigaScience 4:7; GPL-3.0 or
later), with the same filters and the same rounding, so that its output is plink2's byte for
byte.

## tabix and BGZF

fast_core's `fast_tabix` (which was `src/tabix.rs` here) reads the BGZF and `.tbi` formats as specified in the SAM/tabix
specifications of the GA4GH (https://samtools.github.io/hts-specs/).

## The GNU C Library (glibc)

fast_core's `fast_libm` reimplements, operation for operation, `exp`, `log` and `pow` of glibc 2.39
(`sysdeps/ieee754/dbl-64/e_exp.c`, `e_log.c`, `e_pow.c`) and contains the tables of
`e_exp_data.c`, `e_log_data.c` and `e_pow_log_data.c`. These files are

    Copyright (C) 2018-2024 Free Software Foundation, Inc.

and part of the GNU C Library, distributed under the GNU Lesser General Public License,
version 2.1 or later (https://www.gnu.org/licenses/). Section 3 of that licence allows a
copy to be placed under the GNU General Public License, version 2 or later, which is what
is done there: `fast_libm` is under the GPL, version 3 or later, like susie_fast. The routines were written by Szabolcs Nagy and are also published in ARM's
optimized-routines (https://github.com/ARM-software/optimized-routines) under the MIT
licence.
