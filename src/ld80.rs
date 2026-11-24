// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! x87 extended-precision accumulations. R's sum(), colSums(), cumsum() and prod() accumulate in
//! `long double` (80-bit on x86-64) and round to double once at the end; reproducing that exactly
//! needs the same 64-bit-mantissa arithmetic, which Rust does not expose, hence the inline asm.
use std::arch::asm;

macro_rules! x87_clobbers {
    ($($body:tt)*) => {
        asm!($($body)*,
            out("st(0)") _, out("st(1)") _, out("st(2)") _, out("st(3)") _,
            out("st(4)") _, out("st(5)") _, out("st(6)") _, out("st(7)") _,
            options(nostack))
    };
}

/// R: sum(x)
pub fn sum(x: &[f64]) -> f64 {
    let mut out: f64 = 0.0;
    if x.is_empty() { return 0.0; }
    unsafe {
        x87_clobbers!(
            "fldz",
            "2:",
            "fadd qword ptr [{p}]",
            "add {p}, 8",
            "dec {n}",
            "jnz 2b",
            "fstp qword ptr [{o}]",
            p = inout(reg) x.as_ptr() => _,
            n = inout(reg) x.len() => _,
            o = in(reg) &mut out as *mut f64
        );
    }
    out
}

/// R: prod(x)
pub fn prod(x: &[f64]) -> f64 {
    let mut out: f64 = 1.0;
    if x.is_empty() { return 1.0; }
    unsafe {
        x87_clobbers!(
            "fld1",
            "2:",
            "fmul qword ptr [{p}]",
            "add {p}, 8",
            "dec {n}",
            "jnz 2b",
            "fstp qword ptr [{o}]",
            p = inout(reg) x.as_ptr() => _,
            n = inout(reg) x.len() => _,
            o = in(reg) &mut out as *mut f64
        );
    }
    out
}

/// R: cumsum(x) -- the running sum stays in extended precision, each element is rounded on store.
pub fn cumsum(x: &[f64], out: &mut [f64]) {
    assert_eq!(x.len(), out.len());
    if x.is_empty() { return; }
    unsafe {
        x87_clobbers!(
            "fldz",
            "2:",
            "fadd qword ptr [{p}]",
            "fst qword ptr [{o}]",
            "add {p}, 8",
            "add {o}, 8",
            "dec {n}",
            "jnz 2b",
            "fstp st(0)",
            p = inout(reg) x.as_ptr() => _,
            o = inout(reg) out.as_mut_ptr() => _,
            n = inout(reg) x.len() => _
        );
    }
}

/// R: sum(a * b) -- the products are formed in double (as R materialises a * b), then summed.
pub fn sum_prod(a: &[f64], b: &[f64], buf: &mut Vec<f64>) -> f64 {
    buf.clear();
    buf.extend(a.iter().zip(b.iter()).map(|(x, y)| x * y));
    sum(buf)
}

/// (double)((long double)acc / 10^k) for k >= 0, or * 10^-k for k < 0, with 10^|k| exact
/// (|k| <= 27). This is how data.table::fread turns decimal text into a double.
pub fn scale_pow10(acc: u64, k: i32) -> f64 {
    assert!(k.abs() <= 27 && acc < (1u64 << 63));
    let mut out: f64 = 0.0;
    let ten: f32 = 10.0;
    let acc_i = acc as i64;
    unsafe {
        x87_clobbers!(
            "fild qword ptr [{a}]",
            "fld1",
            "test {n}, {n}",
            "jz 3f",
            "2:",
            "fmul dword ptr [{t}]",
            "dec {n}",
            "jnz 2b",
            "3:",
            "test {d}, {d}",
            "jz 4f",
            "fdivp st(1), st(0)",
            "jmp 5f",
            "4:",
            "fmulp st(1), st(0)",
            "5:",
            "fstp qword ptr [{o}]",
            a = in(reg) &acc_i as *const i64,
            t = in(reg) &ten as *const f32,
            n = inout(reg) k.unsigned_abs() as u64 => _,
            d = in(reg) (k > 0) as u64,
            o = in(reg) &mut out as *mut f64
        );
    }
    out
}

/// R: mean(x) -- long-double sum divided by n, then one refinement pass, as R's do_summary does.
pub fn mean(x: &[f64]) -> f64 {
    let mut out: f64 = f64::NAN;
    if x.is_empty() { return out; }
    let n = x.len() as i64;
    unsafe {
        x87_clobbers!(
            "fldz",
            "mov {q}, {p}",
            "mov {c}, {n}",
            "2:",
            "fadd qword ptr [{q}]",
            "add {q}, 8",
            "dec {c}",
            "jnz 2b",
            "fild qword ptr [{np}]",
            "fdivp st(1), st(0)",
            "fldz",
            "mov {q}, {p}",
            "mov {c}, {n}",
            "3:",
            "fld qword ptr [{q}]",
            "fsub st(0), st(2)",
            "faddp st(1), st(0)",
            "add {q}, 8",
            "dec {c}",
            "jnz 3b",
            "fild qword ptr [{np}]",
            "fdivp st(1), st(0)",
            "faddp st(1), st(0)",
            "fstp qword ptr [{o}]",
            p = in(reg) x.as_ptr(),
            n = in(reg) x.len(),
            q = out(reg) _,
            c = out(reg) _,
            np = in(reg) &n as *const i64,
            o = in(reg) &mut out as *mut f64
        );
    }
    out
}
