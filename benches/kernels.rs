// SPDX-License-Identifier: Apache-2.0
//! Time the public kernel paths on fixed sizes.
//!
//! Integer loops build every input. The clock does not seed a value.
#![expect(
    clippy::expect_used,
    reason = "Fixed patterns are valid by construction"
)]
#![expect(
    clippy::arithmetic_side_effects,
    reason = "Fixed sizes build the Poisson column offsets"
)]

use std::hint::black_box;
use std::time::Duration;

use criterion::{BatchSize, Criterion, criterion_group, criterion_main};
use osqp::{CscMatrix, Triangle, amd, csc_math, kkt, qdldl, vector};

const VECTOR_N: usize = 4096;
const MATVEC_N: usize = 256;
const FACTOR_N: usize = 64;
const KKT_N: usize = 32;
const AMD_N: usize = 64;

fn ramp(len: usize, start: f64, step: f64) -> Vec<f64> {
    let mut values = Vec::with_capacity(len);
    let mut value = start;
    for _ in 0..len {
        values.push(value);
        value += step;
    }
    values
}

fn upper_poisson(n: usize) -> CscMatrix {
    let mut entries = Vec::new();
    for col in 0..n {
        if col > 0 {
            entries.push((col - 1, col, -1.0));
        }
        entries.push((col, col, 2.0));
    }
    CscMatrix::from_triplets(n, n, &entries, Triangle::Upper)
        .expect("fixed upper Poisson pattern is valid")
}

fn full_poisson(n: usize) -> CscMatrix {
    let mut entries = Vec::new();
    for col in 0..n {
        if col > 0 {
            entries.push((col - 1, col, -1.0));
        }
        entries.push((col, col, 2.0));
        if col + 1 < n {
            entries.push((col + 1, col, -1.0));
        }
    }
    CscMatrix::from_triplets(n, n, &entries, Triangle::Full)
        .expect("fixed full Poisson pattern is valid")
}

fn identity(n: usize) -> CscMatrix {
    let entries: Vec<_> = (0..n).map(|i| (i, i, 1.0)).collect();
    CscMatrix::from_triplets(n, n, &entries, Triangle::Full)
        .expect("fixed identity pattern is valid")
}

fn vector_kernels(c: &mut Criterion) {
    let left = ramp(VECTOR_N, 1.0, 0.001);
    let right = ramp(VECTOR_N, 0.5, -0.002);
    c.bench_function("vector_dot_n4096", |bencher| {
        bencher.iter(|| vector::dot_prod(black_box(&left), black_box(&right)));
    });
    c.bench_function("vector_norm_inf_n4096", |bencher| {
        bencher.iter(|| vector::norm_inf(black_box(&left)));
    });
}

fn matvec(c: &mut Criterion) {
    let a = full_poisson(MATVEC_N);
    let x = ramp(MATVEC_N, 0.0, 0.01);
    let y0 = vec![0.0; MATVEC_N];
    c.bench_function("csc_axpy_n256", |bencher| {
        bencher.iter_batched(
            || y0.clone(),
            |mut y| {
                csc_math::matrix_axpy(
                    black_box(&a),
                    black_box(a.values()),
                    black_box(&x),
                    &mut y,
                    1.0,
                    0.0,
                )
                .expect("fixed matvec shapes match");
                y
            },
            BatchSize::SmallInput,
        );
    });
}

fn qdldl_kernels(c: &mut Criterion) {
    let a = upper_poisson(FACTOR_N);
    let symbolic = qdldl::etree(&a).expect("fixed upper Poisson has an elimination tree");
    c.bench_function("qdldl_factor_n64", |bencher| {
        bencher.iter(|| qdldl::factor(black_box(&a), black_box(&symbolic)));
    });
    let factor = qdldl::factor(&a, &symbolic).expect("fixed upper Poisson factors");
    let rhs = ramp(FACTOR_N, 1.0, 0.01);
    c.bench_function("qdldl_solve_n64", |bencher| {
        bencher.iter_batched(
            || rhs.clone(),
            |mut x| {
                qdldl::solve(&factor.lp, &factor.li, &factor.lx, &factor.dinv, &mut x)
                    .expect("fixed factor solves");
                x
            },
            BatchSize::SmallInput,
        );
    });
}

fn kkt_assembly(c: &mut Criterion) {
    let p = upper_poisson(KKT_N);
    let a = identity(KKT_N);
    let param2 = vec![0.25; KKT_N];
    c.bench_function("kkt_form_n32", |bencher| {
        bencher.iter(|| {
            kkt::form_kkt(
                black_box(&p),
                black_box(&a),
                1e-6,
                Some(black_box(param2.as_slice())),
                0.0,
            )
        });
    });
}

fn amd_order(c: &mut Criterion) {
    let a = full_poisson(AMD_N);
    c.bench_function("amd_order_n64", |bencher| {
        bencher.iter(|| amd::order(black_box(&a), black_box(amd::AmdControl::default())));
    });
}

fn benches(c: &mut Criterion) {
    vector_kernels(c);
    matvec(c);
    qdldl_kernels(c);
    kkt_assembly(c);
    amd_order(c);
}

criterion_group! {
    name = kernels;
    config = Criterion::default()
        .sample_size(40)
        .warm_up_time(Duration::from_millis(300))
        .measurement_time(Duration::from_secs(2));
    targets = benches
}
criterion_main!(kernels);
