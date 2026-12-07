use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use curve25519_dalek::{RistrettoPoint, Scalar};
use one_of_many::{
    ck::Ck,
    fiat_shamir::fiat_shamir_challenge,
    pedersen_commit::PedersenCommitment,
    prover::Prover,
    simulation::{self, num_as_bits},
    verifier::verify,
};
use rand::{RngExt, rngs::ThreadRng};
use std::hint::black_box;
// The file benchmarks contain two closures.
// First one, preparation, isn't measured,
// n = 1-9, SamplingMode = flat
// Benchmarks provide benches and comparing of:
// 1. Full prover's initialization
// Contain general parts(c_l,c_a,c_b), and different part c_d
// 2. Separated c_d computation (the most informative)
// Second benchmark is the most important because
// c_d computation it's the only stage that differs
// "generic" benches belong to constant-time multiscalar multiplication
// for all N points of ring
// "known" benches belong to optimised computation, when prover knows
// openings of all commitments in the commitment ring

// Benchmarks provide only benches of:
// 1. Computation prover's response
// 2. Verifying
// 3. Generating challenge with Fiat-Shamir
// These benchmarks use only "generic" prover, because verifying,
// response computation and generating challenge don't depend on
// c_d computation's way. So that benchmarks are similar for
// "known" and "generic" provers

// That auxiliary function takes commitment key and 2^n
// Return variables, that necessary in every benchmarks
fn basic_setup(ck: &Ck, nn: usize) -> (PedersenCommitment, usize, ThreadRng) {
    let mut rng = rand::rng();
    let nul_commitment = PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, ck);
    let l: usize = rng.random_range(0..nn);
    (nul_commitment, l, rng)
}

// That auxiliary function takes random generator and n
// Return variables, that necessary in c_d computation benchmarks
fn c_d_setup(n: usize, rng: &mut ThreadRng) -> (Vec<Scalar>, Vec<Scalar>, Vec<Scalar>) {
    let mut a_j: Vec<Scalar> = Vec::with_capacity(n);
    let mut ro_k: Vec<Scalar> = Vec::with_capacity(n);
    let mut w: Vec<Scalar> = Vec::with_capacity(n);
    for _ in 0..n {
        a_j.push(Scalar::random(rng));
        ro_k.push(Scalar::random(rng));
        w.push(Scalar::random(rng));
    }
    (a_j, ro_k, w)
}
// That auxiliary function takes commitment key and n
// Return variables, that necessary in every prover-generic benches
// i.e. prover_initialization generic, compute_response, etc.
fn prover_generic_setup(ck: &Ck, n: usize) -> (Prover, Scalar, Vec<RistrettoPoint>) {
    let nn: usize = 2_usize.pow(n as u32);
    let (nul_commitment, l, mut rng) = basic_setup(ck, nn);
    let commitment_ring =
        simulation::make_commit_point_array(l, nn, &mut rng, &ck, &nul_commitment);
    let prover = Prover::prover_generic(
        &ck,
        &mut rng,
        &num_as_bits(&l, &n),
        &nul_commitment.open().1,
        &commitment_ring,
    );
    let x = fiat_shamir_challenge(&ck, &commitment_ring, &prover.commitment_message, &[]);
    (prover, x, commitment_ring)
}

// Prover_initialization_benchmark group performs benchmarks of all computation at stage 1
fn prover_initialization_benchmark(c: &mut Criterion) {
    let mut rng = rand::rng();
    let mut group = c.benchmark_group("prover_initialization_benchmark");
    group.sampling_mode(criterion::SamplingMode::Flat);
    let ck = Ck::new(&mut rng);
    for n in 1..10 {
        let nn: usize = 2_usize.pow(n as u32);
        group.bench_with_input(BenchmarkId::new("prover_generic_bench", n), &n, |b, &n| {
            b.iter_batched(
                || {
                    let (nul_commitment, l, mut rng) = basic_setup(&ck, nn);
                    let commitment_ring =
                        simulation::make_commit_point_array(l, nn, &mut rng, &ck, &nul_commitment);
                    (
                        nul_commitment.open().1,
                        commitment_ring,
                        simulation::num_as_bits(&l, &n),
                        rng,
                    )
                },
                |(r_temp, commitment_ring, l_bits, mut rng)| {
                    black_box((
                        Prover::prover_generic(&ck, &mut rng, &l_bits, &r_temp, &commitment_ring),
                        commitment_ring,
                    ))
                },
                criterion::BatchSize::SmallInput,
            );
        });
        group.bench_with_input(BenchmarkId::new("prover_known_bench", n), &n, |b, &n| {
            b.iter_batched(
                || {
                    let (nul_commitment, l, mut rng) = basic_setup(&ck, nn);
                    let commitment_ring =
                        simulation::make_opened_commit_array(l, nn, &mut rng, &ck, &nul_commitment);
                    (commitment_ring, simulation::num_as_bits(&l, &n), rng)
                },
                |(commitment_ring, l_bits, mut rng)| {
                    black_box((
                        Prover::prover_known_openings(&ck, &mut rng, &l_bits, &commitment_ring),
                        commitment_ring,
                    ))
                },
                criterion::BatchSize::SmallInput,
            );
        });
    }
    group.finish();
}

// C_d_computation_benchmark group performs benchmarks of different ways c_d computation
fn c_d_computation_benchmark(c: &mut Criterion) {
    let mut rng = rand::rng();
    let mut group = c.benchmark_group("c_d_computation_benchmark");
    group.sampling_mode(criterion::SamplingMode::Flat);
    let ck = Ck::new(&mut rng);
    for n in 1..10 {
        let nn: usize = 2_usize.pow(n as u32);
        group.bench_with_input(
            BenchmarkId::new("c_d_computation_generic_bench", n),
            &n,
            |b, &n| {
                b.iter_batched(
                    || {
                        let (nul_commitment, l, mut rng) = basic_setup(&ck, nn);
                        let commitment_ring = simulation::make_commit_point_array(
                            l,
                            nn,
                            &mut rng,
                            &ck,
                            &nul_commitment,
                        );
                        let (a_j, ro_k, _) = c_d_setup(n, &mut rng);
                        (commitment_ring, num_as_bits(&l, &n), a_j, ro_k)
                    },
                    |(commitment_ring, l_bits, a_j, ro_k)| {
                        black_box((
                            Prover::c_d_computation_generic(
                                &commitment_ring,
                                &l_bits,
                                &a_j,
                                &ro_k,
                                &ck,
                            ),
                            commitment_ring,
                        ))
                    },
                    criterion::BatchSize::SmallInput,
                );
            },
        );
        group.bench_with_input(
            BenchmarkId::new("c_d_computation_known_bench", n),
            &n,
            |b, &n| {
                b.iter_batched(
                    || {
                        let (nul_commitment, l, mut rng) = basic_setup(&ck, nn);
                        let commitment_ring = simulation::make_opened_commit_array(
                            l,
                            nn,
                            &mut rng,
                            &ck,
                            &nul_commitment,
                        );
                        let (a_j, ro_k, w) = c_d_setup(n, &mut rng);
                        (
                            ro_k,
                            a_j,
                            w,
                            num_as_bits(&l, &n),
                            nul_commitment.open().1,
                            commitment_ring,
                        )
                    },
                    |(ro_k, a_j, w, l_bits, r, commitment_ring)| {
                        black_box((
                            Prover::c_d_computation_known_opening(
                                &ro_k,
                                &a_j,
                                &w,
                                &ck,
                                &l_bits,
                                &r,
                                &commitment_ring,
                            ),
                            commitment_ring,
                        ))
                    },
                    criterion::BatchSize::SmallInput,
                );
            },
        );
    }
    group.finish();
}

// Compute_response_benchmark group performs benchmarks of response's computation
// Resonse contains computation of f_j, z_a_j, z_b_j, z_d

fn compute_response_benchmark(c: &mut Criterion) {
    let mut rng = rand::rng();
    let mut group = c.benchmark_group("compute_response_benchmark");
    group.sampling_mode(criterion::SamplingMode::Flat);
    let ck = Ck::new(&mut rng);
    for n in 1..10 {
        group.bench_with_input(
            BenchmarkId::new("compute_response_benchmark", n),
            &n,
            |b, &n| {
                b.iter_batched(
                    || {
                        let (prover, x, _) = prover_generic_setup(&ck, n);
                        (prover, x)
                    },
                    |(prover, x)| black_box((prover.compute_response(&x), prover)),
                    criterion::BatchSize::SmallInput,
                );
            },
        );
    }
    group.finish();
}
fn verify_benchmark(c: &mut Criterion) {
    let mut rng = rand::rng();
    let mut group = c.benchmark_group("verify_benchmark");
    group.sampling_mode(criterion::SamplingMode::Flat);
    let ck = Ck::new(&mut rng);
    for n in 1..10 {
        group.bench_with_input(BenchmarkId::new("verify_benchmark", n), &n, |b, &n| {
            b.iter_batched(
                || {
                    let (prover, x, commitment_ring) = prover_generic_setup(&ck, n);
                    let response = prover.compute_response(&x);
                    (prover.commitment_message, response, commitment_ring, x)
                },
                |(first_message, response, commit_ring, x)| {
                    black_box((
                        verify(&first_message, &response, &commit_ring, &ck, &x),
                        first_message,
                        response,
                        commit_ring,
                    ))
                },
                criterion::BatchSize::SmallInput,
            );
        });
    }
    group.finish();
}

fn fiat_shamir_benchmark(c: &mut Criterion) {
    let mut rng = rand::rng();
    let mut group = c.benchmark_group("fiat_shamir_benchmark");
    group.sampling_mode(criterion::SamplingMode::Flat);
    let ck = Ck::new(&mut rng);
    for n in 1..10 {
        group.bench_with_input(BenchmarkId::new("fiat_shamir_benchmark", n), &n, |b, &n| {
            b.iter_batched(
                || {
                    let (prover, _, commitment_ring) = prover_generic_setup(&ck, n);
                    (prover.commitment_message, commitment_ring)
                },
                |(commitment_message, commitment_ring)| {
                    black_box((
                        fiat_shamir_challenge(&ck, &commitment_ring, &commitment_message, &[]),
                        commitment_message,
                        commitment_ring,
                    ))
                },
                criterion::BatchSize::SmallInput,
            );
        });
    }
    group.finish();
}

criterion_group!(
    benches,
    prover_initialization_benchmark,
    c_d_computation_benchmark,
    compute_response_benchmark,
    verify_benchmark,
    fiat_shamir_benchmark
);
criterion_main!(benches);
