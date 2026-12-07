use crate::{
    ck::Ck,
    interpolation::interpolate,
    message_structs::{CommitmentMessage, Response},
    pedersen_commit::{PedersenCommitment, commit_array},
    polynom::{self, build_p_i_as_tree},
    simulation::{self, bits_as_num},
};
use curve25519_dalek::{RistrettoPoint, Scalar, traits::MultiscalarMul};
use rand::rngs::ThreadRng;
/// Prover struct contain some private and one public fields:
/// r: randomness for commitment of null
/// l_bits: bits of null's commitment position
/// a_j, r_j, s_j, t_j, ro_k: randomness
/// Public field commitment_message contains first message with commitments
pub struct Prover {
    r: Scalar,
    r_j: Vec<Scalar>,
    a_j: Vec<Scalar>,
    s_j: Vec<Scalar>,
    t_j: Vec<Scalar>,
    ro_k: Vec<Scalar>,
    l_bits: Vec<Scalar>,
    pub commitment_message: CommitmentMessage,
}

impl Prover {
    /// Function provides computation for c_d in a generic prover way:
    /// computation of p_i table and c_d_k =  ∑_N-i c_i * p_i,k + Com_ck(0, ro_k)
    /// Every k it's a multi exponention for N points
    pub fn c_d_computation_generic(
        commit_ring: &[RistrettoPoint],
        l_bits: &[Scalar],
        a_j: &[Scalar],
        ro_k: &[Scalar],
        ck: &Ck,
    ) -> Vec<RistrettoPoint> {
        let n = l_bits.len();
        let table_p = polynom::build_table_p_i(l_bits, a_j);
        let mut c_d_result: Vec<RistrettoPoint> = Vec::with_capacity(n);
        for k in 0..n {
            let column: Vec<Scalar> = table_p.iter().map(|row| row[k]).collect();
            c_d_result.push(
                RistrettoPoint::multiscalar_mul(column, commit_ring)
                    + PedersenCommitment::commit_with(&Scalar::ZERO, &ro_k[k], ck).get_commitment(),
            );
        }
        c_d_result
    }
    /// Function provides computation for c_d in a known prover way:
    /// 1. d_w and phi_w as:
    ///    d_w =  s*p_i[j]
    ///    phi_w = (t-r) * p_i[j],
    ///    where's p_i[j] - j element of p_i as a tree
    ///  2. d_k and phi_k through the Lagranges interpolation
    ///  3. c_d_i = Com_ck(d_i, phi_i + ro_i)
    ///     d(x) = Σ m_i p_i(x), φ(x) = Σ (γ_i − r) p_i(x)
    pub fn c_d_computation_known_opening(
        ro_k: &[Scalar],
        a_j: &[Scalar],
        w: &[Scalar],
        ck: &Ck,
        l_bits: &[Scalar],
        r: &Scalar,
        commit_ring: &[PedersenCommitment],
    ) -> Vec<RistrettoPoint> {
        let n = ro_k.len();
        assert_eq!(n, a_j.len());
        let mut temp_c_d: Vec<RistrettoPoint> = Vec::with_capacity(n);
        let (d_w, phi_w) = Prover::compute_d_phi(l_bits, a_j, w, r, commit_ring);
        let (d_k, phi_k) = interpolate(w, &d_w, &phi_w);
        for i in 0..n {
            temp_c_d.push(
                PedersenCommitment::commit_with(&d_k[i], &(phi_k[i] + ro_k[i]), ck)
                    .get_commitment(),
            );
        }
        temp_c_d
    }
    fn new(
        ck: &Ck,
        rng: &mut ThreadRng,
        l_bit: &[Scalar],
        r_temp: &Scalar,
        c_d: Vec<RistrettoPoint>,
        a_j: Vec<Scalar>,
        ro_k: Vec<Scalar>,
    ) -> Self {
        let size = l_bit.len();
        let r_j_temp = simulation::random_fill_scalars(size, rng);
        let s_j_temp = simulation::random_fill_scalars(size, rng);
        let t_j_temp = simulation::random_fill_scalars(size, rng);
        let c_l_temp = commit_array(l_bit, &r_j_temp, ck);
        let c_a_temp = commit_array(&a_j, &s_j_temp, ck);
        let c_b_temp = commit_array(&simulation::elementwise_mul(l_bit, &a_j), &t_j_temp, ck);
        let commitment_message = CommitmentMessage::new(c_l_temp, c_a_temp, c_b_temp, c_d);
        Self {
            r: *r_temp,
            r_j: r_j_temp,
            a_j,
            s_j: s_j_temp,
            t_j: t_j_temp,
            ro_k,
            l_bits: l_bit.to_owned(),
            commitment_message,
        }
    }
    /// Function returns d and phi values in points w
    fn compute_d_phi(
        l_bits: &[Scalar],
        a_j: &[Scalar],
        w_i: &[Scalar],
        r: &Scalar,
        opened_ring: &[PedersenCommitment],
    ) -> (Vec<Scalar>, Vec<Scalar>) {
        let n = l_bits.len();
        assert_eq!(w_i.len(), n);
        let mut d_w_t = Vec::with_capacity(n);
        let mut phi_w_t = Vec::with_capacity(n);
        for w_i in w_i.iter() {
            let p_i_temp = build_p_i_as_tree(l_bits, a_j, w_i);
            let mut temp_sum_d = Scalar::ZERO;
            let mut temp_sum_phi = Scalar::ZERO;

            for j in 0..p_i_temp.len() {
                let (s, t) = opened_ring[j].open();
                temp_sum_d += s * p_i_temp[j];
                temp_sum_phi += (t - r) * p_i_temp[j];
            }
            d_w_t.push(temp_sum_d);
            phi_w_t.push(temp_sum_phi);
        }
        (d_w_t, phi_w_t)
    }
    /// Public function prover_known creates Prover object.
    /// Requirements:
    /// Commitment ring size = 2^n
    /// Element with index l must be commitment to 0
    /// 1. Random generating of a_j,ro_k,r_j, s_j, t_j, w
    /// 2. Computation of commitments c_l, c_a, c_b, c_d
    /// 3. Forming first message, that contains commitments
    pub fn prover_known_openings(
        ck: &Ck,
        rng: &mut ThreadRng,
        l_bits: &[Scalar],
        opened_commitments: &[PedersenCommitment],
    ) -> Self {
        let size = l_bits.len();
        let l = bits_as_num(l_bits);

        let a_j_temp = simulation::random_fill_scalars(size, rng);
        let ro_k_temp = simulation::random_fill_scalars(size, rng);
        let w_temp = simulation::random_fill_scalars(size, rng);
        let r = opened_commitments[l].open().1;
        let c_d = Prover::c_d_computation_known_opening(
            &ro_k_temp,
            &a_j_temp,
            &w_temp,
            ck,
            l_bits,
            &r,
            opened_commitments,
        );
        Prover::new(ck, rng, l_bits, &r, c_d, a_j_temp, ro_k_temp)
    }

    /// Public function prover_generic creates Prover object.
    ///  Requirements:
    /// Commitment ring size = 2^n
    /// Element with index l must be commitment to 0
    /// 1. Random generating of a_j,ro_k,r_j, s_j, t_j
    /// 2. Computation of commitments c_l, c_a, c_b, c_d
    /// 3. Forming first message, that contains commitments
    pub fn prover_generic(
        ck: &Ck,
        rng: &mut ThreadRng,
        l_bit: &[Scalar],
        r_temp: &Scalar,
        commit_ring: &[RistrettoPoint],
    ) -> Self {
        let size = l_bit.len();
        let a_j_temp = simulation::random_fill_scalars(size, rng);
        let ro_k_temp = simulation::random_fill_scalars(size, rng);
        let c_d_temp =
            Prover::c_d_computation_generic(commit_ring, l_bit, &a_j_temp, &ro_k_temp, ck);
        Prover::new(ck, rng, l_bit, r_temp, c_d_temp, a_j_temp, ro_k_temp)
    }
    /// compute_response provides computation of:
    ///   1. f_j = l_j * x + a_j
    ///   2. z_a_j = r_j * x+ s_j
    ///   3. z_b_j = r_j(x-f_j) + t_j
    ///   4. z_d = r* x^n - ∑_n-1 ro_k*x^k
    pub fn compute_response(&self, x: &Scalar) -> Response {
        let f_j_temp = compute_f(&self.l_bits, &self.a_j, x);
        let z_b_temp = compute_z_b(&self.r_j, x, &self.t_j, &f_j_temp);
        Response::new(
            f_j_temp,
            compute_z_a(&self.r_j, x, &self.s_j),
            z_b_temp,
            compute_z_d(&self.ro_k, x, &self.r),
        )
    }
}
fn compute_f(l_bits: &[Scalar], a_j: &[Scalar], x: &Scalar) -> Vec<Scalar> {
    assert_eq!(l_bits.len(), a_j.len());
    let n = l_bits.len();
    let mut f_j_temp: Vec<Scalar> = Vec::with_capacity(n);
    for i in 0..n {
        f_j_temp.push((l_bits[i] * x) + a_j[i]);
    }
    f_j_temp
}
fn compute_z_a(r_j: &[Scalar], x: &Scalar, s_j: &[Scalar]) -> Vec<Scalar> {
    assert_eq!(r_j.len(), s_j.len());
    let n = r_j.len();
    let mut z_a_temp: Vec<Scalar> = Vec::with_capacity(n);
    for i in 0..n {
        z_a_temp.push(r_j[i] * x + s_j[i]);
    }
    z_a_temp
}
fn compute_z_b(r_j: &[Scalar], x: &Scalar, t_j: &[Scalar], f_j: &[Scalar]) -> Vec<Scalar> {
    assert_eq!(r_j.len(), t_j.len());
    assert_eq!(t_j.len(), f_j.len());
    let n = r_j.len();
    let mut z_b_temp: Vec<Scalar> = Vec::with_capacity(n);
    for i in 0..n {
        z_b_temp.push(r_j[i] * (x - f_j[i]) + t_j[i]);
    }
    z_b_temp
}
fn compute_z_d(ro_k: &[Scalar], x: &Scalar, r: &Scalar) -> Scalar {
    let mut x_exp = Scalar::ONE;
    let mut result: Scalar = Scalar::ZERO;
    for ro_k_i in ro_k.iter() {
        result += ro_k_i * x_exp;
        x_exp *= x;
    }
    r * x_exp - result
}

#[cfg(test)]
mod tests {
    use crate::{
        errors::Error,
        message_structs,
        polynom::build_table_p_i,
        simulation::{
            make_opened_commit_array, make_prover_generic, make_prover_known, num_as_bits,
            setup_prover,
        },
        verifier::verify,
    };
    use curve25519_dalek::traits::Identity;
    use std::{collections::HashSet, vec};

    use super::*;
    fn get_commitments(
        message: message_structs::CommitmentMessage,
    ) -> (
        Vec<RistrettoPoint>,
        Vec<RistrettoPoint>,
        Vec<RistrettoPoint>,
        Vec<RistrettoPoint>,
    ) {
        (message.c_a, message.c_b, message.c_d, message.c_l)
    }
    fn prove_verify_general_test(
        get_prover: impl Fn(
            usize,
            &PedersenCommitment,
            usize,
            &Ck,
            &mut ThreadRng,
        ) -> (Prover, Vec<RistrettoPoint>),
    ) -> Result<(), Error> {
        let mut rng = rand::rng();
        let ck = Ck::new(&mut rng);
        for n in 1..5 {
            let nn: usize = 2_usize.pow(n as u32);
            for l in 0..nn {
                let nul_commitment =
                    PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
                let (prover, commitment_ring) = get_prover(l, &nul_commitment, n, &ck, &mut rng);
                let x = Scalar::random(&mut rng);
                let response = prover.compute_response(&x);
                verify(
                    &prover.commitment_message,
                    &response,
                    &commitment_ring,
                    &ck,
                    &x,
                )?;
            }
        }
        Ok(())
    }
    #[test]
    fn prove_verify_generic_test() -> Result<(), Error> {
        prove_verify_general_test(|l, nul_commitment, n, ck, rng| {
            make_prover_generic(l, nul_commitment, n, ck, rng)
        })?;
        Ok(())
    }
    #[test]
    fn prove_verify_known_test() -> Result<(), Error> {
        prove_verify_general_test(|l, nul_commitment, n, ck, rng| {
            make_prover_known(l, nul_commitment, n, ck, rng)
        })
    }
    fn prove_verify_nonzero_general(
        get_prover: impl Fn(
            usize,
            &PedersenCommitment,
            usize,
            &Ck,
            &mut ThreadRng,
        ) -> (Prover, Vec<RistrettoPoint>),
    ) {
        let mut rng = rand::rng();
        let ck = Ck::new(&mut rng);
        for n in 1..5 {
            let nn: usize = 2_usize.pow(n as u32);
            for l in 0..nn {
                let nul_commitment =
                    PedersenCommitment::commit_random(&Scalar::random(&mut rng), &mut rng, &ck);
                let (prover, commitment_ring) = get_prover(l, &nul_commitment, n, &ck, &mut rng);
                let x = Scalar::random(&mut rng);
                let response = prover.compute_response(&x);
                let err = verify(
                    &prover.commitment_message,
                    &response,
                    &commitment_ring,
                    &ck,
                    &x,
                )
                .unwrap_err();
                assert_eq!(err, Error::FinalCheckError);
            }
        }
    }
    #[test]
    fn prove_verify_nonzero_generic() {
        prove_verify_nonzero_general(|l, nul_commitment, n, ck, rng| {
            make_prover_generic(l, nul_commitment, n, ck, rng)
        });
    }
    #[test]
    fn prove_verify_nonzero_known() {
        prove_verify_nonzero_general(|l, nul_commitment, n, ck, rng| {
            make_prover_known(l, nul_commitment, n, ck, rng)
        })
    }
    fn prove_verify_corrupted_r_general(
        get_prover: impl Fn(
            usize,
            &PedersenCommitment,
            usize,
            &Ck,
            &mut ThreadRng,
        ) -> (Prover, Vec<RistrettoPoint>),
    ) {
        let mut rng = rand::rng();
        let ck = Ck::new(&mut rng);
        for n in 1..5 {
            let nn: usize = 2_usize.pow(n as u32);
            for l in 0..nn {
                let nul_commitment =
                    PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
                let (mut prover, commitment_ring) =
                    get_prover(l, &nul_commitment, n, &ck, &mut rng);
                prover.r = Scalar::random(&mut rng);
                let x = Scalar::random(&mut rng);
                let response = prover.compute_response(&x);
                let err = verify(
                    &prover.commitment_message,
                    &response,
                    &commitment_ring,
                    &ck,
                    &x,
                )
                .unwrap_err();
                assert_eq!(err, Error::FinalCheckError);
            }
        }
    }
    #[test]
    fn prove_verify_corrupted_r_generic() {
        prove_verify_corrupted_r_general(|l, nul_commitment, n, ck, rng| {
            make_prover_generic(l, nul_commitment, n, ck, rng)
        })
    }
    #[test]
    fn prove_verify_corrupted_r_known() {
        prove_verify_corrupted_r_general(|l, nul_commitment, n, ck, rng| {
            make_prover_known(l, nul_commitment, n, ck, rng)
        })
    }

    fn c_d_k_test_general(
        change_method: impl Fn(usize, &PedersenCommitment, usize, &Ck, &mut ThreadRng) -> Prover,
    ) {
        let mut rng = rand::rng();
        let ck = Ck::new(&mut rng);
        let commitment = PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
        for n in 1..5 {
            let nn: usize = 2usize.pow(n as u32);
            for i in 0..nn {
                let prover = change_method(i, &commitment, n, &ck, &mut rng);
                for i in 0..n {
                    assert_eq!(
                        prover.commitment_message.c_d[i],
                        PedersenCommitment::commit_with(&Scalar::ZERO, &prover.ro_k[i], &ck)
                            .get_commitment()
                    )
                }
            }
        }
    }
    #[test]
    fn c_d_k_generic_test() {
        c_d_k_test_general(|l, nul_commitment, n, ck, mut rng| {
            let nn: usize = 2usize.pow(n as u32);
            let l_bits = num_as_bits(&l, &n);
            let commit_ring: Vec<RistrettoPoint> = vec![nul_commitment.get_commitment(); nn];
            Prover::prover_generic(
                ck,
                &mut rng,
                &l_bits,
                &nul_commitment.open().1,
                &commit_ring,
            )
        });
    }
    #[test]
    fn c_d_k_known_test() {
        c_d_k_test_general(|l, nul_commitment, n, ck, rng| {
            let nn: usize = 2usize.pow(n as u32);
            let l_bits = num_as_bits(&l, &n);
            let commit_ring: Vec<PedersenCommitment> = vec![*nul_commitment; nn];
            Prover::prover_known_openings(ck, rng, &l_bits, &commit_ring)
        });
    }
    fn c_d_general_test(
        n: usize,
        ck: &Ck,
        change_method: impl Fn(&Vec<Scalar>, &Vec<Scalar>) -> Vec<RistrettoPoint>,
    ) {
        let mut rng = rand::rng();
        let mut a_j: Vec<Scalar> = Vec::with_capacity(n);
        let mut ro_k: Vec<Scalar> = Vec::with_capacity(n);
        for _i in 0..n {
            a_j.push(Scalar::random(&mut rng));
            ro_k.push(Scalar::random(&mut rng));
        }
        let c_d_before = change_method(&a_j, &ro_k);
        let mut ro_changed = ro_k.clone();
        for k in 0..n {
            let random_value = Scalar::random(&mut rng);
            ro_changed[k] = ro_k[k] + random_value;

            let c_d_after = change_method(&a_j, &ro_changed);

            for i in 0..n {
                if k != i {
                    assert_eq!(c_d_before[i], c_d_after[i]);
                } else {
                    assert_eq!(c_d_after[i] - c_d_before[i], ck.h * random_value);
                }
            }
            ro_changed[k] = ro_k[k];
        }
    }
    #[test]
    fn c_d_generic_linearity_test() {
        let mut rng = rand::rng();
        for n in 1..5 {
            let nn: usize = 2_usize.pow(n as u32);
            for i in 0..nn {
                let (provr, ck, commit_ring) = setup_prover(&mut rng, i, n);
                let l_bits = &provr.l_bits;
                c_d_general_test(n, &ck, |a_j, ro_k| {
                    Prover::c_d_computation_generic(&commit_ring, l_bits, a_j, ro_k, &ck)
                });
            }
        }
    }
    #[test]
    fn c_d_known_linearity_test() {
        let mut rng = rand::rng();
        let ck = Ck::new(&mut rng);
        for n in 1..5 {
            let nn: usize = 2_usize.pow(n as u32);
            for i in 0..nn {
                let nul_commitment =
                    PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
                let commit_ring =
                    simulation::make_opened_commit_array(i, nn, &mut rng, &ck, &nul_commitment);
                let mut w: Vec<Scalar> = Vec::with_capacity(n);
                for _j in 0..n {
                    w.push(Scalar::random(&mut rng));
                }
                let l_bits = num_as_bits(&i, &n);
                c_d_general_test(n, &ck, |a_j, ro_k| {
                    Prover::c_d_computation_known_opening(
                        ro_k,
                        a_j,
                        &w,
                        &ck,
                        &l_bits,
                        &nul_commitment.open().1,
                        &commit_ring,
                    )
                });
            }
        }
    }
    #[test]
    fn c_d_comparing_test() {
        let mut rng = rand::rng();
        let ck = Ck::new(&mut rng);
        for n in 1..5usize {
            let nn: usize = 2_usize.pow(n as u32);
            for i in 0..nn {
                let mut a_j: Vec<Scalar> = Vec::with_capacity(n);
                let mut ro_k: Vec<Scalar> = Vec::with_capacity(n);
                let mut w: Vec<Scalar> = Vec::with_capacity(n);
                let nul_commitment =
                    PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);

                let commit_ring =
                    simulation::make_opened_commit_array(i, nn, &mut rng, &ck, &nul_commitment);
                let mut unknown_commit_ring = Vec::with_capacity(nn);
                for j in 0..nn {
                    unknown_commit_ring.push(commit_ring[j].get_commitment());
                }
                for _j in 0..n {
                    a_j.push(Scalar::random(&mut rng));
                    ro_k.push(Scalar::random(&mut rng));
                    w.push(Scalar::random(&mut rng));
                }
                let l_bits = num_as_bits(&i, &n);
                let c_d_generic = Prover::c_d_computation_generic(
                    &unknown_commit_ring,
                    &l_bits,
                    &a_j,
                    &ro_k,
                    &ck,
                );
                let c_d_known = Prover::c_d_computation_known_opening(
                    &ro_k,
                    &a_j,
                    &w,
                    &ck,
                    &l_bits,
                    &nul_commitment.open().1,
                    &commit_ring,
                );
                assert_eq!(c_d_generic, c_d_known);
            }
        }
    }

    fn vector_size_test_general(
        get_prover: impl Fn(
            usize,
            &PedersenCommitment,
            usize,
            &Ck,
            &mut ThreadRng,
        ) -> (Prover, Vec<RistrettoPoint>),
    ) {
        let rng = &mut rand::rng();
        let ck = Ck::new(rng);
        for n in 1..=4 {
            let (prover, _) = get_prover(
                1,
                &PedersenCommitment::commit_random(&Scalar::ZERO, rng, &ck),
                n,
                &ck,
                rng,
            );
            assert_eq!(prover.commitment_message.c_l.len(), n);
            assert_eq!(prover.commitment_message.c_a.len(), n);
            assert_eq!(prover.commitment_message.c_b.len(), n);
            assert_eq!(prover.commitment_message.c_d.len(), n);
            assert_eq!(prover.l_bits.len(), n);
            assert_eq!(prover.s_j.len(), n);
            assert_eq!(prover.t_j.len(), n);
            assert_eq!(prover.a_j.len(), n);
            assert_eq!(prover.r_j.len(), n);
            assert_eq!(prover.ro_k.len(), n);
        }
    }
    #[test]
    fn vector_size_test_generic() {
        vector_size_test_general(|l, nul_commitment, n, ck, rng| {
            make_prover_generic(l, nul_commitment, n, ck, rng)
        });
    }
    #[test]
    fn vector_size_test_known() {
        vector_size_test_general(|l, nul_commitment, n, ck, rng| {
            make_prover_known(l, nul_commitment, n, ck, rng)
        });
    }
    fn randomness_test_general(
        get_commit_ring: impl Fn(
            usize,
            usize,
            &mut ThreadRng,
            &Ck,
            &PedersenCommitment,
        ) -> Vec<PedersenCommitment>,
        get_prover: impl Fn(
            usize,
            &PedersenCommitment,
            usize,
            &Ck,
            &mut ThreadRng,
            &Vec<PedersenCommitment>,
        ) -> Prover,
    ) {
        let mut rng = rand::rng();
        let ck = Ck::new(&mut rng);
        let n: usize = 3;
        let nul_commitment = PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
        let commitment_ring =
            get_commit_ring(4, 2usize.pow(n as u32), &mut rng, &ck, &nul_commitment);
        let first_prover = get_prover(4, &nul_commitment, n, &ck, &mut rng, &commitment_ring);
        let second_prover = get_prover(4, &nul_commitment, n, &ck, &mut rng, &commitment_ring);
        let (first_c_a, first_c_b, first_c_d, first_c_l) =
            get_commitments(first_prover.commitment_message);

        let (second_c_a, second_c_b, second_c_d, second_c_l) =
            get_commitments(second_prover.commitment_message);

        for j in 0..n {
            assert_ne!(first_c_a[j], second_c_a[j]);
            assert_ne!(first_c_b[j], second_c_b[j]);
            assert_ne!(first_c_d[j], second_c_d[j]);
            assert_ne!(first_c_l[j], second_c_l[j]);
            assert_ne!(first_prover.a_j[j], second_prover.a_j[j]);
            assert_ne!(first_prover.r_j[j], second_prover.r_j[j]);
            assert_ne!(first_prover.ro_k[j], second_prover.ro_k[j]);
            assert_ne!(first_prover.s_j[j], second_prover.s_j[j]);
            assert_ne!(first_prover.t_j[j], second_prover.t_j[j]);
        }
        let mut vectors_collection: HashSet<[u8; 32]> = HashSet::with_capacity(5 * n);
        for i in 0..n {
            vectors_collection.insert(first_prover.a_j[i].to_bytes());
            vectors_collection.insert(first_prover.r_j[i].to_bytes());
            vectors_collection.insert(first_prover.ro_k[i].to_bytes());
            vectors_collection.insert(first_prover.s_j[i].to_bytes());
            vectors_collection.insert(first_prover.t_j[i].to_bytes());
        }
        assert_eq!(vectors_collection.len(), 5 * n);
    }
    #[test]
    fn randomness_test_generic() {
        randomness_test_general(
            |l, nn, rng, ck, nul_commitment| {
                make_opened_commit_array(l, nn, rng, ck, nul_commitment)
            },
            |l, nul_commitment, n, ck, rng, commitment_ring| {
                let nn: usize = 2_usize.pow(n as u32);
                let mut unknown_commit_ring = Vec::with_capacity(nn);
                for j in 0..nn {
                    unknown_commit_ring.push(commitment_ring[j].get_commitment());
                }
                let prover = Prover::prover_generic(
                    &ck,
                    rng,
                    &num_as_bits(&l, &n),
                    &nul_commitment.open().1,
                    &unknown_commit_ring,
                );
                prover
            },
        );
    }
    #[test]
    fn randomness_test_known() {
        randomness_test_general(
            |l, nn, rng, ck, nul_commitment| {
                make_opened_commit_array(l, nn, rng, ck, nul_commitment)
            },
            |l, _, n, ck, rng, commitment_ring| {
                let prover =
                    Prover::prover_known_openings(&ck, rng, &num_as_bits(&l, &n), &commitment_ring);
                prover
            },
        );
    }
    #[test]
    fn compute_f_test() {
        let mut rng = rand::rng();
        let a_j = vec![Scalar::random(&mut rng), Scalar::random(&mut rng)];
        let x = Scalar::random(&mut rng);
        let f = compute_f(&vec![Scalar::ZERO, Scalar::ONE], &a_j, &x);
        assert_eq!(f[0], a_j[0]);
        assert_eq!(f[1], a_j[1] + x);
    }
    #[test]
    fn compute_z_a_test() {
        let r_j = vec![Scalar::from(2u8)];
        let x = Scalar::from(3u8);
        let s_j = vec![Scalar::from(5u8)];
        let z_a = compute_z_a(&r_j, &x, &s_j);
        assert_eq!(z_a, vec![Scalar::from(11u8)]);
    }
    #[test]
    fn compute_z_b_test() {
        let r_j = vec![Scalar::from(2u8)];
        let x = Scalar::from(7u8);
        let t_j = vec![Scalar::from(5u8)];
        let f_j = vec![Scalar::from(3u8)];
        let z_b = compute_z_b(&r_j, &x, &t_j, &f_j);
        assert_eq!(z_b, vec![Scalar::from(13u8)]);
    }

    #[test]
    fn compute_z_d_test() {
        let ro_k = vec![Scalar::from(5u8), Scalar::from(7u8)];
        let x = Scalar::from(3u8);
        let r = Scalar::from(2u8);
        let z_d = compute_z_d(&ro_k, &x, &r);
        assert_eq!(z_d, -Scalar::from(8u8));
    }
    #[test]
    fn response_comp_test() {
        let mut rng = rand::rng();
        let n: usize = 3;
        for i in 0..2usize.pow(n as u32) {
            let x = Scalar::random(&mut rng);
            let (prover, ck, _) = setup_prover(&mut rng, i, n);
            let response = prover.compute_response(&x);
            for j in 0..n {
                assert_eq!(
                    PedersenCommitment::commit_with(&response.f[j], &response.z_a[j], &ck)
                        .get_commitment(),
                    x * prover.commitment_message.c_l[j] + prover.commitment_message.c_a[j]
                );

                assert_eq!(
                    PedersenCommitment::commit_with(&Scalar::ZERO, &response.z_b[j], &ck)
                        .get_commitment(),
                    (x - response.f[j]) * prover.commitment_message.c_l[j]
                        + prover.commitment_message.c_b[j]
                );
            }
        }
    }
    #[test]
    fn final_equality_test() {
        let mut rng = rand::rng();
        let n: usize = 3;
        let two_pow_n = 2usize.pow(n as u32);
        for k in 0..two_pow_n {
            let x = Scalar::random(&mut rng);
            let (prover, ck, commit_ring) = setup_prover(&mut rng, k, n);
            let response = prover.compute_response(&x);
            let mut first_factor = RistrettoPoint::identity();
            for i in 0..two_pow_n {
                let mut power_of_commitment = Scalar::ONE;
                for j in 0..n {
                    if (i >> j) & 1 == 1 {
                        power_of_commitment *= response.f[j];
                    } else {
                        power_of_commitment *= x - response.f[j];
                    }
                }
                first_factor += commit_ring[i] * power_of_commitment;
            }
            let mut sec_factor = RistrettoPoint::identity();
            let mut x_exp = Scalar::ONE;
            for ka in 0..n {
                sec_factor += prover.commitment_message.c_d[ka] * (-x_exp);
                x_exp *= x;
            }
            assert_eq!(
                first_factor + sec_factor,
                PedersenCommitment::commit_with(&Scalar::ZERO, &response.z_d, &ck).get_commitment()
            )
        }
    }

    #[test]
    fn final_equality_test_negative() {
        let mut rng = rand::rng();
        let n: usize = 3;
        let two_pow_n = 2usize.pow(n as u32);
        for k in 0..two_pow_n {
            let x = Scalar::random(&mut rng);
            let (mut prover, ck, commit_ring) = setup_prover(&mut rng, k, n);
            prover.r = Scalar::random(&mut rng);
            let response = prover.compute_response(&x);
            let mut first_factor = RistrettoPoint::identity();
            for i in 0..two_pow_n {
                let mut power_of_commitment = Scalar::ONE;
                for j in 0..n {
                    if (i >> j) & 1 == 1 {
                        power_of_commitment *= response.f[j];
                    } else {
                        power_of_commitment *= x - response.f[j];
                    }
                }
                first_factor += commit_ring[i] * power_of_commitment;
            }
            let mut sec_factor = RistrettoPoint::identity();
            let mut x_exp = Scalar::ONE;
            for ka in 0..n {
                sec_factor += prover.commitment_message.c_d[ka] * (-x_exp);
                x_exp *= x;
            }
            assert_ne!(
                first_factor + sec_factor,
                PedersenCommitment::commit_with(&Scalar::ZERO, &response.z_d, &ck).get_commitment()
            )
        }
    }

    #[test]
    fn compute_d_phi_test() {
        let n = 3;
        let mut rng = rand::rng();
        let r = Scalar::random(&mut rng);
        let ck = Ck::new(&mut rng);
        let nul_commit = PedersenCommitment::commit_with(&Scalar::ZERO, &r, &ck);
        let mut a_j = vec![];
        let mut w_i = vec![];
        for _i in 0..n {
            a_j.push(Scalar::random(&mut rng));
            w_i.push(Scalar::random(&mut rng));
        }
        for i in 0..8 {
            let opened_ring = make_opened_commit_array(i, 8, &mut rng, &ck, &nul_commit);
            let mut m_i: Vec<Scalar> = vec![];
            let mut y_i: Vec<Scalar> = vec![];

            for j in 0..opened_ring.len() {
                m_i.push(opened_ring[j].open().0);
                y_i.push(opened_ring[j].open().1);
            }
            let l_bits = num_as_bits(&i, &n);
            let (d_w_i, phi_w_i) = Prover::compute_d_phi(&l_bits, &a_j, &w_i, &r, &opened_ring);

            let computed_table = build_table_p_i(&l_bits, &a_j);
            let mut d_k_computed: Vec<Scalar> = vec![];
            let mut phi_k_computed: Vec<Scalar> = vec![];

            for k in 0..n {
                let mut temp_sum_d = Scalar::ZERO;
                let mut temp_sum_phi = Scalar::ZERO;

                for j in 0..8 {
                    temp_sum_d += m_i[j] * computed_table[j][k];
                    temp_sum_phi += y_i[j] * computed_table[j][k];
                }
                d_k_computed.push(temp_sum_d);
                phi_k_computed.push(temp_sum_phi);
            }
            for k in 0..n {
                assert_eq!(polynom::horner_scheme(&d_k_computed, &w_i[k]), d_w_i[k]);
                assert_eq!(polynom::horner_scheme(&phi_k_computed, &w_i[k]), phi_w_i[k])
            }
        }
    }
}
