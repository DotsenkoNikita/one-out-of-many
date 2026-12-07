use curve25519_dalek::{RistrettoPoint, Scalar, traits::Identity};

use crate::{
    ck,
    errors::Error,
    message_structs::{CommitmentMessage, Response},
    pedersen_commit::PedersenCommitment,
};
/// Verifying function checking proof for commitment ring
/// If proof is rejected, returns Error
/// As arguments takes messages with commitment and response
/// Challenge takes with Fiar-Shamir transform, in non-interactive form
pub fn verify(
    first_message: &CommitmentMessage,
    response: &Response,
    commit_ring: &[RistrettoPoint],
    ck: &ck::Ck,
    x: &Scalar,
) -> Result<(), Error> {
    let two_pow_n = commit_ring.len();
    // N = 2^n, n >= 1
    if two_pow_n == 1 || !two_pow_n.is_power_of_two() {
        return Err(Error::InvalidCommitRingSize {
            real_size: commit_ring.len(),
        });
    }
    let n: usize = two_pow_n.trailing_zeros() as usize;
    let (c_l, c_a, c_b, c_d) = first_message.open();
    // All arrays must contains n element. Otherwise, return Error
    if c_l.len() != n || c_a.len() != n || c_b.len() != n || c_d.len() != n {
        return Err(Error::InvalidCommitmentVecSize(n));
    }
    let (f, z_a, z_b, z_d) = response.open();
    if f.len() != n || z_a.len() != n || z_b.len() != n {
        return Err(Error::InvalidResponseVecSize(n));
    }
    for i in 0..n {
        // Fisrt verification check c_l, c_a opens with f, z_a values
        // Returns BitCommitmentCheckError, if proofs rejected
        if c_l[i] * x + c_a[i]
            != PedersenCommitment::commit_with(&f[i], &z_a[i], ck).get_commitment()
        {
            return Err(Error::BitCommitmentCheckError(i));
        }
        // Returns BitCommitmentOpenError, if proofs rejected
        // Second verification check that l_i = 0 or 1
        if c_l[i] * (x - f[i]) + c_b[i]
            != PedersenCommitment::commit_with(&Scalar::ZERO, &z_b[i], ck).get_commitment()
        {
            return Err(Error::BitCommitmentOpenError(i));
        }
    }
    let mut first_factor = RistrettoPoint::identity();
    for (i, commit_ring_i) in commit_ring.iter().enumerate() {
        let mut power_of_commitment = Scalar::ONE;
        for (j, f_j) in f.iter().enumerate() {
            if (i >> j) & 1 == 1 {
                power_of_commitment *= f_j;
            } else {
                power_of_commitment *= x - f_j;
            }
        }
        first_factor += commit_ring_i * power_of_commitment;
    }
    let mut sec_factor = RistrettoPoint::identity();
    let mut x_exp = Scalar::ONE;
    for c_d_k in c_d.iter() {
        sec_factor += c_d_k * (-x_exp);
        x_exp *= x;
    }
    // Final check verifying:
    // Σ_N-1 (Π_n-1 f_{j,i_j}) * c_i - Σ_n-1 x^k · c_d_k  =  Com(0; z_d),
    // where:
    // 1. N = 2^n
    // 2. i_j = j bit of l
    // 3. f_j_1 = f_j
    // 4. f_j_0 = x - f_j
    if first_factor + sec_factor
        != PedersenCommitment::commit_with(&Scalar::ZERO, z_d, ck).get_commitment()
    {
        return Err(Error::FinalCheckError);
    }
    Ok(())
}

#[cfg(test)]

mod tests {

    use crate::{
        prover::Prover,
        simulation::{self, num_as_bits},
    };

    use super::*;
    fn invalid_len_vec_simulation(
        corrupt: impl Fn(&mut CommitmentMessage, &mut Response),
        expected: impl Fn(usize) -> Error,
    ) {
        let mut rng = rand::rng();
        let n = 3;
        let (prover, ck, commit_ring) = simulation::setup_prover(&mut rng, 1, 3);
        let x = Scalar::random(&mut rng);
        let mut response = prover.compute_response(&x);
        let mut commitment_message = prover.commitment_message;
        corrupt(&mut commitment_message, &mut response);
        let err = verify(&commitment_message, &response, &commit_ring, &ck, &x).unwrap_err();
        assert_eq!(err, expected(n));
    }
    fn corrupted_commitment_simulation(
        corrupt: impl Fn(&mut CommitmentMessage, &mut Response, usize),
        expected: impl Fn(usize) -> Error,
    ) {
        let mut rng = rand::rng();
        for n in 1..5 {
            for l in 0..2usize.pow(n as u32) {
                let (prover, ck, commit_ring) = simulation::setup_prover(&mut rng, l, n);
                let x = Scalar::random(&mut rng);
                let response = prover.compute_response(&x);
                let mut response_copy = response;
                let mut message_copy = prover.commitment_message;
                corrupt(&mut message_copy, &mut response_copy, n - 1);
                let err = verify(&message_copy, &response_copy, &commit_ring, &ck, &x).unwrap_err();

                assert_eq!(err, expected(n - 1));
            }
        }
    }
    #[test]
    fn verify_complitness_test() -> Result<(), Error> {
        let mut rng = rand::rng();
        for n in 1..5 {
            for l in 0..2usize.pow(n as u32) {
                let (prover, ck, commit_ring) = simulation::setup_prover(&mut rng, l, n);
                let x = Scalar::random(&mut rng);
                let response = prover.compute_response(&x);
                verify(&prover.commitment_message, &response, &commit_ring, &ck, &x)?;
            }
        }
        Ok(())
    }
    #[test]
    fn c_a_corrupted_test() {
        corrupted_commitment_simulation(
            |message, _response, j| message.c_a[j] = RistrettoPoint::random(&mut rand::rng()),
            |j| Error::BitCommitmentCheckError(j),
        );
    }
    #[test]
    fn c_b_corrupted_test() {
        corrupted_commitment_simulation(
            |message, _response, j| message.c_b[j] = RistrettoPoint::random(&mut rand::rng()),
            |j| Error::BitCommitmentOpenError(j),
        );
    }
    #[test]
    fn c_l_corrupted_test() {
        corrupted_commitment_simulation(
            |message, _response, j| message.c_l[j] = RistrettoPoint::random(&mut rand::rng()),
            |j| Error::BitCommitmentCheckError(j),
        );
    }
    #[test]
    fn c_d_corrupted_test() {
        corrupted_commitment_simulation(
            |message, _response, j| message.c_d[j] = RistrettoPoint::random(&mut rand::rng()),
            |_j| Error::FinalCheckError,
        );
    }
    #[test]
    fn f_j_corrupted_test() {
        corrupted_commitment_simulation(
            |_message, response, j| response.f[j] = Scalar::random(&mut rand::rng()),
            |j| Error::BitCommitmentCheckError(j),
        );
    }
    #[test]
    fn z_a_corrupted_test() {
        corrupted_commitment_simulation(
            |_message, response, j| response.z_a[j] = Scalar::random(&mut rand::rng()),
            |j| Error::BitCommitmentCheckError(j),
        );
    }

    #[test]
    fn z_b_corrupted_test() {
        corrupted_commitment_simulation(
            |_message, response, j| response.z_b[j] = Scalar::random(&mut rand::rng()),
            |j| Error::BitCommitmentOpenError(j),
        );
    }
    #[test]
    fn z_d_corrupted_test() {
        corrupted_commitment_simulation(
            |_message, response, _j| response.z_d = Scalar::random(&mut rand::rng()),
            |_j| Error::FinalCheckError,
        );
    }
    #[test]
    fn r_corrupted_test() {
        let mut rng = rand::rng();
        for n in 1..5 {
            for l in 0..2usize.pow(n as u32) {
                let x = Scalar::random(&mut rng);
                let wrong_r = Scalar::random(&mut rng);
                let ck = ck::Ck::new(&mut rng);
                let nul_commitment =
                    PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
                let commit_ring =
                    simulation::make_commit_point_array(l, 1 << n, &mut rng, &ck, &nul_commitment);
                let prover: Prover = Prover::prover_generic(
                    &ck,
                    &mut rng,
                    &num_as_bits(&l, &n),
                    &wrong_r,
                    &commit_ring,
                );
                let response = prover.compute_response(&x);
                let err = verify(&prover.commitment_message, &response, &commit_ring, &ck, &x)
                    .unwrap_err();
                assert_eq!(err, Error::FinalCheckError);
            }
        }
    }
    #[test]
    fn invalid_ring_size_test() {
        let mut rng = rand::rng();
        for i in [0, 1, 3, 6] {
            let (prover, ck, _) = simulation::setup_prover(&mut rng, 1, 3);
            let x = Scalar::random(&mut rng);
            let response = prover.compute_response(&x);
            let corrupted_ring = vec![RistrettoPoint::random(&mut rng); i];
            let err = verify(
                &prover.commitment_message,
                &response,
                &corrupted_ring,
                &ck,
                &x,
            )
            .unwrap_err();
            assert_eq!(err, Error::InvalidCommitRingSize { real_size: i });
        }
    }
    #[test]
    fn invalid_commit_message_vec_size() {
        invalid_len_vec_simulation(
            |message, _| {
                message.c_a.pop();
            },
            |j| Error::InvalidCommitmentVecSize(j),
        );

        invalid_len_vec_simulation(
            |message, _| {
                message.c_b.pop();
            },
            |j| Error::InvalidCommitmentVecSize(j),
        );

        invalid_len_vec_simulation(
            |message, _| {
                message.c_l.pop();
            },
            |j| Error::InvalidCommitmentVecSize(j),
        );

        invalid_len_vec_simulation(
            |message, _| {
                message.c_d.pop();
            },
            |j| Error::InvalidCommitmentVecSize(j),
        );
    }
    #[test]
    fn invalid_response_vec_size() {
        invalid_len_vec_simulation(
            |_, response| {
                response.f.pop();
            },
            |j| Error::InvalidResponseVecSize(j),
        );

        invalid_len_vec_simulation(
            |_, response| {
                response.z_a.pop();
            },
            |j| Error::InvalidResponseVecSize(j),
        );

        invalid_len_vec_simulation(
            |_, response| {
                response.z_b.pop();
            },
            |j| Error::InvalidResponseVecSize(j),
        );
    }
}
