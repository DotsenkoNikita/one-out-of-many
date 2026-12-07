use curve25519_dalek::{RistrettoPoint, Scalar};
use sha2::{Digest, Sha512};

use crate::{ck::Ck, message_structs::CommitmentMessage};
fn push_len_and_vec(hasher: &mut Sha512, vector: &[RistrettoPoint]) {
    hasher.update((vector.len() as u64).to_le_bytes());
    for i in vector.iter() {
        hasher.update(i.compress().to_bytes());
    }
}
/// Fiat-Shamir transformation turnes interactive protocol
/// into non-interactive.
/// As chellange prover and verifier must use the same x:
/// x = H(mark, G, H, m, commitment_ ring, c_l, c_a, c_b, c_d), where
/// mark: some mark, e.g. protocols version
/// G, H: generator of group
/// m: some context, that know all members, and its length
///     in the most tests is empty
/// for commitment ring and commitment message, we serializates also
/// vectors's length
pub fn fiat_shamir_challenge(
    ck: &Ck,
    commit_ring: &[RistrettoPoint],
    commitment_message: &CommitmentMessage,
    m: &[u8],
) -> Scalar {
    let mut hasher = Sha512::new();
    hasher.update(b"one-out-of-many/v1");
    hasher.update(ck.g.compress().to_bytes());
    hasher.update(ck.h.compress().to_bytes());
    hasher.update((m.len() as u64).to_le_bytes());
    hasher.update(m);

    push_len_and_vec(&mut hasher, commit_ring);
    push_len_and_vec(&mut hasher, &commitment_message.c_l);
    push_len_and_vec(&mut hasher, &commitment_message.c_a);
    push_len_and_vec(&mut hasher, &commitment_message.c_b);
    push_len_and_vec(&mut hasher, &commitment_message.c_d);

    Scalar::from_hash(hasher)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        errors::Error, errors::Error::BitCommitmentCheckError, simulation, verifier::verify,
    };
    // auxiliary function, that provides ability to test
    // every components of chellange as corrupted/modified
    fn modified_components_simulation(
        to_modify: impl Fn(&mut Vec<RistrettoPoint>, &mut Ck, &mut CommitmentMessage, &mut &[u8]),
    ) {
        let mut rng = rand::rng();
        let (mut prover, mut ck, mut commit_ring) = simulation::setup_prover(&mut rng, 1, 3);
        let mut m: &[u8] = "smth".as_bytes();
        let initial_x = fiat_shamir_challenge(&ck, &commit_ring, &prover.commitment_message, m);
        to_modify(
            &mut commit_ring,
            &mut ck,
            &mut prover.commitment_message,
            &mut m,
        );
        assert_ne!(
            initial_x,
            fiat_shamir_challenge(&ck, &commit_ring, &prover.commitment_message, &m)
        );
    }
    #[test]
    fn determ_test() {
        let mut rng = rand::rng();
        let (prover, ck, commit_ring) = simulation::setup_prover(&mut rng, 1, 3);
        assert_eq!(
            fiat_shamir_challenge(&ck, &commit_ring, &prover.commitment_message, &[]),
            fiat_shamir_challenge(&ck, &commit_ring, &prover.commitment_message, &[])
        );
    }
    #[test]
    fn borders_test() {
        let mut rng = rand::rng();
        let (mut prover, ck, mut commit_ring) = simulation::setup_prover(&mut rng, 1, 3);
        let initial_x = fiat_shamir_challenge(&ck, &commit_ring, &prover.commitment_message, &[]);
        prover.commitment_message.c_l.insert(0, commit_ring[7]);
        commit_ring.pop();
        assert_ne!(
            initial_x,
            fiat_shamir_challenge(&ck, &commit_ring, &prover.commitment_message, &[])
        );
    }

    #[test]
    fn modified_commit_ring_test() {
        modified_components_simulation(|commit_ring, _, _, _| {
            commit_ring[0] = RistrettoPoint::random(&mut rand::rng())
        });
    }
    #[test]
    fn modified_ck_test() {
        modified_components_simulation(|_, ck, _, _| {
            ck.h = RistrettoPoint::random(&mut rand::rng())
        });
    }
    #[test]
    fn modified_c_l_test() {
        modified_components_simulation(|_, _, message, _| {
            message.c_l[0] = RistrettoPoint::random(&mut rand::rng())
        });
    }
    #[test]
    fn modified_c_a_test() {
        modified_components_simulation(|_, _, message, _| {
            message.c_a[0] = RistrettoPoint::random(&mut rand::rng())
        });
    }
    #[test]
    fn modified_c_b_test() {
        modified_components_simulation(|_, _, message, _| {
            message.c_b[0] = RistrettoPoint::random(&mut rand::rng())
        });
    }
    #[test]
    fn modified_c_d_test() {
        modified_components_simulation(|_, _, message, _| {
            message.c_d[0] = RistrettoPoint::random(&mut rand::rng())
        });
    }
    #[test]
    fn modified_m_test() {
        modified_components_simulation(|_, _, _, m| {
            *m = "another info".as_bytes();
        });
    }

    #[test]
    fn prove_verify_test() -> Result<(), Error> {
        let mut rng = rand::rng();
        for n in 1..4 {
            for l in 0..2usize.pow(n as u32) {
                let (prover, ck, commit_ring) = simulation::setup_prover(&mut rng, l, n);
                let x = fiat_shamir_challenge(&ck, &commit_ring, &prover.commitment_message, &[]);
                let x_as_verifier =
                    fiat_shamir_challenge(&ck, &commit_ring, &prover.commitment_message, &[]);
                let response = prover.compute_response(&x);
                verify(
                    &prover.commitment_message,
                    &response,
                    &commit_ring,
                    &ck,
                    &x_as_verifier,
                )?;
            }
        }
        Ok(())
    }
    #[test]
    fn prove_verify_test_wrong() {
        let mut rng = rand::rng();
        for n in 1..4 {
            for l in 0..2usize.pow(n as u32) {
                let (prover, ck, commit_ring) = simulation::setup_prover(&mut rng, l, n);
                let x = fiat_shamir_challenge(&ck, &commit_ring, &prover.commitment_message, &[]);
                let x_as_verifier = fiat_shamir_challenge(
                    &ck,
                    &commit_ring,
                    &prover.commitment_message,
                    "smth".as_bytes(),
                );
                let response = prover.compute_response(&x);
                let err = verify(
                    &prover.commitment_message,
                    &response,
                    &commit_ring,
                    &ck,
                    &x_as_verifier,
                )
                .unwrap_err();
                assert_eq!(err, BitCommitmentCheckError(0))
            }
        }
    }
}
