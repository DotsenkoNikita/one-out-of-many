use curve25519_dalek::{RistrettoPoint, Scalar};
use one_of_many::{
    ck::Ck,
    errors::Error,
    fiat_shamir::fiat_shamir_challenge,
    message_structs::{CommitmentMessage, Response},
    pedersen_commit::PedersenCommitment,
    prover::Prover,
    simulation::{make_prover_generic, make_prover_known},
    verifier::verify,
};
use rand::rngs::ThreadRng;

// File contains integration negative test to non-interative protocol
// Prover builds x from Fiat-Shamir transformation,
// than one of the components modifying and calls the verify function.
// Expecting error from errors::Error

// Corrupts one component after the proof is built, then checks that verify
// rejects it. Expecting BitCommitmentCheckError(0) because:
// m, ring and ck change the verifier's x,
// z_a breaks the same check directly.
fn corrupted_smth_general(
    expected_err: Error,
    get_prover: impl Fn(
        usize,
        &PedersenCommitment,
        usize,
        &Ck,
        &mut ThreadRng,
    ) -> (Prover, Vec<RistrettoPoint>),
    corrupt: impl Fn(
        &mut Vec<u8>,
        &mut Vec<RistrettoPoint>,
        &mut CommitmentMessage,
        &mut Ck,
        &mut Response,
    ),
) {
    let mut rng = rand::rng();
    for n in 1..5 {
        let nn: usize = 2_usize.pow(n as u32);
        for l in 0..nn {
            let mut ck = Ck::new(&mut rng);
            let nul_commitment = PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
            let (mut prover, mut commitment_ring) =
                get_prover(l, &nul_commitment, n, &ck, &mut rng);
            let mut m = "smth".as_bytes();
            let x = fiat_shamir_challenge(&ck, &commitment_ring, &prover.commitment_message, m);
            let mut response = prover.compute_response(&x);
            let mut temp_m = m.to_vec();
            corrupt(
                &mut temp_m,
                &mut commitment_ring,
                &mut prover.commitment_message,
                &mut ck,
                &mut response,
            );

            m = temp_m.as_slice();
            let x_as_verifier =
                fiat_shamir_challenge(&ck, &commitment_ring, &prover.commitment_message, m);
            let err = verify(
                &prover.commitment_message,
                &response,
                &commitment_ring,
                &ck,
                &x_as_verifier,
            )
            .unwrap_err();
            assert_eq!(err, expected_err);
        }
    }
}
#[test]
fn corrupted_m_generic_test() {
    corrupted_smth_general(
        Error::BitCommitmentCheckError(0),
        |l, nul_commitment, n, ck, rng| make_prover_generic(l, nul_commitment, n, ck, rng),
        |m, _, _, _, _| {
            m.clear();
            m.extend_from_slice("another thing".as_bytes());
        },
    );
}
#[test]
fn corrupted_m_known_test() {
    corrupted_smth_general(
        Error::BitCommitmentCheckError(0),
        |l, nul_commitment, n, ck, rng| make_prover_known(l, nul_commitment, n, ck, rng),
        |m, _, _, _, _| {
            m.clear();
            m.extend_from_slice("another thing".as_bytes());
        },
    );
}
#[test]
fn corrupted_ring_generic_test() {
    corrupted_smth_general(
        Error::BitCommitmentCheckError(0),
        |l, nul_commitment, n, ck, rng| make_prover_generic(l, nul_commitment, n, ck, rng),
        |_, ring, _, _, _| {
            ring[0] = RistrettoPoint::random(&mut rand::rng());
        },
    );
}
#[test]
fn corrupted_ring_known_test() {
    corrupted_smth_general(
        Error::BitCommitmentCheckError(0),
        |l, nul_commitment, n, ck, rng| make_prover_known(l, nul_commitment, n, ck, rng),
        |_, ring, _, _, _| {
            ring[0] = RistrettoPoint::random(&mut rand::rng());
        },
    );
}
#[test]
fn corrupted_response_generic_test() {
    corrupted_smth_general(
        Error::BitCommitmentCheckError(0),
        |l, nul_commitment, n, ck, rng| make_prover_generic(l, nul_commitment, n, ck, rng),
        |_, _, _, _, response| {
            response.z_a[0] = Scalar::random(&mut rand::rng());
        },
    );
}
#[test]
fn corrupted_response_known_test() {
    corrupted_smth_general(
        Error::BitCommitmentCheckError(0),
        |l, nul_commitment, n, ck, rng| make_prover_known(l, nul_commitment, n, ck, rng),
        |_, _, _, _, response| {
            response.z_a[0] = Scalar::random(&mut rand::rng());
        },
    );
}

#[test]
fn corrupted_ck_generic_test() {
    corrupted_smth_general(
        Error::BitCommitmentCheckError(0),
        |l, nul_commitment, n, ck, rng| make_prover_generic(l, nul_commitment, n, ck, rng),
        |_, _, _, ck, _| {
            ck.h = RistrettoPoint::random(&mut rand::rng());
        },
    );
}
#[test]
fn corrupted_ck_known_test() {
    corrupted_smth_general(
        Error::BitCommitmentCheckError(0),
        |l, nul_commitment, n, ck, rng| make_prover_known(l, nul_commitment, n, ck, rng),
        |_, _, _, ck, _| {
            ck.h = RistrettoPoint::random(&mut rand::rng());
        },
    );
}
