use curve25519_dalek::{RistrettoPoint, Scalar};
use one_of_many::{
    ck::Ck,
    errors::Error,
    fiat_shamir::fiat_shamir_challenge,
    pedersen_commit::PedersenCommitment,
    prover::Prover,
    simulation::{make_opened_commit_array, make_prover_generic, make_prover_known, num_as_bits},
    verifier::verify,
};
use rand::rngs::ThreadRng;

// Full test for known and generic prover, for all l in n 1-4
// Creating prover, computing challange, response, call verify.
// Test mustn't cause any error in all iterarion.
fn prove_verify_complete_test_general(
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
            let nul_commitment = PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
            let (prover, commitment_ring) = get_prover(l, &nul_commitment, n, &ck, &mut rng);
            let x = fiat_shamir_challenge(
                &ck,
                &commitment_ring,
                &prover.commitment_message,
                "smth".as_bytes(),
            );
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
fn prove_verify_complete_test_generic() -> Result<(), Error> {
    prove_verify_complete_test_general(|l, nul_commitment, n, ck, rng| {
        make_prover_generic(l, nul_commitment, n, ck, rng)
    })?;
    Ok(())
}
#[test]
fn prove_verify_complete_test_known() -> Result<(), Error> {
    prove_verify_complete_test_general(|l, nul_commitment, n, ck, rng| {
        make_prover_known(l, nul_commitment, n, ck, rng)
    })?;
    Ok(())
}

// That test creates two different type prover in the same ring,
// every proof verifying separeted
#[test]
fn different_way_prove() -> Result<(), Error> {
    let mut rng = rand::rng();
    let ck = Ck::new(&mut rng);
    for n in 1..5 {
        let nn: usize = 2_usize.pow(n as u32);
        for l in 0..nn {
            let nul_commitment = PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
            let commitment_ring = make_opened_commit_array(l, nn, &mut rng, &ck, &nul_commitment);
            let mut unknown_commitment_ring: Vec<RistrettoPoint> = Vec::with_capacity(nn);
            for j in 0..nn {
                unknown_commitment_ring.push(commitment_ring[j].get_commitment());
            }
            let prover_generic = Prover::prover_generic(
                &ck,
                &mut rng,
                &num_as_bits(&l, &n),
                &nul_commitment.open().1,
                &unknown_commitment_ring,
            );
            let prover_known = Prover::prover_known_openings(
                &ck,
                &mut rng,
                &num_as_bits(&l, &n),
                &commitment_ring,
            );
            let x_generic = fiat_shamir_challenge(
                &ck,
                &unknown_commitment_ring,
                &prover_generic.commitment_message,
                "smth".as_bytes(),
            );

            let x_known = fiat_shamir_challenge(
                &ck,
                &unknown_commitment_ring,
                &prover_known.commitment_message,
                "smth".as_bytes(),
            );

            let response_generic = prover_generic.compute_response(&x_generic);
            let response_known = prover_known.compute_response(&x_known);

            verify(
                &prover_generic.commitment_message,
                &response_generic,
                &unknown_commitment_ring,
                &ck,
                &x_generic,
            )?;

            verify(
                &prover_known.commitment_message,
                &response_known,
                &unknown_commitment_ring,
                &ck,
                &x_known,
            )?;
        }
    }
    Ok(())
}
