use crate::{ck, ck::Ck, pedersen_commit::PedersenCommitment, prover::Prover};
use curve25519_dalek::{RistrettoPoint, Scalar};
use rand::rngs::ThreadRng;
// That module provides generating of randomness values,
// and don't participate in protocol. Uses only for testing

// Function crates random commitment ring with N-1 random commitment,
// and with null's commitment in l position.
// Returns only RistrettoPoint, so it simulate real commitment ring
pub fn make_commit_point_array(
    nul_index: usize,
    size: usize,
    rng: &mut ThreadRng,
    ck: &ck::Ck,
    nul_commitment: &PedersenCommitment,
) -> Vec<RistrettoPoint> {
    let mut only_point: Vec<RistrettoPoint> = Vec::with_capacity(size);
    let mas = make_opened_commit_array(nul_index, size, rng, ck, nul_commitment);
    for mas_i in mas.iter() {
        only_point.push(mas_i.get_commitment());
    }
    only_point
}

// function crates random commitment ring with N-1 random commitment,
// and with null's commitment in l position.
// Returns PeddersenCommitment's array, wheere prover knows all openings
pub fn make_opened_commit_array(
    nul_index: usize,
    size: usize,
    rng: &mut ThreadRng,
    ck: &ck::Ck,
    nul_commitment: &PedersenCommitment,
) -> Vec<PedersenCommitment> {
    assert!(
        size.is_power_of_two(),
        "Error! N must be power of 2 (instead of {})",
        size
    );
    assert!(
        nul_index < size,
        "Error! index of nul's commitment ({}) must be lower than N({})",
        nul_index,
        size
    );
    let mut opened_ring: Vec<PedersenCommitment> = Vec::with_capacity(size);
    for i in 0..size {
        if nul_index != i {
            opened_ring.push(PedersenCommitment::commit_random(
                &Scalar::random(rng),
                rng,
                ck,
            ));
        } else {
            opened_ring.push(*nul_commitment);
        }
    }
    opened_ring
}
// Function return random generated null'c commitment,
// commitment ring and creates Prover with that values
pub fn setup_prover(
    rng: &mut ThreadRng,
    nul_index: usize,
    n: usize,
) -> (Prover, Ck, Vec<RistrettoPoint>) {
    let ck = ck::Ck::new(rng);
    let nul_commitment = PedersenCommitment::commit_random(&Scalar::ZERO, rng, &ck);
    let commit_ring = make_commit_point_array(nul_index, 1 << n, rng, &ck, &nul_commitment);
    (
        Prover::prover_generic(
            &ck,
            rng,
            &num_as_bits(&nul_index, &n),
            &nul_commitment.open().1,
            &commit_ring,
        ),
        ck,
        commit_ring,
    )
}
pub fn elementwise_mul(poly_1: &[Scalar], poly_2: &[Scalar]) -> Vec<Scalar> {
    assert_eq!(poly_1.len(), poly_2.len());
    let mut result_vec: Vec<Scalar> = Vec::with_capacity(poly_1.len());
    for (p1, p2) in poly_1.iter().zip(poly_2.iter()) {
        result_vec.push(p1 * p2);
    }
    result_vec
}
pub fn random_fill_scalars(size: usize, rng: &mut ThreadRng) -> Vec<Scalar> {
    let mut temp_vec: Vec<Scalar> = vec![];
    for _i in 0..size {
        temp_vec.push(Scalar::random(rng));
    }
    temp_vec
}
pub fn num_as_bits(number: &usize, n: &usize) -> Vec<Scalar> {
    let mut l_bit: Vec<Scalar> = vec![];
    for i in 0..*n {
        l_bit.push(Scalar::from(((number >> i) & 1) as u8));
    }
    l_bit
}
pub fn bits_as_num(bits: &[Scalar]) -> usize {
    let mut temp_sum: usize = 0;
    for (i, bit_i) in bits.iter().enumerate() {
        if *bit_i == Scalar::ONE {
            temp_sum += 2usize.pow(i as u32);
        }
    }
    temp_sum
}

// Function return, commitment ring and creates linked Prover
// Returns only Prover's object and unknown commitment ring
pub fn make_prover_generic(
    l: usize,
    nul_commitment: &PedersenCommitment,
    n: usize,
    ck: &Ck,
    rng: &mut ThreadRng,
) -> (Prover, Vec<RistrettoPoint>) {
    let nn: usize = 2usize.pow(n as u32);
    let commit_ring = make_commit_point_array(l, nn, rng, ck, nul_commitment);
    let prover = Prover::prover_generic(
        ck,
        rng,
        &num_as_bits(&l, &n),
        &nul_commitment.open().1,
        &commit_ring,
    );
    (prover, commit_ring)
}

// Function return, commitment ring and creates linked Prover
// Returns only Prover's object and opened commitment ring
pub fn make_prover_known(
    l: usize,
    nul_commitment: &PedersenCommitment,
    n: usize,
    ck: &Ck,
    rng: &mut ThreadRng,
) -> (Prover, Vec<RistrettoPoint>) {
    let nn: usize = 2usize.pow(n as u32);
    let opened_ring = make_opened_commit_array(l, nn, rng, ck, nul_commitment);

    let prover = Prover::prover_known_openings(ck, rng, &num_as_bits(&l, &n), &opened_ring);
    let mut hiden_commit_ring: Vec<RistrettoPoint> = Vec::with_capacity(n);
    for opened_ring_i in opened_ring.iter() {
        hiden_commit_ring.push(opened_ring_i.get_commitment());
    }
    (prover, hiden_commit_ring)
}
#[cfg(test)]
mod tests {

    use crate::{errors::Error, pedersen_commit::check_commitment};

    use super::*;
    fn test_with_some_index(size: usize, nul_position: usize) {
        let mut rng = rand::rng();
        let ck = ck::Ck::new(&mut rng);
        let zero_commit = PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
        let t = zero_commit.open().1;
        let result_vec = make_commit_point_array(nul_position, size, &mut rng, &ck, &zero_commit);
        for i in 0..size {
            if i != nul_position {
                let err = check_commitment(&result_vec[i], &Scalar::ZERO, &t, &ck).unwrap_err();
                assert!(matches!(err, Error::InvalidCommitment));
            } else {
                let result = check_commitment(&result_vec[i], &Scalar::ZERO, &t, &ck);
                assert!(result.is_ok());
            }
        }
    }

    #[test]
    fn make_array_test() {
        test_with_some_index(8, 0);
        test_with_some_index(8, 7);
        test_with_some_index(8, 4);
        test_with_some_index(2, 1);
        test_with_some_index(4, 3);
    }

    #[test]
    #[should_panic]
    fn size_not_power_of_two() {
        let mut rng = rand::rng();
        let ck = ck::Ck::new(&mut rng);
        let zero_commit = PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
        make_commit_point_array(3, 7, &mut rng, &ck, &zero_commit);
    }
    #[test]
    #[should_panic]
    fn nul_position_bigger_than_size() {
        let mut rng = rand::rng();
        let ck = ck::Ck::new(&mut rng);
        let zero_commit = PedersenCommitment::commit_random(&Scalar::ZERO, &mut rng, &ck);
        make_commit_point_array(10, 8, &mut rng, &ck, &zero_commit);
    }
}
