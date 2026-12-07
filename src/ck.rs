use curve25519_dalek::{RistrettoPoint, constants::RISTRETTO_BASEPOINT_POINT};
use rand::rngs::ThreadRng;
// Struct contain public commitment key,
// that uses in Pedersen commitment and Fiat-Shamir
pub struct Ck {
    pub g: RistrettoPoint,
    pub h: RistrettoPoint,
}
impl Ck {
    // Generates a key with fixed g and random h.
    // The creator of the key knows log_g(h), which breaks the binding
    // property, so it is fine for tests and benchmarks only.
    // A real system must derive h by hashing a fixed string to a point
    pub fn new(rng: &mut ThreadRng) -> Self {
        let h = RistrettoPoint::random(rng);
        Self {
            g: RISTRETTO_BASEPOINT_POINT,
            h,
        }
    }
}
