use curve25519_dalek::{RistrettoPoint, Scalar};
#[derive(Clone)]
/// CommitmentMessage struct contains first message,
/// that prover must send to verifier:
/// c_l: commitments to l's bits,
/// c_a: commitments to randomness a_j
/// c_b: commitments to l_j*a*j
/// c_d: commitments to coefficient of d(x).
/// Length of all vectors equals n
pub struct CommitmentMessage {
    pub c_l: Vec<RistrettoPoint>,
    pub c_a: Vec<RistrettoPoint>,
    pub c_b: Vec<RistrettoPoint>,
    pub c_d: Vec<RistrettoPoint>,
}

#[derive(Clone)]
/// Response struct contains second message,
/// that prover must send to verifier. Response to challenge x:
/// f: values, that open x * c_l + c_a
///     f_j = l_j·x + a_j
/// z_a: commitment to f
/// z_b: commitment to null
/// z_d: single scalar for final verification
/// Length of all vectors equals n
pub struct Response {
    pub f: Vec<Scalar>,
    pub z_a: Vec<Scalar>,
    pub z_b: Vec<Scalar>,
    pub z_d: Scalar,
}
impl CommitmentMessage {
    pub fn new(
        c_l: Vec<RistrettoPoint>,
        c_a: Vec<RistrettoPoint>,
        c_b: Vec<RistrettoPoint>,
        c_d: Vec<RistrettoPoint>,
    ) -> Self {
        Self { c_l, c_a, c_b, c_d }
    }
    pub fn open(
        &self,
    ) -> (
        &Vec<RistrettoPoint>,
        &Vec<RistrettoPoint>,
        &Vec<RistrettoPoint>,
        &Vec<RistrettoPoint>,
    ) {
        (&self.c_l, &self.c_a, &self.c_b, &self.c_d)
    }
}

impl Response {
    pub fn new(f: Vec<Scalar>, z_a: Vec<Scalar>, z_b: Vec<Scalar>, z_d: Scalar) -> Self {
        Self { f, z_a, z_b, z_d }
    }
    pub fn open(&self) -> (&Vec<Scalar>, &Vec<Scalar>, &Vec<Scalar>, &Scalar) {
        (&self.f, &self.z_a, &self.z_b, &self.z_d)
    }
}
