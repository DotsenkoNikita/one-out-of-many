use crate::ck::Ck;
use crate::errors::Error;
use curve25519_dalek::{ristretto::RistrettoPoint, scalar::Scalar};
use rand::rngs::ThreadRng;

#[derive(Clone, Copy)]
// PedersenCommitment struct contains full opened commitment,
// from prover's point of view.
// Com_ck(s,t) = g*s + h*t, where
// s - secret value (e.g. Scalar::ZERO, Scalar::random())
// t - random value,
// g, h - separated generators
pub struct PedersenCommitment {
    c: RistrettoPoint,
    t: Scalar,
    s: Scalar,
}

impl PedersenCommitment {
    fn new(commitment: RistrettoPoint, tr: Scalar, secret: Scalar) -> Self {
        Self {
            c: commitment,
            t: tr,
            s: secret,
        }
    }
    /// Commit_random takes secret, rnd generator and ck.
    /// Function generates t and commit secret S.
    /// Return PedersenCommitment object
    pub fn commit_random(s: &Scalar, rng: &mut ThreadRng, ck: &Ck) -> PedersenCommitment {
        let t = Scalar::random(rng);
        PedersenCommitment::new(ck.g * s + ck.h * t, t, *s)
    }

    /// Commit_with provides ability to make commitment with determinated t.
    /// Function commit secret s with determinated randomness t.
    /// Return PedersenCommitment object
    pub fn commit_with(s: &Scalar, t: &Scalar, ck: &Ck) -> PedersenCommitment {
        PedersenCommitment::new(ck.g * s + ck.h * t, *t, *s)
    }
    pub fn get_commitment(&self) -> RistrettoPoint {
        self.c
    }
    /// Function return a tuple (s,t)
    pub fn open(&self) -> (Scalar, Scalar) {
        (self.s, self.t)
    }
}
/// Function check, if g*s + h*t == commitment.
/// Otherwise return InvalidCommitment error
pub fn check_commitment(
    commitment: &RistrettoPoint,
    s: &Scalar,
    t: &Scalar,
    ck: &Ck,
) -> Result<(), Error> {
    if *commitment == ck.g * s + ck.h * t {
        Ok(())
    } else {
        Err(Error::InvalidCommitment)
    }
}
/// Function takes vector of secrets S and randomness t and ck,
/// and computing commitments to all s and t
/// Panic, if length of vectors doesn't equals
pub fn commit_array(s_vec: &[Scalar], t_vec: &[Scalar], ck: &Ck) -> Vec<RistrettoPoint> {
    assert_eq!(s_vec.len(), t_vec.len());
    let mut committed_vec: Vec<RistrettoPoint> = Vec::with_capacity(s_vec.len());
    for (s, t) in s_vec.iter().zip(t_vec.iter()) {
        committed_vec.push(PedersenCommitment::commit_with(s, t, ck).get_commitment());
    }
    committed_vec
}
#[cfg(test)]
mod tests {

    use super::*;
    fn commit_random(rng: &mut ThreadRng) -> (PedersenCommitment, Ck) {
        let ck = Ck::new(rng);
        let temp_s = Scalar::random(rng);
        let commitment = PedersenCommitment::commit_random(&temp_s, rng, &ck);
        (commitment, ck)
    }
    #[test]
    fn commit_and_open() -> Result<(), Error> {
        let mut rng = rand::rng();
        let (commitment, ck) = commit_random(&mut rng);
        let (s, t) = commitment.open();
        check_commitment(&commitment.get_commitment(), &s, &t, &ck)?;
        Ok(())
    }

    #[test]
    fn wrong_t() {
        let mut rng = rand::rng();
        let (commitment, ck) = commit_random(&mut rng);
        let rand_t = Scalar::random(&mut rng);
        let err = check_commitment(
            &commitment.get_commitment(),
            &commitment.open().0,
            &rand_t,
            &ck,
        )
        .unwrap_err();
        assert!(matches!(err, Error::InvalidCommitment));
    }

    #[test]
    fn wrong_secret() {
        let mut rng = rand::rng();
        let (commitment, ck) = commit_random(&mut rng);
        let rand_secret = Scalar::random(&mut rng);
        let err = check_commitment(
            &commitment.get_commitment(),
            &rand_secret,
            &commitment.open().1,
            &ck,
        )
        .unwrap_err();
        assert!(matches!(err, Error::InvalidCommitment));
    }

    #[test]
    fn wrong_commitment() {
        let mut rng = rand::rng();
        let (commitment, ck) = commit_random(&mut rng);
        let rand_commitment = RistrettoPoint::random(&mut rng);
        let (s, t) = commitment.open();
        let err = check_commitment(&rand_commitment, &s, &t, &ck).unwrap_err();
        assert!(matches!(err, Error::InvalidCommitment));
    }
    #[test]
    fn homomorphic_test() -> Result<(), Error> {
        let mut rng = rand::rng();
        let (first_commitment, ck) = commit_random(&mut rng);
        let temp_s = Scalar::random(&mut rng);
        let sec_commitment = PedersenCommitment::commit_random(&temp_s, &mut rng, &ck);
        let (first_s, first_t) = first_commitment.open();
        let (sec_s, sec_t) = sec_commitment.open();

        let s_sum = first_s + sec_s;
        let t_sum = first_t + sec_t;

        check_commitment(
            &(first_commitment.get_commitment() + sec_commitment.get_commitment()),
            &s_sum,
            &t_sum,
            &ck,
        )?;
        Ok(())
    }

    #[test]
    fn wrong_homomorphic_test() {
        let mut rng = rand::rng();
        let (first_commitment, ck) = commit_random(&mut rng);
        let temp_s = Scalar::random(&mut rng);
        let sec_commitment = PedersenCommitment::commit_random(&temp_s, &mut rng, &ck);
        let (first_s, first_t) = first_commitment.open();
        let (sec_s, sec_t) = sec_commitment.open();

        let s_sum = first_s + sec_s + Scalar::ONE;
        let t_sum = first_t + sec_t;

        let err = check_commitment(
            &(first_commitment.get_commitment() + sec_commitment.get_commitment()),
            &s_sum,
            &t_sum,
            &ck,
        )
        .unwrap_err();
        assert!(matches!(err, Error::InvalidCommitment));
    }

    #[test]
    fn commit_to_zero() -> Result<(), Error> {
        let mut rng = rand::rng();
        let ck = Ck::new(&mut rng);
        let t_temp = Scalar::random(&mut rng);
        let commitment = PedersenCommitment::commit_with(&Scalar::ZERO, &t_temp, &ck);
        let (s, t) = commitment.open();
        check_commitment(&commitment.get_commitment(), &s, &t, &ck)?;
        assert_eq!(s, Scalar::ZERO);
        Ok(())
    }

    #[test]
    fn commit_to_one() -> Result<(), Error> {
        let mut rng = rand::rng();
        let ck = Ck::new(&mut rng);
        let t_temp = Scalar::random(&mut rng);
        let commitment = PedersenCommitment::commit_with(&Scalar::ONE, &t_temp, &ck);
        let (s, t) = commitment.open();
        check_commitment(&commitment.get_commitment(), &s, &t, &ck)?;
        assert_eq!(s, Scalar::ONE);
        Ok(())
    }
}
