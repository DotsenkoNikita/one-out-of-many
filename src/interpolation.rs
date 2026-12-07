use crate::polynom::{polynom_multiply_to_binomal, polynom_multiply_to_scalar};
use curve25519_dalek::Scalar;

// Interpolation.rs file contains function, that uses "known" prover
// to compute d_i(x) coefficients.
// Prover computes d(w), phi(w) in n points, for further interpolation
// Coefficients containing from lowest to highest.

// For every t = n-1, returns polynomial N_t(x),
// N_t(x) = ∏_j!=t (x-w_j)
fn n_t_compute(w: &[Scalar]) -> Vec<Vec<Scalar>> {
    let n = w.len();
    let mut nn_t: Vec<Vec<Scalar>> = vec![];
    for i in 0..n {
        let mut temp_product: Vec<Scalar> = vec![Scalar::ONE];
        for (j, w_j) in w.iter().enumerate() {
            if j != i {
                temp_product = polynom_multiply_to_binomal(&temp_product, &Scalar::ONE, &-w_j);
            }
        }
        nn_t.push(temp_product);
    }
    nn_t
}
// Compute and returns basis polynomial of Lagrange L_t(x):
// L_t(x) = N_t(x) / ∏_s!=t (w_t - w_s) m
// L_t(w_s) = 1 if s = t; = 0 if s != t
fn l_t_compute(w: &[Scalar]) -> Vec<Vec<Scalar>> {
    let n = w.len();
    let n_t = n_t_compute(w);
    let mut l_t: Vec<Vec<Scalar>> = Vec::with_capacity(n);
    for t in 0..n {
        let mut temp_product = Scalar::ONE;
        for s in 0..n {
            if t != s {
                temp_product *= w[t] - w[s];
            }
        }
        l_t.push(polynom_multiply_to_scalar(&n_t[t], &temp_product.invert()));
    }
    l_t
}

// Function computes for d_w and phi_w simultaneously
// Coefficients for x^k = ∑_t y_t * L_t,k, where:
// L_t,k: coefficients of x^k in L_t
fn c_k_compute(
    d_w: &[Scalar],
    phi_w: &[Scalar],
    l_t: &[Vec<Scalar>],
) -> (Vec<Scalar>, Vec<Scalar>) {
    let n = phi_w.len();
    assert_eq!(n, d_w.len());
    assert_eq!(n, l_t.len());

    let mut c_k_d: Vec<Scalar> = Vec::with_capacity(n);
    let mut c_k_phi: Vec<Scalar> = Vec::with_capacity(n);

    for k in 0..n {
        let mut temp_sum_d = Scalar::ZERO;
        let mut temp_sum_phi = Scalar::ZERO;

        for t in 0..n {
            temp_sum_d += d_w[t] * l_t[t][k];
            temp_sum_phi += phi_w[t] * l_t[t][k];
        }
        c_k_d.push(temp_sum_d);
        c_k_phi.push(temp_sum_phi);
    }
    (c_k_d, c_k_phi)
}
/// interpolate function takes as arguments:
/// w: n distinct points (random, generated for interpolation)
/// d_w, phi_w: values of polynomials d and phi in points w_i
/// Returns coefficients of d and phi as a pair (d, phi)
pub fn interpolate(w: &[Scalar], d_w: &[Scalar], phi_w: &[Scalar]) -> (Vec<Scalar>, Vec<Scalar>) {
    let l_t = l_t_compute(w);
    c_k_compute(d_w, phi_w, &l_t)
}
#[cfg(test)]
mod tests {

    use crate::polynom::horner_scheme;

    use super::*;
    #[test]
    fn nuls_and_size_test() {
        let n = 4;
        let mut rng = rand::rng();
        let mut w: Vec<Scalar> = Vec::with_capacity(n);
        for _ in 0..n {
            w.push(Scalar::random(&mut rng));
        }
        let n_t = n_t_compute(&w);
        assert_eq!(n_t.len(), n);
        for t in 0..n {
            assert_eq!(n_t[t][n - 1], Scalar::ONE);
            assert_eq!(n_t[t].len(), n);
            for s in 0..n {
                if s != t {
                    assert_eq!(horner_scheme(&n_t[t], &w[s]), Scalar::ZERO);
                } else {
                    let mut temp_handle_comput = Scalar::ONE;
                    for k in 0..n {
                        if t != k {
                            temp_handle_comput *= w[t] - w[k];
                        }
                    }
                    assert_eq!(horner_scheme(&n_t[t], &w[s]), temp_handle_comput);
                }
            }
        }
    }
    #[test]
    fn l_t_compute_test() {
        let mut rng = rand::rng();
        for n in 1..5 {
            let mut w: Vec<Scalar> = Vec::with_capacity(n);
            for _i in 0..n {
                w.push(Scalar::random(&mut rng));
            }
            let l_t = l_t_compute(&w);
            assert_eq!(l_t.len(), n);
            for t in 0..n {
                assert_eq!(l_t[t].len(), n);
                for s in 0..n {
                    if t != s {
                        assert_eq!(horner_scheme(&l_t[t], &w[s]), Scalar::ZERO)
                    } else {
                        assert_eq!(horner_scheme(&l_t[t], &w[s]), Scalar::ONE)
                    }
                }
            }
        }
    }
    #[test]
    fn c_k_compute_test() {
        let mut rng = rand::rng();
        for n in 1..5 {
            let mut w: Vec<Scalar> = Vec::with_capacity(n);
            let mut rand_coefs_d: Vec<Scalar> = Vec::with_capacity(n);
            let mut rand_coefs_phi: Vec<Scalar> = Vec::with_capacity(n);
            for _ in 0..n {
                w.push(Scalar::random(&mut rng));
                rand_coefs_d.push(Scalar::random(&mut rng));
                rand_coefs_phi.push(Scalar::random(&mut rng));
            }
            let mut d_w: Vec<Scalar> = Vec::with_capacity(n);
            let mut phi_w: Vec<Scalar> = Vec::with_capacity(n);

            for t in 0..n {
                d_w.push(horner_scheme(&rand_coefs_d, &w[t]));
                phi_w.push(horner_scheme(&rand_coefs_phi, &w[t]));
            }
            let l_t = l_t_compute(&w);
            let (c_k_d, c_k_phi) = c_k_compute(&d_w, &phi_w, &l_t);
            for i in 0..n {
                assert_eq!(c_k_d[i], rand_coefs_d[i]);
                assert_eq!(c_k_phi[i], rand_coefs_phi[i]);
            }
        }
    }
}
