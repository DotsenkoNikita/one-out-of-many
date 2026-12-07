use curve25519_dalek::Scalar;

// Function in that file provides all computation, related to polynoms.
// Polynoms storaging as vector of coefficients, from lower to higher power
pub fn polynom_multiply_to_binomal(
    poly: &[Scalar],
    coef_x: &Scalar,
    coef_const: &Scalar,
) -> Vec<Scalar> {
    let size = poly.len();
    let mut vec_new: Vec<Scalar> = Vec::with_capacity(size + 1);
    vec_new.push(poly[0] * coef_const);
    for i in 1..size {
        vec_new.push(poly[i] * coef_const + poly[i - 1] * coef_x);
    }
    vec_new.push(poly[size - 1] * coef_x);
    vec_new
}
// Function multiplying polynom to coef_x*x + coef_constant
// Expecting size = poly.len() + 1
pub fn polynom_multiply_to_scalar(poly: &[Scalar], scalar: &Scalar) -> Vec<Scalar> {
    let mut temp_result: Vec<Scalar> = Vec::with_capacity(poly.len());
    for poly_i in poly.iter() {
        temp_result.push(poly_i * scalar);
    }
    temp_result
}
// Coefficients of p_i(x) = ∏_j=0 f_j,i_j(x), where
//   f_j,1(x) = l_j * x + a_j,
//   f_j,0(x) = (1 - l_j) * x - a_j.
pub fn build_p_i(index: usize, n: usize, l_j: &[Scalar], a_j: &[Scalar]) -> Vec<Scalar> {
    let mut p_i: Vec<Scalar> = vec![Scalar::ONE];
    for j in 0..n {
        if ((index >> j) & 1) == 1 {
            p_i = polynom_multiply_to_binomal(&p_i, &l_j[j], &a_j[j]);
        } else {
            p_i = polynom_multiply_to_binomal(&p_i, &(Scalar::ONE - l_j[j]), &-a_j[j]);
        }
    }
    p_i
}
// Function return vector of p_i polynoms.
// Necessary for c_d_computation for generic prover
pub fn build_table_p_i(l_j: &[Scalar], a_j: &[Scalar]) -> Vec<Vec<Scalar>> {
    let n = l_j.len();
    let mut table_p_i: Vec<Vec<Scalar>> = Vec::with_capacity(1 << n);
    for i in 0..(1 << n) {
        table_p_i.push(build_p_i(i, n, l_j, a_j));
    }
    table_p_i
}
// Function returns  p_i(w) values
// Each level from n-1 down to 0 doubles the list.
// Every value v gives:
//   (bit j = 0) => v
//   (bit j = 1) => v * f_j,1(w) OR f_j,0(w)
pub fn build_p_i_as_tree(l_bits: &[Scalar], a_j: &[Scalar], w_i: &Scalar) -> Vec<Scalar> {
    let mut root_sum = Scalar::ONE;
    let n = l_bits.len();
    let mut vec_p_i = Vec::with_capacity(2usize.pow(n as u32));

    for j in 0..n {
        root_sum *= (Scalar::ONE - l_bits[j]) * w_i - a_j[j];
    }
    vec_p_i.push(root_sum);
    for i in (0..n).rev() {
        let mut temp_p_i = vec![];
        let invert_ratio = ((Scalar::ONE - l_bits[i]) * w_i - a_j[i]).invert();
        for p_j in vec_p_i.iter() {
            temp_p_i.push(*p_j);
            temp_p_i.push(p_j * ((l_bits[i] * w_i + a_j[i]) * invert_ratio));
        }
        vec_p_i = temp_p_i;
    }
    vec_p_i
}
// Evaluates the polynomial at x. Coefficients lowest degree first
pub fn horner_scheme(polynom: &[Scalar], x: &Scalar) -> Scalar {
    let size: usize = polynom.len();
    let mut res = Scalar::ZERO;
    for i in (0..size).rev() {
        res = res * x + polynom[i];
    }
    res
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::simulation;
    use rand;
    #[test]
    fn tree_building_sum() {
        let n = 3;
        let mut rng = rand::rng();
        let l_j = vec![Scalar::ZERO, Scalar::ONE, Scalar::ONE];
        let mut a_j: Vec<Scalar> = vec![];
        let w: Scalar = Scalar::random(&mut rng);
        for _ in 0..n {
            a_j.push(Scalar::random(&mut rng));
        }

        let res = build_p_i_as_tree(&l_j, &a_j, &w);
        let mut sum = Scalar::ZERO;
        let mut exp = Scalar::ONE;
        for _ in 0..n {
            exp *= w;
        }
        for i in 0..res.len() {
            sum += res[i];
        }
        assert_eq!(sum, exp);
    }
    #[test]
    fn tree_and_table_comparison() {
        let n = 3;
        let mut rng = rand::rng();
        let w: Scalar = Scalar::random(&mut rng);
        let a_j = vec![
            Scalar::random(&mut rng),
            Scalar::random(&mut rng),
            Scalar::random(&mut rng),
        ];
        for l in 0..8 {
            let mut l_bit: Vec<Scalar> = vec![];
            for i in 0..n {
                l_bit.push(Scalar::from(((l >> i) & 1) as u8));
            }
            let tree = build_p_i_as_tree(&l_bit, &a_j, &w);
            for i in 0..tree.len() {
                let table = build_p_i(i, n, &l_bit, &a_j);
                let table_in_point = horner_scheme(&table, &w);
                assert_eq!(tree[i], table_in_point);
            }
        }
    }
    #[test]
    fn polynom_multiply_to_binomal_basic_test() {
        let vec: Vec<Scalar> = vec![Scalar::from(2u8), Scalar::from(3u8)];
        let coef_x = Scalar::from(4u8);
        let coef_const = Scalar::from(3u8);
        let result = polynom_multiply_to_binomal(&vec, &coef_x, &coef_const);
        let exemp_vec: Vec<Scalar> =
            vec![Scalar::from(6u8), Scalar::from(17u8), Scalar::from(12u8)];
        assert_eq!(result, exemp_vec);
    }
    #[test]
    fn polynom_multiply_to_binomal_random_test() {
        let mut rng = rand::rng();
        let poly: Vec<Scalar> = simulation::random_fill_scalars(4, &mut rng);
        let coef_x = Scalar::random(&mut rng);
        let coef_const = Scalar::random(&mut rng);
        let rand_x = Scalar::random(&mut rng);
        let result = polynom_multiply_to_binomal(&poly, &coef_x, &coef_const);

        let a = horner_scheme(&poly, &rand_x);
        let b = coef_const + coef_x * rand_x;
        let c = horner_scheme(&result, &rand_x);
        assert_eq!(c, a * b);
    }

    #[test]
    fn build_p_i_basic_test() {
        let const_vec: Vec<Vec<Scalar>> = vec![
            vec![Scalar::from(15u8), -Scalar::from(5u8), Scalar::ZERO],
            vec![-Scalar::from(15u8), Scalar::ZERO, Scalar::ZERO],
            vec![-Scalar::from(15u8), Scalar::from(2u8), Scalar::ONE],
            vec![Scalar::from(15u8), Scalar::from(3u8), Scalar::ZERO],
        ];

        let l_j = vec![Scalar::ZERO, Scalar::ONE];
        let a_j = vec![Scalar::from(3u8), Scalar::from(5u8)];
        for i in 0..4 {
            let res = build_p_i(i, 2, &l_j, &a_j);
            assert_eq!(res, const_vec[i]);
        }
    }
    #[test]
    fn build_all_p_i_sum_test() {
        let mut rng = rand::rng();
        let l_j = vec![Scalar::ZERO, Scalar::ONE, Scalar::ZERO];
        let rand_a_j = vec![
            Scalar::random(&mut rng),
            Scalar::random(&mut rng),
            Scalar::random(&mut rng),
        ];
        let table = build_table_p_i(&l_j, &rand_a_j);
        let mut result_vec: Vec<Scalar> = vec![];

        for k in 0..l_j.len() + 1 {
            let mut temp_sum = Scalar::ZERO;
            for i in 0..table.len() {
                temp_sum = temp_sum + table[i][k];
            }
            result_vec.push(temp_sum);
        }

        assert_eq!(
            result_vec,
            vec![Scalar::ZERO, Scalar::ZERO, Scalar::ZERO, Scalar::ONE]
        );
    }

    #[test]
    fn table_last_column_test() {
        let n = 8;
        let mut rng = rand::rng();
        let a_vec: Vec<Scalar> = simulation::random_fill_scalars(3, &mut rng);
        let mut l_vec: Vec<Vec<Scalar>> = vec![];
        for i in 0..n {
            let mut temp_vec: Vec<Scalar> = vec![];
            for j in 0..3 {
                temp_vec.push(Scalar::from(((i >> j) & 1) as u8));
            }
            l_vec.push(temp_vec);
        }
        for i in 0..n {
            let table = build_table_p_i(&l_vec[i], &a_vec);
            for j in 0..n {
                if j == i {
                    assert_eq!(table[j][3], Scalar::ONE);
                } else {
                    assert_eq!(table[j][3], Scalar::ZERO);
                }
            }
        }
    }
}
