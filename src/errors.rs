use thiserror::Error;
#[derive(Error, Debug, PartialEq)]
// Enum, that contains all custom errors in project
pub enum Error {
    #[error("Commitment doesn't fit to s/t!")]
    InvalidCommitment,

    #[error(
        "Error with vector's size. Commitment ring size must be power of 2, instead of {real_size}"
    )]
    InvalidCommitRingSize { real_size: usize },

    #[error("Error with vector's size. Expected {0}")]
    InvalidCommitmentVecSize(usize),

    #[error("Error with vector's size. Expected {0}")]
    InvalidResponseVecSize(usize),

    #[error("Error with c_l[i] * x + c_a_[i] != Com(f_i, z_a[i]) on iteration {0}")]
    BitCommitmentCheckError(usize),

    #[error("Error with c_l_i * (x - f_i) + c_b_i != Com(0, z_b_i) on iteration {0}")]
    BitCommitmentOpenError(usize),

    #[error("Error with final check")]
    FinalCheckError,
}
