# One-out-of-many implementation
This repository contains an educational implementation of the one-out-of-many protocol (https://eprint.iacr.org/2014/764.pdf). This protocol proves that one of the commitments in the commitment ring opens to zero.
## General information
All computation implemented on curve25519, with using RistrettoPoint group from curve25519_dalek lib.
General goal: comparison between general way of proving, and specific situation, when prover knows openings of all commitments in the commitment ring. 
Further, we call the general way as "generic" and the specific as "known". 
"Generic" prover computes the first message, especially c_d values, as multi-exponential, for all N points of ring.
"Known" prover mostly works with scalars, instead of multiexponential. It uses Lagrange interpolation to computes coefficients of the polynomials d(x) and φ(x)», and then computes c_d_k as Com_ck(d_k, phi_k+ρ_k). 
This implementation uses Fiat-Shamir transformation, so the protocol is non-interactive.
## The project structure
Project contains 11 main files:
* **` ck.rs `** - Defines the public struct used commitment key, that uses in Pedersen commitment and Fiat-Shamir.
* **` errors.rs `** - Contains the enum contains all custom errors in the project.
* **` fiar_shamir.rs `** - Implements a functions that are necessary for Fiat-Shamir transformation.
* **` interpolation.rs `** - Implements a functions that used by the "known" prover to compute d_i(x) coefficients.
* **` lib.rs `** - Declares all project modules.
* **` message_struct.rs `** - Defines 2 public structs that contains all variables prover needs to send.
* **` pedersen_commit.rs `** - Defines a public structure and methods necessary to work with Pedersen commitments.
* **` polynom.rs `** - Implements a functions for all polynomial computations.
* **` prover.rs `** - Defines a struct and methods required for working with all types of provers.  
* **` simulation.rs `** - Implements a functions necessary mostly for tests and benchmarks (e.g. prover setup).
* **` verifier.rs `** - Implements a functions used for verifying proofs.
## Launching the project
The project doesn't have any console commands. To run the tests, execute 'cargo test', for starting the benchmarks execute 'cargo bench', in the project directory.

## Warnings
This project was written only for educational purposes. Don't use it in any real projects.
In the commitment key module second group generator h generated as a random value. In a real project the second generator should be generated using hash-to-curve method.
