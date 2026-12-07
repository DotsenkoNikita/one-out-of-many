# One-out-of-many implementation
This repository contains an educational implementation of the [one-out-of-many Proofs](https://eprint.iacr.org/2014/764.pdf) (Groth–Kohlweiss). 
This protocol proves that one of the commitments in the commitment ring opens to zero.
## General information
All computation implemented on curve25519, with using RistrettoPoint group from curve25519_dalek lib.

General goal: comparison between general way of proving, and specific situation, when prover knows openings of all commitments in the commitment ring. 

Further, we call the general way as "generic" and the specific as "known". 

"Generic" prover computes the first message, especially c_d values, as multi-exponential, for all N points of ring.

"Known" prover mostly works with scalars, instead of multi-exponential. It uses Lagrange interpolation to computes coefficients of the polynomials d(x) and φ(x)», and then computes c_d_k as Com_ck(d_k, phi_k+ρ_k). 

This implementation uses Fiat-Shamir transformation, so the protocol is non-interactive.
## The project structure
Project contains 11 main files:
* **` ck.rs `** - Defines the public struct used commitment key, that uses in Pedersen commitment and Fiat-Shamir.
* **` errors.rs `** - Contains the enum contains all custom errors in the project.
* **` fiat_shamir.rs `** - Implements a functions that are necessary for Fiat-Shamir transformation.
* **` interpolation.rs `** - Implements a functions that used by the "known" prover to compute d_i(x) coefficients.
* **` lib.rs `** - Declares all project modules.
* **` message_structs.rs `** - Defines 2 public structs that contains all variables prover needs to send.
* **` pedersen_commit.rs `** - Defines a public structure and methods necessary to work with Pedersen commitments.
* **` polynom.rs `** - Implements a functions for all polynomial computations.
* **` prover.rs `** - Defines a struct and methods required for working with all types of provers.  
* **` simulation.rs `** - Implements a functions necessary mostly for tests and benchmarks (e.g. prover setup).
* **` verifier.rs `** - Implements a functions used for verifying proofs.
## Launching the project
The project doesn't have any console commands. To run the tests, execute `cargo test`, for starting the benchmarks execute `cargo bench`, in the project directory.
## Benchmark results
Benchmarks was performed with curve25519-dalek 5.0 version, realese-mode, Flat mode, Rust version 1.96.0. 
Processor: AMD Ryzen 3 5300U(4 cores / 8 threads, 2.6 GHz base/3.8 GHz boost) 
Comparison of mean execution time for computing c_d:

| n | N = 2ⁿ | generic, ms | known, ms | generic / known |
|--:|-------:|------------:|----------:|----------------:|
| 1 |      2 |       0.106 |    0.0884 |            1.20 |
| 2 |      4 |       0.253 |     0.205 |            1.23 |
| 3 |      8 |       0.502 |     0.355 |            1.42 |
| 4 |     16 |        1.00 |     0.547 |            1.84 |
| 5 |     32 |        2.10 |     0.801 |            2.62 |
| 6 |     64 |        4.56 |      1.16 |            3.93 |
| 7 |    128 |        10.3 |      1.71 |            6.01 |
| 8 |    256 |        23.2 |      2.68 |            8.64 |
| 9 |    512 |        51.9 |      4.50 |            11.5 |

Comparison of mean time for prover setup (including c_l, c_a, c_b computations):

| n | N = 2ⁿ | generic, ms | known, ms | generic / known |
|--:|-------:|------------:|----------:|----------------:|
| 1 |      2 |       0.304 |     0.287 |            1.06 |
| 2 |      4 |       0.649 |     0.603 |            1.08 |
| 3 |      8 |        1.10 |     0.952 |            1.15 |
| 4 |     16 |        1.80 |      1.34 |            1.34 |
| 5 |     32 |        3.04 |      1.80 |            1.69 |
| 6 |     64 |        5.69 |      2.29 |            2.48 |
| 7 |    128 |        11.5 |      3.05 |            3.78 |
| 8 |    256 |        24.7 |      4.20 |            5.89 |
| 9 |    512 |        53.7 |      6.22 |            8.64 |

As a result, we can see that c_d computation is the most significant part of "prover setup".The known prover's method for computing c_d is up to 11 times faster, at n = 9. This is related to known optimization that provides possibility to avoid the most expensive, multi-exponentials computations.
## Warnings
This project was written only for educational purposes. Don't use it in any real projects.
In the commitment key module second group generator h generated as a random value. In a real project the second generator should be generated using hash-to-curve method. 
"Generic" prover work with constant-time multi-exponential, so time of the computations may be a bit longer. In this way, "win" of the known prover may be more, than with vartime-version.
