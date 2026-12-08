## Verification, exponentiation inversion (the default build)

Megacycles, median of three passes.

| | I | III | V |
|---|---:|---:|---:|
| SQIsign C reference with assembly | 11.00 | 28.92 | 74.97 |
| dimension 2, Rust | 11.12 | 29.78 | 79.74 |
| dimension 4, main before the two commits | 29.00 | 73.68 | 179.94 |
| dimension 4, as published | 28.79 | 72.96 | 178.45 |
| dimension 4, light | 26.11 | 66.33 | 161.76 |
| dimension 4, light, no primality test | 25.17 | 64.03 | 157.96 |
| as published against main, percent | -0.71 | -0.98 | -0.83 |
| saving of light, percent of as published | 9.3 | 9.1 | 9.3 |
| saving of light, no primality test, percent of as published | 12.6 | 12.2 | 11.5 |
| as published over dimension 2 | 2.59 | 2.45 | 2.24 |
| light over dimension 2 | 2.35 | 2.23 | 2.03 |
| light, no primality test over dimension 2 | 2.26 | 2.15 | 1.98 |
| as published over C | 2.62 | 2.52 | 2.38 |
| light over C | 2.37 | 2.29 | 2.16 |
| light, no primality test over C | 2.29 | 2.21 | 2.11 |

Per pass:

| row | I | III | V |
|---|---|---|---|
| C reference | 11.00, 11.12, 10.95 | 28.95, 28.90, 28.92 | 74.97, 74.53, 75.14 |
| dimension 2 | 11.17, 11.11, 11.12 | 29.79, 29.78, 29.78 | 79.83, 79.73, 79.74 |
| main | 29.01, 29.00, 28.99 | 73.68, 73.68, 73.64 | 180.28, 179.94, 179.81 |
| as published | 28.80, 28.77, 28.79 | 73.12, 72.96, 72.93 | 178.45, 178.70, 178.27 |
| light | 26.13, 26.10, 26.11 | 66.52, 66.33, 66.29 | 161.76, 162.13, 161.67 |
| light, no primality test | 25.18, 25.17, 25.17 | 64.03, 64.16, 63.87 | 157.95, 158.30, 157.96 |

The uncompressed entry with the same options, megacycles:

| | I | III | V |
|---|---:|---:|---:|
| uncompressed, parsed, as published | 26.20 | 66.45 | 162.06 |
| uncompressed, parsed, light | 25.01 | 63.36 | 154.45 |
| uncompressed, parsed, light, no primality test | 24.08 | 60.93 | 150.76 |
| uncompressed, from bytes, as published | 26.29 | 66.76 | 162.76 |
| uncompressed, from bytes, light | 25.10 | 63.64 | 155.09 |
| uncompressed, from bytes, light, no primality test | 24.16 | 61.23 | 151.22 |

## Stage profile, megacycles

Two kernel points, the check at the gluing, one half-chain, from bytes. p = as published, l = light, n = light with no primality test.

| stage | I p | I l | I n | III p | III l | III n | V p | V l | V n |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| parsing of the signature and the key | 0.002 | 0.002 | 0.002 | 0.003 | 0.003 | 0.003 | 0.008 | 0.008 | 0.008 |
| challenge: the hash, the basis of $E_{pk}$, the kernel, the challenge isogeny | 2.151 | 1.973 | 1.974 | 5.692 | 5.266 | 5.262 | 14.399 | 13.330 | 13.337 |
| basis of $E_{com}$ and its doublings | 0.968 | 0.969 | 0.969 | 2.517 | 2.519 | 2.518 | 5.965 | 5.970 | 5.966 |
| basis of $E_{chl}$ and hint validation | 2.173 | 0.870 | 0.872 | 5.520 | 2.327 | 2.325 | 13.573 | 5.556 | 5.550 |
| $R_1$, $R_2$: rebuilt (compact), or received and checked (A.1) | 1.434 | 1.433 | 1.437 | 3.642 | 3.645 | 3.639 | 8.914 | 8.907 | 8.900 |
| test on $q$ | 0.939 | 0.940 | 0.000 | 2.388 | 2.386 | 0.000 | 3.744 | 3.742 | 0.000 |
| two squares | 0.042 | 0.042 | 0.045 | 0.087 | 0.087 | 0.091 | 0.124 | 0.124 | 0.132 |
| kernel setup | 2.289 | 1.762 | 1.766 | 5.821 | 4.466 | 4.460 | 13.756 | 10.441 | 10.432 |
| dimension-4 chain (dimension-2 steps, gluing, plain steps) | 15.290 | 15.268 | 15.287 | 38.730 | 38.759 | 38.710 | 97.094 | 97.018 | 96.650 |
| final checks (middle codomain, image) | 3.406 | 2.765 | 2.769 | 8.457 | 6.763 | 6.758 | 20.811 | 16.588 | 16.597 |
| not attributed | 0.094 | 0.092 | 0.093 | 0.195 | 0.197 | 0.194 | 0.425 | 0.415 | 0.411 |
| total (decode, hash and verify, with the profile's own clock reads) | 28.825 | 26.137 | 25.225 | 73.103 | 66.462 | 63.958 | 178.769 | 162.116 | 158.117 |

## Each change on its own, megacycles saved

The difference of the stage's median between the two verifiers named.

| change | between | I | III | V |
|---|---|---:|---:|---:|
| challenge recovery from the ladder's final state | published to light | 1.477 | 3.624 | 9.039 |
| kernel generators from two columns | published to light | 0.521 | 1.365 | 3.327 |
| orbit products in the dual steps of the image check | published to light | 0.214 | 0.596 | 1.597 |
| x-only ladders for [a_1]P and [a_2]P | published to light | 0.429 | 1.100 | 2.588 |
| the primality test on 2^e - q left out | light to noprime | 0.940 | 2.386 | 3.742 |
| the whole profiled call | published to light | 2.689 | 6.641 | 16.652 |
| the whole profiled call | published to noprime | 3.600 | 9.145 | 20.652 |

## Verification, the bench built with divstep-inv (a separate session; not to be mixed with the table above)

Megacycles, median of three passes.

| | I | III | V |
|---|---:|---:|---:|
| SQIsign C reference with assembly | 10.95 | 28.89 | 74.66 |
| dimension 2, Rust | 11.13 | 29.62 | 79.33 |
| dimension 4, as published | 28.56 | 71.48 | 174.45 |
| dimension 4, light | 25.92 | 64.70 | 157.77 |
| dimension 4, light, no primality test | 24.96 | 62.46 | 154.24 |
| saving of light, percent of as published | 9.2 | 9.5 | 9.6 |
| saving of light, no primality test, percent of as published | 12.6 | 12.6 | 11.6 |
| as published over dimension 2 | 2.57 | 2.41 | 2.20 |
| light over dimension 2 | 2.33 | 2.18 | 1.99 |
| light, no primality test over dimension 2 | 2.24 | 2.11 | 1.94 |
| as published over C | 2.61 | 2.47 | 2.34 |
| light over C | 2.37 | 2.24 | 2.11 |
| light, no primality test over C | 2.28 | 2.16 | 2.07 |

Per pass:

| row | I | III | V |
|---|---|---|---|
| C reference | 10.94, 11.06, 10.95 | 28.87, 28.91, 28.89 | 74.73, 74.66, 74.55 |
| dimension 2 | 11.11, 11.13, 11.14 | 29.62, 29.67, 29.59 | 79.33, 79.28, 79.33 |
| as published | 28.56, 28.59, 28.50 | 71.46, 71.60, 71.48 | 174.45, 174.72, 174.22 |
| light | 25.92, 25.93, 25.90 | 64.67, 64.95, 64.70 | 158.02, 157.77, 157.51 |
| light, no primality test | 24.96, 24.96, 24.96 | 62.35, 62.46, 63.05 | 154.26, 154.24, 153.84 |

The uncompressed entry with the same options, megacycles:

| | I | III | V |
|---|---:|---:|---:|
| uncompressed, parsed, as published | 25.99 | 65.06 | 158.51 |
| uncompressed, parsed, light | 24.85 | 61.98 | 150.69 |
| uncompressed, parsed, light, no primality test | 23.88 | 59.59 | 147.26 |
| uncompressed, from bytes, as published | 26.08 | 65.28 | 159.22 |
| uncompressed, from bytes, light | 24.90 | 62.53 | 151.17 |
| uncompressed, from bytes, light, no primality test | 23.98 | 59.79 | 147.92 |
