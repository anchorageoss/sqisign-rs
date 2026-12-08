## Sizes, bytes, levels I / III / V

| format | signature | public key |
|---|---|---|
| SQIsign round 3, specification | 200 / 306 / 406 | 83 / 129 / 169 |
| (E_com, q, R1, R2) of 2026/2983, bit-packed as assumed here | 267 / 412 / 545 | not stated |
| the same with every field in whole bytes | 269 / 418 / 548 | not stated |
| compact (this work) | 139 / 212 / 278 | 84 / 130 / 170 |

The compact signature field by field, bits:

| field | I | III | V |
|---|---|---|---|
| A_com | 652 | 1010 | 1338 |
| (q - 3)/4 | 172 | 262 | 344 |
| a | 89 | 134 | 175 |
| b | 89 | 134 | 175 |
| c_or_d | 89 | 134 | 175 |
| hints of E_com | 16 | 16 | 16 |
| padding | 5 | 6 | 1 |
| total bits | 1107 | 1690 | 2223 |
| total bytes | 139 | 212 | 278 |

The uncompressed layout field by field, bits:

| field | I | III | V |
|---|---|---|---|
| A_com | 652 | 1010 | 1338 |
| (q - 3)/4 | 172 | 262 | 344 |
| x(R1) | 652 | 1010 | 1338 |
| x(R2) | 652 | 1010 | 1338 |
| signs of y(R1) and y(R2) | 2 | 2 | 2 |
| padding | 6 | 2 | 0 |
| total bits | 2130 | 3294 | 4360 |
| total bytes | 267 | 412 | 545 |

## Verification with and without decompression, megacycles

Two kernel points with the check at the gluing, one half-chain; the same signatures and messages in every dimension-4 row; one session, three passes, the median of the three.

| verifier | I | III | V | over dim 2 (I / III / V) | over C (I / III / V) |
|---|---|---|---|---|---|
| compact, from bytes (rebuilds R1, R2, checks the hints) | 29.06 | 73.48 | 180.01 | 2.61 / 2.47 / 2.26 | 2.65 / 2.53 / 2.41 |
| uncompressed, R1 and R2 given as points, checks of 2026/2983 A.1 | 26.50 | 67.08 | 163.25 | 2.38 / 2.25 / 2.05 | 2.42 / 2.31 / 2.19 |
| uncompressed, from bytes (each point as x and a sign) | 26.60 | 67.24 | 163.82 | 2.39 / 2.26 / 2.06 | 2.43 / 2.32 / 2.19 |
| dimension 2, Rust, same crate | 11.13 | 29.80 | 79.70 | 1.00 / 1.00 / 1.00 | 1.02 / 1.03 / 1.07 |
| C reference, assembly build | 10.95 | 29.02 | 74.64 | 0.98 / 0.97 / 0.94 | 1.00 / 1.00 / 1.00 |

Decompression (compact minus uncompressed with points given): 2.56 Mc (8.8 %) / 6.40 Mc (8.7 %) / 16.76 Mc (9.3 %). Against the uncompressed verifier from bytes: 2.46 Mc (8.5 %) / 6.24 Mc (8.5 %) / 16.19 Mc (9.0 %).

2026/2983, Table 2, as ratios only, on their machine and for their uncompressed format: verification 2.63 / 2.48 / 2.37 times SQIsign v3.0 on Broadwell, 2.79 / 2.58 / 2.47 on plain C.

## Stage profile, megacycles (medians; the stages of one run add up to its total)

Level I:

| stage | compact | uncompressed, points | uncompressed, bytes |
|---|---|---|---|
| parsing of the signature and the key | 0.002 | 0.001 | 0.012 |
| challenge: the hash, the basis of E_pk, the kernel, the challenge isogeny | 2.155 | 1.860 | 1.859 |
| basis of E_com and its doublings | 0.966 | 0.966 | 0.969 |
| basis of E_chl and hint validation | 2.171 | 0.249 | 0.252 |
| R_1, R_2: rebuilt (compact), or received and checked (A.1) | 1.439 | 1.076 | 1.150 |
| test on q | 0.939 | 0.938 | 0.935 |
| two squares | 0.042 | 0.042 | 0.042 |
| kernel setup | 2.482 | 2.470 | 2.471 |
| dimension-4 chain (dimension-2 steps, gluing, plain steps) | 15.344 | 15.349 | 15.349 |
| final checks (middle codomain, image) | 3.419 | 3.423 | 3.427 |
| not attributed | 0.093 | 0.093 | 0.093 |
| total of the profiled run | 29.089 | 26.488 | 26.591 |

Level III:

| stage | compact | uncompressed, points | uncompressed, bytes |
|---|---|---|---|
| parsing of the signature and the key | 0.003 | 0.001 | 0.018 |
| challenge: the hash, the basis of E_pk, the kernel, the challenge isogeny | 5.688 | 4.963 | 4.962 |
| basis of E_com and its doublings | 2.526 | 2.522 | 2.513 |
| basis of E_chl and hint validation | 5.522 | 0.733 | 0.731 |
| R_1, R_2: rebuilt (compact), or received and checked (A.1) | 3.633 | 2.699 | 2.932 |
| test on q | 2.384 | 2.405 | 2.404 |
| two squares | 0.087 | 0.086 | 0.086 |
| kernel setup | 6.472 | 6.399 | 6.402 |
| dimension-4 chain (dimension-2 steps, gluing, plain steps) | 38.521 | 38.500 | 38.506 |
| final checks (middle codomain, image) | 8.439 | 8.444 | 8.444 |
| not attributed | 0.194 | 0.190 | 0.191 |
| total of the profiled run | 73.500 | 67.044 | 67.304 |

Level V:

| stage | compact | uncompressed, points | uncompressed, bytes |
|---|---|---|---|
| parsing of the signature and the key | 0.005 | 0.002 | 0.026 |
| challenge: the hash, the basis of E_pk, the kernel, the challenge isogeny | 14.395 | 12.503 | 12.513 |
| basis of E_com and its doublings | 5.970 | 5.979 | 5.978 |
| basis of E_chl and hint validation | 13.548 | 1.611 | 1.612 |
| R_1, R_2: rebuilt (compact), or received and checked (A.1) | 8.879 | 6.531 | 7.057 |
| test on q | 3.725 | 3.728 | 3.733 |
| two squares | 0.124 | 0.124 | 0.124 |
| kernel setup | 15.113 | 15.089 | 15.068 |
| dimension-4 chain (dimension-2 steps, gluing, plain steps) | 96.576 | 96.959 | 96.924 |
| final checks (middle codomain, image) | 20.693 | 20.769 | 20.761 |
| not attributed | 0.391 | 0.389 | 0.400 |
| total of the profiled run | 179.468 | 163.591 | 164.280 |


## Signing side: what compression costs the signer, megacycles

From the signing profile of the fast signer (sessions/2026-12-07-fast-sign/profile-after): the hinted basis of the commitment curve with the change of basis by Tate pairings, and the action matrix of the response with the scalars and the encoding.

| level | signatures | sign, median of the profiled run | hinted basis and change of basis | matrix, scalars, encoding | both | share |
|---|---|---|---|---|---|---|
| I | 100 | 46.59 | 6.25 | 0.24 | 6.50 | 13.9 % |
| III | 52 | 142.63 | 16.62 | 0.57 | 17.18 | 12.0 % |
| V | 52 | 283.93 | 42.98 | 0.38 | 43.37 | 15.3 % |

