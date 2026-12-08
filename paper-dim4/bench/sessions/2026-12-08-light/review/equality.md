Records: 120 files.

| Level | honest signatures | published | light | light-noprime |
|---|---:|---:|---:|---:|
| I | 1000 | 1000 | 1000 | 1000 |
| III | 200 | 200 | 200 | 200 |
| V | 200 | 200 | 200 | 200 |

| Level | signatures | tampered inputs | undecodable | runs | every bit of the signature | differ | accepted | site visits | all-zero vector |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| I | 20 | 79472 | 254 | 237654 | 22240 | 0 | 47 / 47 / 47 | 41085408 | 0 |
| III | 20 | 119944 | 508 | 358308 | 33920 | 0 | 47 / 47 / 47 | 79830360 | 0 |
| V | 20 | 156598 | 231 | 469101 | 44480 | 0 | 44 / 44 / 44 | 128961222 | 0 |

Accepted inputs by class (each accepted by the three verifiers):

| Class | I | III | V |
|---|---:|---:|---:|
| sig-bit | 7 | 7 | 4 |
| top-bit | 9 | 10 | 8 |
| top-bit, with the third scalar | 11 | 10 | 12 |
| negation | 20 | 20 | 20 |

Verdicts of the tampered inputs (first verifier; the other two agree wherever the column `differ` is 0):

| Verdict | I | III | V |
|---|---:|---:|---:|
| ACCEPTED | 47 | 47 | 44 |
| ChallengeRecovery | 15020 | 22700 | 33900 |
| DegreeNotGood | 3464 | 5327 | 6967 |
| GluingBound | 240 | 240 | 240 |
| MalformedInput | 254 | 508 | 231 |
| MiddleCodomainMismatch | 8892 | 11541 | 13994 |
| NonCanonicalHint | 23577 | 36272 | 44313 |
| ResponseRecovery | 27978 | 43309 | 56909 |

Inputs by class:

| Class | I | III | V |
|---|---:|---:|---:|
| sig-bit | 22240 | 33920 | 44480 |
| pk-bit | 13440 | 20800 | 27200 |
| msg-bit | 660 | 660 | 660 |
| acom-bit+canonical-hints | 13006 | 20152 | 26709 |
| acom-bit, hint check off | 13006 | 20152 | 26709 |
| apk-bit+canonical-hints | 13000 | 20140 | 26720 |
| top-bit | 60 | 60 | 60 |
| top-bit, with the third scalar | 80 | 80 | 80 |
| negation of some scalars | 120 | 120 | 120 |
| negation | 20 | 20 | 20 |
| both-even | 360 | 360 | 360 |
| zero-and-one scalars | 280 | 280 | 280 |
| other degree | 580 | 580 | 580 |
| other degree, scalars (1, 0, 0) | 580 | 580 | 580 |
| other degree, random scalars | 580 | 580 | 580 |
| random scalars | 400 | 400 | 400 |
| crafted commitment curve | 800 | 800 | 800 |
| crafted key curve | 260 | 260 | 260 |

Inputs on which two verifiers differ: 0

Honest signatures rejected: 0

Accepted inputs outside the two malleabilities: 0

Sites hit (not all-zero vectors unless counted above): 0
