# Verification
2026-12-23: six unittest methods passed with GNU g++ 14.2.0, C++17 -O2,
single-thread x86-64 Linux, and Python 3.12.16. Count/sum, text and binary outputs
were compared with a small independent trial-division oracle, including selected
segment boundaries, seeded random N, small prime boundaries, and invalid inputs.
Largest emitted test input N=10,000. The advertised evaluation upper limit is a
resource/numeric guard, NOT an exhaustive validation through that limit.

The first release test found that segment size 1 with presieve groups16 loses
small primes outside the first segment (N=509 returned69 rather than97).
Code review also found incomplete group configurations skip required sieving
primes. The release rejects segment sizes below6 and group counts other than0/16.
The sieve body is unchanged. No speed or multi-thread claim was tested.
