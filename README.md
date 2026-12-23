# PrimeWraith bounded enumeration evaluation

Original archived v27b C++ source with a documented command-line safety guard.
**Source available for local noncommercial evaluation, not OSI open source.**

    g++ -std=c++17 -O2 primewraith.cpp -o primewraith
    python3 test_primewraith.py

The tests compile their own binary in a temporary directory. Python and g++ are
required; no network or additional libraries. Tested on x86-64 Linux with GNU
g++; the GNU headers are not a cross-platform portability claim. Default build is
single-thread.

## Scope
Enumerates ordinary primes from 2 through N using a residue sieve. Count/iterate
modes report count and sum. Emit mode outputs ordered text; binary mode writes
native-endian uint64 values (little-endian on the tested x86-64 host).
Emit/binary diagnostic checksums in this historical implementation include only
the initial base primes; do not treat that diagnostic as the full emitted sum.

Release limits: N <= 100,000,000, segment size 6..1,048,576, groups only 0 or 16.
Intermediate presieve group counts were excluded because the original skip-bound
logic can omit required sieving primes; a regression test checks rejection.
Segments shorter than six quotient slots were also excluded: the historical
small-prime restoration assumes all presieve primes fit in the first segment.
The numerical sieve itself is unchanged, and no performance superiority is claimed.
Large outputs can consume substantial memory; use small evaluation inputs.

No cryptographic attack, factoring, key recovery, SOTA, universal 64-bit
correctness, or multi-thread correctness claim is made. See VERIFICATION.md,
PROVENANCE.json and RELEASE-PATCH.diff. Earlier showcase timing statements are
historical and not reproduced here.
