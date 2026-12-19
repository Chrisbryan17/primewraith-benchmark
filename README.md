# PrimeWraith | exact prime-counting benchmarks

PrimeWraith is a research prototype for exact prime counts and related query workloads. I measured warmed query latency separately from startup and printing every result.

The project archive records a warmed exact count below **28 ms** for the number of primes at or below 100 billion. That is a historical measurement for one query and excludes setup. It is not a cold-start result, a claim about arbitrary inputs, or an enumeration throughput claim.

A fair comparison reports setup time, working memory, repeated warm-query latency, and output correctness separately. Enumeration needs a separate test with equal output encoding and sink.

This release is a case study, not a release of the query engine or original run artifacts.
