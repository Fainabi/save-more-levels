# Saving More Levels for CKKS Bootstrapping and Sparse Bootstrapping

This repository is based on [Pro7ech's Lattigo](https://github.com/Pro7ech/lattigo), which implements
- Compact Aggregated Key-switching (which saves two levels for CKKS Bootstrapping)
  + The aggregated hybrid key-switching is also implemented for the second linear transformation, which can be used when gap is nonzero (meaning that the prime p0 can be append to the last group of moduli chain)
- Lazy SubSum (which supports to apply the compact AKS to sprase bootstrapping)
- T-BSGS (which saves the third level in StC)

We set three flags to toggle the above four techniques, they are:
- `CompactAKS`: It represents the compact aggregated key-switching (compact AKS) technique which provides two levels
- `AggregatedSecondLevel`: it represents the aggregated hybrid key-switching technique which provides the second linear transformation
- `TBSGS`: it represents the T-BSGS technique which saves the third level in StC

By `CompactAKS`, the Lazy SubSum is automatically enabled. By `TBSGS`, the Lazy SubSum is automatically adaptive.
It should be noted that when the levels of `Q` is a multiple of levels of `P`, the `AggregatedSecondLevel` flag is automatically disabled, as in such case gap is zero, and we recommend not to use it (see Section 3.2.1).


# Benchmark

We provides two benchmarks: benchmark on boostrapping, and benchmark on bitonic sorting. Both are in the fire `he/hefloat/bootstrapping/bootstrapping_bench_test.go`. 

## Benchmark Bootstrapping

We give four scenarios in the benchmark function:
- 0: original bootstrapping
- 1: compact AKS + aggregated hybrid key-switching are enabled, (subsum is automatically enabled for sparse bootstrapping)
- 2: compact AKS + aggregated hybrid key-switching are enabled, plus T-BSGS is enabled
- 3: only T-BSGS is enabled, for the fewer key size and plaintext size

For benchmark on bootstrapping, type the following commands in the directory `he/hefloat/bootstrapping`:
```sh
$ go test -v -bench=BenchmarkComponents -run=^# -timeout=0
```
This would collect the time cost for running each components of bootstrapping (for 10 times). The key size, and plaintext size is also measured.
More specifically, `Galois Keys` represent the rotation keys for other level of rotations (i.e. not the first two levels of CtS). `Aggregated Keys` represent the aggregated hybrid keys for the second linear transformation. `GHS keys` solely represent the compact AKS keys for the first linear transformation in CtS. 

As for the plaintext size, we list the `vecSize` and `packedVecSize`. The `vecSize` is the original plaintext size of linear transformation. When the compact AKS is enabled, the first two plaintext of linear transformation should not be counted for the total plaintext size, as they are encoded into the keys. When `TBSGS` is enabled, the `packedVecSize` may have value, to indicate that T-BSGS is adopted. When `packedVecSize` is nonzero, it should be counted rather than `vecSize`. We print both value for contrast. 

For a better statistic and visualization, we provide a python script that accept the output of the benchmark as input, and generate the analysis result.
To store the output of benchmark, we suggest run
```sh
$ go test -v -bench=BenchmarkComponents -run=^# -timeout=0 > bench_scenario_0  # or bench_scenario_1, 2, 3 as you need
```
Then run the python script
```sh
$ python extract_bench_info.py bench_scenario_0 0 summary 
```
Here the first parameter is the benchmark file name, second is the scenario number, and the third parameter is the work mode. `summary` represent output to stdout for summary. `summary` can also be replaced with `csv` or `json` for structural output.

## Benchmark Bitonic Sorting

For benchmark on bitonic sorting, type the following commands in the directory `he/hefloat/bootstrapping`:
```sh
$ go test -v -bench=BenchmarkBitonicSorting -run=^# -timeout=0
```

We provide evaluations for slots number from 32 to 1024. The `original` flag toggles the scenario with different types of bootstrapping. When it is set true, the original bootstrapping is used. When it is set false, the compact AKS + aggregated hybrid key-switching are enabled. We do not append the saved levels to the residual levels, only to test what performance can be achieved by the compact AKS + aggregated hybrid key-switching, where the number of bootstrapping remains the same.
