# Performance considerations

Binding-site and contact searches use three-dimensional KD trees, avoiding a
full ribosome-by-ligand distance matrix. Atom positions use fixed-size vectors;
bulk numerical operations use contiguous `3 × N` matrices. Contact-persistence
analysis builds one tree per frame and can work on a sliced trajectory.

Shrake–Rupley SASA builds one KD tree for the selected structural context and
tests only spheres returned by a conservative neighbor query. Its cost still
scales with the number of target atoms and sphere points. Use the default 960
points for reported analyses, benchmark representative selections, and reduce
sampling only for explicitly labeled exploratory work.

The MDAnalysis reader accepts `start`, `stop`, `step`, and `selection` so users
can limit data before allocating a Julia array. `TrajectoryData` is in memory;
`foreach_trajectory_frame` instead keeps only the current selected frame in
Julia memory. For production ribosome trajectories, select only scientifically
needed atoms, process replicas independently, and test convergence before
increasing sampling density.

Nonperiodic contact persistence uses a KD tree per frame. Periodic contact
persistence currently checks selected atom pairs directly because the KD-tree
backend has no triclinic periodic metric. Keep periodic groups focused and
benchmark representative selections before scaling to whole ribosomes.

Run controlled benchmarks with:

```bash
julia --project=benchmarks -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=benchmarks benchmarks/benchmarks.jl
```

The bundled fixture has only 14 atoms. Its timings are regression smoke tests,
not evidence of performance on full ribosomes. Benchmark real workloads locally
and record hardware, Julia version, package manifest, atom/frame counts, and
selection definitions. Profile allocations before changing algorithms.

## Recorded smoke benchmark

The following minimum trial times were measured on 2026-10-23 with Julia 1.10.12
on macOS arm64 using a resolved local environment and the 14-atom controlled
fixture:

| Operation | Minimum trial time |
| --- | ---: |
| Structure loading | 35.458 μs |
| 5 Å binding-site search | 3.791 μs |
| 4 Å atomic contacts | 1.500 μs |
| SASA for 14 atoms at 960 points/atom | 2.277 ms |
| Ligand isolated/exposed SASA at 960 points/atom | 1.074 ms |
| Four-atom Kabsch fit | 1.708 μs |
| RMSD over 100 four-atom frames | 207.750 μs |
| Minimum distance over 100 14-atom frames | 194.458 μs |
| Residue RMSF over 100 14-atom frames | 323.167 μs |
| Residue contact persistence over 100 14-atom frames | 422.125 μs |
| Binding-site comparison | 83.250 μs |

These are actual development-run measurements, not portable performance
claims. A 2026-10-09 public-data validation run additionally completed its 4V7U
assertions for a 284,525-atom structure in 8.0 seconds after package startup on
the same machine; that test combines parsing, selection, binding-site, and
contact work and is not a microbenchmark.
