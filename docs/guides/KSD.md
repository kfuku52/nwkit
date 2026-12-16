# Pairwise Ks distributions

`nwkit ksd -i family.cds.fa -o pairs.tsv --genetic-code 1` accepts one
codon-aligned family. Use the first FASTA token as a unique identifier.
Gzip input and standard streams are supported. The default limit is 1,000
unordered pairs per family. Set `--max-pairwise` explicitly for larger inputs.
For many families call the API in one process per worker and limit BLAS to one
thread per worker.

```python
from nwkit.ksdist import estimate_family

rows = estimate_family({"a": "GCTTTTACC", "b": "GCTTTTACC"}, genetic_code=1)
```

Each pair uses complete sense codons under the selected NCBI code. Gaps
must span full codons. Stops, ambiguous bases and missing data are deleted
per pair. U is read as T. Supported codes match [mapdnds](MAPDNDS.md).

## Model and output

The estimator fits a stationary reversible Goldman–Yang model by maximum
likelihood. F3x4 uses the pair's pooled base frequencies at each codon
position and normalizes products over sense codons. Single-base rates
are proportional to the target codon frequency, multiplied by κ for
transitions and ω for amino acid changes. Mean rate is one per codon.
Bounds for total path length t, κ and ω are [0.00001, 50], [0.4, 999]
and [0.001, 99]. For the synonymous and nonsynonymous equilibrium fluxes
S and N at the fitted κ and neutral ω, Ks = t(S + N) / (3(S + ωN)) and
Ka = ωKs. The optimizer uses derivatives with respect to log parameters.

Rows use lexicographically sorted `Paralog1` and `Paralog2` IDs. `codons`
counts retained sites. `Ks`, `Ka`, `Omega` and `kappa` are numeric when
estimated. The Python API omits unavailable fields, written as empty TSV
cells. Check `status` before aggregating.

- `ok` indicates a converged fit. Inspect parameter bounds and high Ks
  values for weak information or saturation, especially on short alignments.
- `identical` reports zero distances and leaves the ratios unset.
- `no_aligned_codons`, `no_synonymous_sites`, `no_nonsynonymous_sites`,
  `fit_failed` and `saturated` (upper t bound) have no distance estimate.

With a complete Ks matrix, average linkage on Ks assigns a family-local
`Node` starting at the number of sequences. `Distance` is the mean Ks across
the merge. Each cross-child pair has `Weight` equal to the reciprocal of
the product of child sizes, summing to one per merge. Ties use SciPy's
linkage order on the sorted input. An incomplete matrix leaves all three
fields unset for the family. Clustering is a weighting heuristic and cannot
establish a duplication event or its age on its own.

The reference tests compare simulated pairs to CODEML with runmode −2,
CodonFreq 2 and estimated κ and ω, including a κ boundary case. Optimizer
trajectories and difficult or poorly identified fits may differ.
