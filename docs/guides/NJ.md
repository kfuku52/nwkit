# BioNJ and neighbor joining

`nwkit nj` reads a square tab-separated distance matrix. Include a corner
cell, column labels, then rows with the same unique labels in the same order.
Supply at least two taxa, finite nonnegative distances, exact symmetry and
zeros on the diagonal. Use `-` for stdin or stdout.

```sh
printf 'taxon\tA\tB\tC\nA\t0\t2\t4\nB\t2\t0\t4\nC\t4\t4\t0\n' | nwkit nj --method bionj
```

The default BioNJ method uses Gascuel's variance-weighted distance reduction.
Variance starts at the input distance. The mixing weight is bounded to [0,1]
and is one half when the joining variance is zero. Use `--method nj` for
equal weights. The unrooted result retains negative lengths by default.
`--negative-lengths clip` floors output lengths at zero after inference.
For two taxa, the two branches each span half the distance.

`nwkit.nj.neighbor_joining(matrix, names, method="bionj", negative_lengths="keep")`
returns an unrooted ETE tree and leaves the input unchanged. The native
kernel packs distances and variances into one double-precision matrix.
It scans the lower triangle of the active slots, moving the last slot
into each vacated position. At four clusters, complementary pairs tie
mathematically. The pair excluding the last input taxon is considered.
Use a stable input order for reproducible tied joins. Storage is quadratic
and the exact pair search takes cubic time.

Pass `overwrite=True` only for a disposable, writable C-contiguous float64
NumPy matrix. The kernel reuses its storage for distances and variances.

`nwkit.tree_features.nearest_tips(tree, count, priority=None)` returns a
dictionary of tip names to ordered lists of other tip names. Distance ties
favor larger values in the optional priority mapping, then lexical tip names.
The implementation walks the tree once per tip, retaining one distance row
and up to `count` neighbors per tip. It accepts ETE and Biopython trees.
