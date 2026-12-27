# BioNJ and neighbor joining

`nwkit nj` reads a square distance matrix and writes an unrooted Newick tree.
Use `-i` and `-o` for file paths or `-` for stdin and stdout (the defaults).

```sh
printf 'taxon\tA\tB\tC\nA\t0\t2\t4\nB\t2\t0\t4\nC\t4\t4\t0\n' | nwkit nj --method bionj
```

## Distance TSV

Use UTF-8 with tab separators. Files and stdin accept an optional initial
byte-order mark (BOM), even before a quoted first field.

- Start the header with a corner cell (empty or named), followed by at least
  two unique, nonblank taxon labels. Labels such as `001` and `NA` are literal.
- Supply one row per taxon in header order. Start each row with the exact
  taxon label, then give one distance per column, including the diagonal.
  Distances must be finite and nonnegative. The matrix must be exactly
  symmetric with zeros on the diagonal.
- Fields follow strict CSV quoting with tabs as delimiters. Enclose a field
  containing a tab or newline in double quotes. Double a literal quote inside
  a quoted field. Only a tab, a record ending or end of input may follow the
  closing quote. Both `"2"0` and an unterminated `"0` are errors.

Parsing errors report the physical input line. For a record spanning multiple
lines, this is the last line read. Invalid numbers also identify the row and
column taxa and the one-based field position, counting the row label as field 1.

## Inference

The default BioNJ method uses Gascuel's variance-weighted distance reduction.
Variance starts at the input distance. The mixing weight is bounded to [0,1]
and is one half when the joining variance is zero. Use `--method nj` for
equal weights. The unrooted result retains negative lengths by default.
`--negative-lengths clip` floors output lengths at zero after inference.
For two taxa, the two branches each span half the distance.
The CLI defaults to Newick format 1. Each branch length included by
`--outformat` reads back as the exact floating-point value returned by
`neighbor_joining`, whether written to stdout or a file.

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
