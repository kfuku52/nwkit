# Selected tip labels and clade arcs

Use `--circular-annotations TSV` with a single tree and `--layout circular`.
The table replaces the ordinary tip labels. Unlisted tips retain their original
branches. The central point is the root and no synthetic root stub is drawn.
This example uses node names for internal nodes (`-f 1`).

```sh
printf '%s\n' '((A:0.3,B:0.5)AB:0.4,C:0.6)R;' > tree.nwk
printf 'node\tlabel\tradius\tweight\tmarker\tcolor\tplacement\n' > labels.tsv
printf 'A\tGene A  ID01\t1.1\t2\tcircle\t#222222\ttip\n' >> labels.tsv
printf 'AB\tGroup 1\t2.0\t\t\t#992222\tarc\n' >> labels.tsv
nwkit draw -i tree.nwk -f 1 -o tree.svg --layout circular \
  --circular-annotations labels.tsv --species-overlap-node-plot no \
  --figure-width 6 --ladderize no --scale-bar 0.2 --layout-report layout.json
```

Use one UTF-8 row per named node. Only the `node` header is required.
A dash for the file reads standard input. Input identities must be unique
in the displayed tree and in the table.

| Column | Interpretation |
| --- | --- |
| node | Exact leaf or internal node name |
| label | Literal text, including any gene symbol, identifier or support value supplied by the user |
| radius | Positive distance from the root in tree units. Optional for a tip, whose label otherwise sits just beyond its endpoint. Required for a clade arc. |
| weight | Positive relative angular space for a leaf. The default is 1. Larger values separate crowded labels without stretching branches. |
| marker | `circle`, `diamond`, or empty. Centers the symbol on the node. |
| color | Matplotlib color for the label, marker and arc. Independent of branch colors. |
| placement | `tip` for leaves. Internal nodes use `arc` for a tangential caption or `callout` for a radial caption. |

Choose arc radii outside the descendant branches. The arc spans the first
through last descendant tips in angular order. Its midpoint determines the
caption position. A dashed leader connects a distant tip label to its branch.
Use `--tip-label-font-style italic` for italic tip text. If a tree lacks positive
branch lengths the same topology-depth fallback as ordinary circular drawing
applies. The figure defaults to a square when height is omitted.

This mode uses standard subtree packing and uniform base spacing before applying
the weights. It does not support DensiTree overlays or multi-panel inputs.
Use `--layout-report` to check counts, branch crossings, and text collisions.
Fixed label positions do not move during collision resolution. Inspect arcs,
markers and leader lines visually, as they are outside the text collision test.
Adjust the weights, radii, font size or page size if needed. To color the
branches within a group, set a property on its root in NHX and use
`--branch-color-property PROPERTY --branch-color-scope clade`.
