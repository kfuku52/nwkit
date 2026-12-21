# Export trees for downstream programs

Use the file-oriented module from a workflow with an installed NWKIT.
The species tree must be rooted and bifurcating. The support target must
have at least four unique tips. The topology exporter accepts an ETE
Newick parser number (default 0).

```sh
python -m nwkit.tool_trees generax-species --input species.nhx --output species.nwk
python -m nwkit.tool_trees ufboot-target --input gene.nwk --output target.nwk
python -m nwkit.tool_trees topology --input supported.nwk --output topology.nwk --parser 0
python -m nwkit.tool_trees astral --input astral.tree --label q1 q1.nwk --label pp1 pp1.nwk
```

Repeat `--label KEY OUTPUT` to extract multiple ASTRAL annotations in one
process. A missing key leaves the annotation intact and emits a warning.
Output paths must be distinct from each other and the source. A batch
publishes all requested outputs together.
