# Releasing NWKIT

1. Update `nwkit.__version__` for every change merged to `master` and move the
   relevant entries in `CHANGELOG.md` from `Unreleased` into a dated version
   section.
2. From the repository root, use the environment setup and import preflight in
   [DEVELOPMENT.md](DEVELOPMENT.md), then run the local release checks:

   ```sh
   python tools/check.py release
   ```

   The release runner derives `SOURCE_DATE_EPOCH` from the current commit when
   it is not already set, runs all quality and security gates, builds both
   wheel paths, and compares their bytes and contents. The wheel targets the
   build interpreter and platform. The sdist contains the Cython source.
   Replicated scientific studies are separate from this regression gate. For
   changes to their models or uncertainty methods, run the affected studies
   with `python tools/check.py test -- --run-studies -m study -s -rs`, following
   the relevant validation guide. The existing weekly/manual CI also runs them.

3. Commit the version and changelog changes and merge them into `master`. The
   `Tests` workflow validates the push, after which the release-tag workflow
   checks the version from the exact tested commit.
4. Patch-only versions whose patch component is nonzero (for example,
   `0.34.2`) do not receive a tag or GitHub Release. Major and minor versions
   whose patch component is zero (for example, `0.35.0` or `1.0.0`) receive an
   annotated `v<version>` tag automatically.
5. The tag starts the `Release` workflow, which verifies the source and tests,
   builds byte-for-byte reproducible distributions, and creates the GitHub
   Release.
6. For a major or minor release, check the [Bioconda recipe](https://github.com/bioconda/bioconda-recipes/blob/master/recipes/nwkit/meta.yaml).
   The distribution check renders `packaging/bioconda/meta.yaml.in` as
   `dist/nwkit-bioconda.yaml`, using the SHA-256 of the normalized sdist.
   Use the recipe attached to the GitHub release and verify its checksum
   against that release's `nwkit-<version>.tar.gz`. The checksum of a local
   test build may differ from the release checksum.
   For the first split release, move `recipes/nwkit/meta.yaml` to
   `recipes/nwkit-split/meta.yaml` in bioconda-recipes and submit the
   generated recipe there. Review the output and dependency changes even
   if an automatic version bump is open.
   Lint the new recipe and test both outputs. Only `nwkit-core` owns files
   and builds the platform extension (C compiler in `build`, Cython in `host`).
   Verify that it runs the quick start without graphics. The `nwkit`
   metapackage must install the same core version for the selected Python
   and render a PDF.

Do not create release tags manually unless recovering the automated workflow.
If recovery is necessary, point the annotated tag at the commit that passed
`Tests` and preserve the existing `v<version>` tag format.
