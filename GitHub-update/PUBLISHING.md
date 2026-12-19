# Preparing a release

The repository is [shahnmajid/F2QRG](https://github.com/shahnmajid/F2QRG).
The binary nine-vertex archive remains available with [release v1.0](https://github.com/shahnmajid/F2QRG/releases/tag/v1.0).
Its sizes and checksums are in data/archive9-manifest.json.

1. Run the finite-field tests described in finite-fields/README.md. Regenerate
   the two CSV files with read_catalogue.py if the catalogues change.
2. Typeset Python_doc.tex twice with pdfLaTeX when updating the guide.
   The December PDF keeps the original 13 pages and appends the two-page
   finite-field supplement. Typesetting the integrated TeX source will
   reflow the guide and update the front matter.
3. Check the software version in CITATION.cff and tools/build-release.py.
4. From the project root run python3 tools/build-release.py. This refreshes
   MANIFEST.json and writes qlc-github-code.zip in the parent directory.
   It verifies the ZIP against the SHA-256 hashes in the manifest.
5. Commit the sources, public data, guide and manifest. Keep local scans,
   test runs, database checkpoints and the ZIP outside the repository.
   The public compressed catalogues under finite-fields/data belong in the
   repository. The old binary archive can be reused from v1.0.
