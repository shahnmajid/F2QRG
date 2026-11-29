# Publication checklist

This folder is prepared locally; no GitHub repository has been created or
uploaded by the assistant.

1. Create the repository in the author's GitHub account and upload/commit the
   code, `data/`, `examples/`, `Python_doc.tex` and `Python_doc.pdf`, keeping the
   directory structure. The `.gitignore` excludes checkpoints, caches and the
   large raw archive. `LICENSE` is the selected MIT licence.
2. Create a GitHub Release and attach the separate `qlc_raw9.jsonl.gz` beside the code ZIP.
   A matching copy is retained in `release-assets/` in the upload folder.
   It contains the completed n<=9 archive, not the discarded n=10 run.
   Publish the SHA-256 from `data/archive9-manifest.json` with it.
3. Add the repository and release-download URLs to README.md and CITATION.cff.
   Replace the red GitHub citation placeholder in the paper. No URL has been
   invented in this package.
4. The completed n=13 full/flat and star summaries and their combined result
   are now in `data/`. Table 2 and Figure 2 in the paper have been updated.
5. The Appendix A scalar calculations and exact source data are included in
   `tools/physics/`, with reproduction commands in its README and the guide.
6. Give the software release and the submitted paper matching version/date
   information and, when available, add the paper's DOI to CITATION.cff.

The release asset is deliberately separate from the normal repository
history. Its uncompressed source should not be added with `git add -f`.
The ready-to-upload code ZIP excludes release assets and temporary test work.
