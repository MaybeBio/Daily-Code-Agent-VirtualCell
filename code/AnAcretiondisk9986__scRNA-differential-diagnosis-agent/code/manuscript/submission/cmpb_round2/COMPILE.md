# CMPB revision source

`manuscript.tex` is the line-numbered main article. `supplement.tex` is the supplementary document. Both use `references.bib`. The supplementary figures are in `figures/`. `Highlights.txt` contains the separate editable highlights.

Both documents were compiled from the packaged source with Tectonic. Its required Elsevier class and bibliography style must be available. Run these commands from the source directory.

```text
tectonic -X compile --untrusted manuscript.tex
tectonic -X compile --untrusted supplement.tex
```

On Overleaf, upload the archive contents and set the main document to the TeX file you want to compile. Both documents use the Elsevier `elsarticle` class and the `elsarticle-num` bibliography style.
