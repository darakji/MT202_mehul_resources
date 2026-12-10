# Rebuild the books

You only need this if you are fixing something in the books. To read them, use the PDFs in `textbooks/`.

## Easiest: Overleaf (no installs)

1. Zip one volume folder (`volume-I`, `volume-II` or `volume-III`) and upload it to Overleaf as a new project.
2. Set the main file in the Overleaf menu:

| Volume | Main file |
|---|---|
| I | `full-book.tex` |
| II | `main.tex` |
| III | `revision.tex` |

3. Click Recompile. All figures are already included as PDFs.

## On your own computer

Install TeX Live, including the extra fonts package (`texlive-fonts-extra` on Ubuntu; it provides the Libertinus font and is a large download). Then, from the repository root:

```sh
bash scripts/build.sh
```

The three PDFs appear in `build/`. The build stops if a line runs past the margin ("Overfull hbox") or a reference is broken, so fix those before sending a change. If a build failed earlier and the next run complains about a "previous invocation", delete the `.aux`, `.log` and `.fdb_latexmk` files in that volume folder and run it again.

## Figures

Most data figures are made by the Python scripts in each volume folder (they need NumPy, SciPy and Matplotlib; see `requirements-figures.txt`). Each script rewrites several figures at once, so run it in a copy and bring back only the figure you changed.

## Publishing a new version

Copy the new PDFs from `build/` into `textbooks/`, then update the checksums and the changelog:

```sh
cd textbooks && sha256sum *.pdf > SHA256SUMS.txt
```
