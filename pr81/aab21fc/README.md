# Reproduce PR 81

Use sibling checkouts named base (87de25f), before (41a6e66) and src (aab21fc), with this directory named assets beside them. Use R 4.5.2, ggplot2 4.0.5, ggforce 0.6.0, patchwork 1.3.2 and bench 1.1.4. The scripts source the checkout directly and use named character vectors, including the six let-7 sequences in seedSample.fa. Install package dependencies first. Source loading without Biostrings produces a warning about the BStringSet slot of SeqDiff.

Run in the parent directory.

```sh
for d in base before src; do
  (cd "$d" && Rscript ../assets/benchmark.R > "../$d.csv")
done
for d in before src; do
  (cd "$d" && Rscript ../assets/compat.R "$d" && Rscript ../assets/plots.R "$d")
done
(cd assets && Rscript compare.R)
```

The benchmark uses eight random protein sequences of 4,000 residues, seed 81 and columns 101 through 200. Each task runs seven measured iterations in each revision, including GC. Memory is total allocation reported by bench, not peak RSS. Each revision is run in a separate process. The compatibility script requires identical glyph data, tile data and reconstructed cell data in 36 cases across DNA, RNA and protein, six font settings and two consensus modes. The two PNGs use 300 DPI and display panel spans and tile counts extracted from ggplot_build().

For the additional helix comparison, install Biostrings and R4RNA and run the following commands from the parent directory. The script uses the first six sequences of RF03120, reads the Vienna structure, and checks both layer orders for the first 40 columns and all 308 columns.

```sh
(cd before && Rscript ../assets/helix.R before)
(cd src && Rscript ../assets/helix.R src)
```
