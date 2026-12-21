# vcfbub

[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](https://anaconda.org/bioconda/vcfbub)

popping bubbles in `vg deconstruct` VCFs

## overview

The VCF output produced by a command like `vg deconstruct -e -a -H '#' ...` includes information about the nesting of variants.
With `-a, --all-snarls`, we obtain not just the top level bubbles, but all nested ones.
This exposed snarl tree information can be used to filter the VCF to obtain a set of non-overlapping sites (n.b. "snarl" is a generic model of graph bubbles including tips and loops).

`vcfbub` lets us do two common operations on these VCFs:

1. We can filter sites by maximum level in the snarl tree. For instance, `--max-level 0` would keep only sites with `LV=0`. In practice, vg's snarl finder ensures that these are sites rooted on the main linear axis of the pangenome graph. Those at higher levels occur within larger variants.
2. We can filter sites by maximum allele size, either for the reference allele or any allele. In this case, `--max-ref-length 10000` would keep only sites where the reference allele is less than 10kb long. Setting `--max-ref-length` or `--max-allele-length` additionally ensures that the output contains the bubbles nested inside of any popped bubble, even if they are at greater than `--max-level`.

`vcfbub` accomplishes a simple task: we keep sites that are the children of those which we "pop" due to their size.
These occur around complex large SVs, such as multi-Mbp inversions and segmental duplications.
We often need to remove these, as they provide little information for many downstream applications, such as haplotype panels or other imputation references.

## input, output, and execution modes

`vcfbub` transparently reads plain `.vcf` and gzip/BGZF-compressed `.vcf.gz` inputs (from file or stdin):

- **Default (two-pass file mode)**: handles arbitrary record ordering (including sorted VCFs where same-`POS` ties reorder children before parents).
- **`--streaming` / stdin**: single-pass mode with no second pass over the input. Assumes parent snarls precede their children in the file (the default unsorted output order of `vg deconstruct`), and is enabled automatically when reading from stdin (`-` or omitted input).
- **`-t, --threads <N>`** (default `1`): parallelizes BGZF block decompression across `N` worker threads (automatically falling back to single-threaded streaming on plain or non-BGZF gzip inputs). Output remains uncompressed VCF for direct piping to `bgzip` or `bcftools`.

## usage

This removes all non-top-level variant sites (`-l 0`) unless they are inside of variants with reference length > 10kb (`-r 10000`):

```
vcfbub -l 0 -r 10000 var.vcf > filt.vcf
```

Read compressed `.vcf.gz` with `-i` or positional path, use 8 threads, or stream directly from stdin:

```
vcfbub -l 0 -r 10000 -t 8 -i var.vcf.gz -o filt.vcf
vg deconstruct ... | vcfbub -l 0 -r 100000 > filt.vcf
```
