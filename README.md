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

`vcfbub` transparently reads plain `.vcf`, gzip/BGZF-compressed `.vcf.gz`, and binary BCF2 (`.bcf` or uncompressed/level-0 BGZF `BCF\x02\x01`/`BCF\x02\x02`) inputs (from file or stdin):

- **Default (two-pass file mode)**: handles arbitrary record ordering (including sorted VCFs/BCFs where same-`POS` ties reorder children before parents).
- **`--streaming` / stdin**: single-pass mode with no second pass over the input. Assumes parent snarls precede their children in the file (the default unsorted output order of `vg deconstruct`), and is enabled automatically when reading from stdin (`-` or omitted input).
- **`-O, --output-type <TYPE>`**: format-preserving output type (`v` = uncompressed VCF, `z` / `z0..z9` = BGZF VCF, `b` / `b0..b9` = BGZF BCF2, `u` = uncompressed level-0 BGZF BCF2). When omitted, inferred from `-o` extension (`.bcf`, `.gz`, `.vcf`) or defaults to `v` for VCF input and `b` for BCF2 input.
- **`--compress-level <0..9>`** (default `4`): BGZF compression level for `-Oz`, `-Ob`, `.gz`, or `.bcf` output without an explicit digit on `-O`.
- **`-t, --threads <N>`** (default `1`): parallelizes BGZF block decompression and compression across `N` worker threads (automatically falling back to single-threaded streaming on plain or non-BGZF gzip inputs).

## usage

This removes all non-top-level variant sites (`-l 0`) unless they are inside of variants with reference length > 10kb (`-r 10000`):

```
vcfbub -l 0 -r 10000 var.vcf > filt.vcf
```

Read compressed `.vcf.gz` or `.bcf` with `-i` or positional path, use 8 threads, write BGZF directly, or stream directly from stdin:

```
vcfbub -l 0 -r 10000 -t 8 -i var.vcf.gz -Oz -o filt.vcf.gz
vcfbub -l 0 -r 10000 -t 8 -i var.bcf -Ob -o filt.bcf
bcftools view -Ou var.bcf | vcfbub -l 0 -r 100000 -Ou | bcftools view -Ob -o filt.bcf
vg deconstruct ... | vcfbub -l 0 -r 100000 > filt.vcf
```
