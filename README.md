# vcfbub

[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](https://anaconda.org/bioconda/vcfbub)

popping bubbles in `vg deconstruct` VCFs

## overview

The VCF output produced by a command like `vg deconstruct -e -a -H '#' ...` includes information about the nesting of variants.
With `-a, --all-snarls`, we obtain not just the top level bubbles, but all nested ones.
This exposed snarl tree information can be used to filter the VCF to obtain a set of non-overlapping sites (n.b. "snarl" is a generic model of graph bubbles including tips and loops).

`vcfbub` lets us do two common operations on these VCFs:

1. We can filter sites by maximum level in the snarl tree. For instance, `--max-level 0` keeps only sites with `LV <= 0` (the top-level sites rooted on the main linear axis of the pangenome graph). Those at higher levels occur within larger variants.
2. We can pop sites by allele or variant size, replacing an oversized bubble with its nested child bubbles (even if those children are at greater than `--max-level`).

`vcfbub` accomplishes a simple task: we keep sites that are the children of those which we "pop" due to their size.
These occur around complex large SVs, such as multi-Mbp inversions and segmental duplications.
We often need to remove these, as they provide little information for many downstream applications, such as haplotype panels or other imputation references.

## length filtering semantics

All length thresholds keep sites with `length <= LENGTH` and pop sites with `length > LENGTH` (raw VCF sequence lengths, including the 1-bp anchor base on indels):

- `-r, --max-ref-length <LENGTH>`: pops sites whose `REF` allele length (or `END - POS + 1` span on symbolic SVs with `END`) is `> LENGTH`.
- `-a, --max-allele-length <LENGTH>`: pops sites where `max(len(REF), max(len(ALT))) > LENGTH` (backwards-compatible with earlier `vcfbub` releases).
- `--max-alt-length <LENGTH>`: pops sites where `max(len(ALT)) > LENGTH` strictly across alternate alleles (excluding `REF`). Useful in combination with `-r` when you want distinct thresholds for reference vs. alternate alleles (e.g., `-r 100000 --max-alt-length 10000`).
- `--max-indel-length <LENGTH>`: pops sites where `max(|len(ALT) - len(REF)|) > LENGTH` (or `|SVLEN|` / `END - POS` on symbolic SVs). Keeps balanced rearrangements such as inversions where `len(REF) == len(ALT)` while popping large insertions/deletions.

Spanning deletion alleles (`*`) and monomorphic alleles (`.`) are ignored when computing ALT lengths, and symbolic alleles (`<DEL>`, `<INS>`, etc.) use `SVLEN`/`END` `INFO` tags when present instead of literal tag string lengths.

## input, output, and execution modes

`vcfbub` transparently reads plain `.vcf` and gzip/BGZF-compressed `.vcf.gz` inputs (from file or stdin):

- **Default (two-pass file mode)**: handles arbitrary record ordering (including sorted VCFs where same-`POS` ties reorder children before parents) and supports `--keep-childless`, which retains an oversized site if it has no nested children inside the VCF.
- **`--streaming` / stdin**: single-pass mode with no second pass over the input. Assumes parent snarls precede their children in the file (the default unsorted output order of `vg deconstruct`), and is enabled automatically when reading from stdin (`-` or omitted input).
- **`-t, --threads <N>`** (default `1`): parallelizes BGZF block decompression across `N` worker threads (automatically falling back to single-threaded streaming on plain or non-BGZF gzip inputs). Output remains uncompressed VCF for direct piping to `bgzip` or `bcftools`.

## usage

Remove all non-top-level variant sites (`-l 0`) unless they are inside of variants with reference length > 10kb (`-r 10000`):

```
vcfbub -l 0 -r 10000 var.vcf > filt.vcf
```

Read compressed `.vcf.gz` with `-i` or positional path, use 8 threads, or stream directly from `vg deconstruct` / stdin:

```
vcfbub -l 0 -r 10000 -t 8 -i var.vcf.gz -o filt.vcf
vg deconstruct ... | vcfbub -l 0 -r 100000 --max-alt-length 10000 > filt.vcf
```

Keep oversized leaf bubbles that have no nested children:

```
vcfbub -l 0 -r 10000 --keep-childless var.vcf.gz > filt.vcf
```
