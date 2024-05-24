# Quickstart

We assume that a vcf file "demo.vcf.gz" file and its index file "demo.vcf.gz.tbi" are
available in the current directory.

:::{note} For convenience, the examples below use the python API of the various tools. For larger
inferences the command-line interfaces (CLI) are often more appropriate, and can e.g. give
progress bar outputs to let you know how long to expect for each step. See [CLI] below
:::

## Initial inference

The following 5 steps will generate a tree sequence from a VCF. For brevity but less flexibility,
the final three steps can be run in a single command using {func}`tsinfer.infer`.

```{code-cell}
from bio2zarr import vcf2zarr
import tsinfer

# == 1. Convert to a zarr representation of the VCF ==
# Note that the CLI is often preferable, and you may wish to split this into
# "explode" and "encode" steps, see XXXX
vcf2zarr.convert(["demo.vcf.gz"], "demo.vcz")

# == 2. Make the zarr data into a VariantData object for tsinfer input ==
# Assumes you have the ancestral allele embedded in the vcf AA field, but an alternative
# source of ancestral alleles can be provided. Completely omitting sites or samples from
# the final tree seq is also possible, e.g. to omit low quality sites (QUAL below 20):
# tsinfer.VariantData("demo.vcz", variant_mask=zarr.load("demo.vcz")["variant_quality"] < 20, ...)
vdata = tsinfer.VariantData("demo.vcz", variant_ancestral_allele="variant_AA")

# == 3. First tsinfer step: usually fast but memory intensive ==
# Useful options:
#  path="demo.ancestors" will save the generated ancestors to file for further use.
#  exclude_positions=[X, Y] will not use those sites for inference (e.g. if uncertain
#  quality), but they *will* be output in the final tree seq (unlike variant_mask above)
ancestors = tsinfer.generate_ancestors(vdata)

# == 4. Second tsinfer step: can be slow ==
# If ancestors in the prev step are very long at old times, consider reducing them via
#  ancestors = ancestors.truncate_ancestors(b1, b2), see the advanced tutorial
# NB: you can save the intermediate ancestors tree sequence using anc_ts.dump()
anc_ts = tsinfer.match_ancestors(vdata, ancestors)

# == 5. Third tsinfer step: slow but easy to parallelise ==
# You may wish to consider using the `mismatch_ratio` option to account for
# sequencing errors, hypermutable sites, or recurrent mutations, see the tutorial
final_ts = tsinfer.match_samples(vdata, anc_ts)
```

```
display(final_ts)
```

### CLI

Here are the command-line equivalents of the steps above. The vcf2zarr stage has been split into 2 steps as recommended [in the docs](https://sgkit-dev.github.io/bio2zarr/vcf2zarr/overview.html).


```bash
vcf2zarr explode demo.vcf.gz /tmp/demo.exploded
vcf2zarr encode /tmp/demo.exploded demo.vcz
# Here: how can I specify the ancestral state via a simple CLI command???
tsinfer generate-ancestors demo.vcz  # saves to demo.ancestors
tsinfer match-ancestors demo.vcz  # saves to demo.ancestors.trees
tsinfer match-samples demo.vcz  # saves to demo.trees
```

To parallelise the vcf2zarr steps you may wish to explore the `--worker-processes`
option, or even [split over partitions](https://sgkit-dev.github.io/bio2zarr/vcfpartition/overview.html).
To parallelise the tsinfer steps you may wish to investigate the `--progress` and `--num_threads` options.

For very large inferences, you may wish to use
the [snakemake pipeline](https://github.com/benjeffery/tsinfer-snakemake) (see /advanced_tutorial#snakemake).

## Dating

The `final_ts` tree sequence is a lossless encoding the selected input data, but the
times of the nodes are uncalibrated (they are simply
[based on the frequency of derived variants](linke_to_tutorial)). Most genealogical
analysis (link to tutorial) rely on meaningful node times and branch lengths.
To transform the node times into useful units, such as `years` or `generations`,
we need to *date* the resulting tree sequence. This can be done using the
separate `tsdate` package, which uses the density of mutations to calibrate the
genealogy

```{code-cell}
import tsdate

== 6. Preprocess and date the inferred tree sequence ==
processed_ts = tsdate.preprocess_ts(final_ts)  # should include split_disjoint_nodes
dated_ts = tsdate.date(processed_ts, mutation_rate=1e-8)  # should default here to variational_gamma
```

### CLI version

```bash
tsdate preprocess_ts demo.trees demo_processed.trees
tsdate date -m 1e-8 demo_processed.trees dated.trees
```

## Iterative inference improvement

The {func}`tsinfer.generate_ancestors` step of _tsinfer_ is most effective when the
age order of mutations, relative to adjacent mutations along the genome, is accurate.
The _tsdate_ step can help improve the relative order of mutations and ancestors in
the tree sequence, and therefore be used to increase the quality of the ancestors generated
in the first step of _tsinfer_. This means the accuracy of the inferred genealogy can often be
improved by carrying out one or more additional rounds of _tsinfer_ -> _tsdate_ inference:

```{code-cell}
== 7. Iteratively refine the inference ==

positions, sites_time = tsdate.util.mut_node_time_from_ts(dated_ts)
# line below only needed if variant_mask previously used when making vdata
sites_time = vdata.pad_variants_array(positions, sites_time, fill=np.nan)
vdata = tsinfer.VariantData("demo.vcz", variant_ancestral_allele="variant_AA", variant_time=sites_time)
reinferred_ts = tsinfer.infer(vdata)  # shortcut for generate_ancestors -> match_ancestors -> match_samples
reprocessed_ts = tsdate.preprocess_ts(reinferred_ts)
redated_ts = tsdate.date(reprocessed_ts, mutation_rate=1e-8)
redated_ts.dump("redated_1.trees")
```

## Sanity checks

It's worth quality-control checking the resulting tree sequence. One way to do this is to use the interactive
[tsqc](https://github.com/tskit-dev/tsqc) program (currently in development):

```bash
python -m tsqc redated_1.trees
```

See the [tsqc documentation](https://tskit.dev/tsqc/) for more information / recommendations / tutorials.