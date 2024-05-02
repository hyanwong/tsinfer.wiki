Sadly, there isn't an agreed way to decide whether an inferred treee sequence is any good! One helpful thing that you can do is to view the tree sequence in [tsqc](https://github.com/tskit-dev/tsqc).

Another possibility, which primarily tests the accuracy of topological reconstruction, is to perform leave-N-out imputation. That is, leave out some variant data, infer a tree sequence, and see how well it predicts the left-out data. Here's an example. 

```python
import msprime
import tsinfer
import tskit
import numpy as np

def create_samples_for_imputation(sample_data_instance, rng_seed=123):
    rng = np.random.default_rng(rng_seed)
    # edit the sample data instance to mark some stuff as missing
    set_missing = np.zeros_like(sample_data_instance.sites_genotypes, dtype="bool")
    for v in sample_data_instance.variants():
        # Mark one of every allele missing, at random
        uniq, counts = np.unique(v.genotypes, return_counts=True)
        for allele_index, count in zip(uniq, counts):
            if allele_index != tskit.MISSING_DATA:
                target_samples = np.where(v.genotypes == allele_index)[0]
                # pick one sample at random for every non-missing allele, and set as missing
                which_missing = rng.choice(target_samples, 1, replace=False)
                set_missing[v.site.id, which_missing] = True
    sd_with_missing = sample_data_instance.copy()  # Make an editable version
    genotypes = sd_with_missing.sites_genotypes[:]
    genotypes[set_missing] = tskit.MISSING_DATA
    sd_with_missing.sites_genotypes[:] = genotypes
    sd_with_missing.finalise()
    return sd_with_missing, set_missing

def compute_badly_imputed(original_samples, inferred_ts, which_missing):
    total = 0
    count = 0
    for original_variant, inferred_variant, missing in zip(
        original_samples.variants(),
        inferred_ts.variants(),
        which_missing,
    ):
        # Need to be careful here, because the allele order in the two may be different
        # (the original might contain extra alleles), so we map the inferred index to the orig
        allele_map = np.array([original_variant.alleles.index(a) for a in inferred_variant.alleles])
        inferred_genotypes = allele_map[inferred_variant.genotypes]
        num_differences = np.sum(inferred_genotypes != original_variant.genotypes)
        num_imputed = sum(missing)
        if num_imputed > 0:
            total += (num_differences / num_imputed)
            count += 1
    return total / count

ts = msprime.sim_ancestry(100, population_size=1e4, sequence_length=1e6, recombination_rate=2e-8, random_seed=1)
ts = msprime.sim_mutations(ts, rate=1e-8, random_seed=1)
print("Simulated", ts.num_sites, "sites, using", ts.num_trees, "trees")
original_data = tsinfer.SampleData.from_tree_sequence(ts)  # We should change this to the SgkitSampleData format
sd_with_missing, missing_mask = create_samples_for_imputation(original_data)

inferred_ts = tsinfer.infer(sd_with_missing)  # Now infer
badly_imputed_frac = compute_badly_imputed(original_data, inferred_ts, missing_mask)
print(f"Average percentage of badly imputed sites = {badly_imputed_frac * 100:.2f}%")
```

A better measure of imputation, if we know the original, is the *imputation quality score*, which we can implement like this:

```python
def compute_iqs_haploid(gt_true, gt_imputed):
    """
    Calculate the IQS between `gt_true` and `gt_imputed`.

    This specific formula is used to compute the IQS of imputed genotypes
    at biallelic sites in HAPLOID genomes.

    :param numpy.ndarray gt_true: A list of alleles from ground-truth genotypes.
    :param numpy.ndarray gt_imputed: A list of alleles from imputed genotypes.
    :return: IQS.
    :rtype: float
    """
    assert len(gt_true) == len(gt_imputed), f"Genotype arrays differ in size."

    # Allele 0 imputed correctly as allele 0
    n00 = np.sum([y == 0 for x, y in zip(gt_imputed, gt_true) if x == 0])
    # Allele 0 imputed wrongly as allele 1
    n01 = np.sum([y == 1 for x, y in zip(gt_imputed, gt_true) if x == 0])
    # Allele 1 imputed correctly as allele 1
    n11 = np.sum([y == 1 for x, y in zip(gt_imputed, gt_true) if x == 1])
    # Allele 1 imputed wrongly as allele 0
    n10 = np.sum([y == 0 for x, y in zip(gt_imputed, gt_true) if x == 1])

    (n0_, n1_, n_0, n_1) = (n00 + n01, n10 + n11, n00 + n10, n01 + n11)  # Marginal cnts
    assert n0_ + n1_ == n_0 + n_1, f"Marginal counts do not add up."
    n__ = n00 + n10 + n01 + n11  # Total count
    Po = float(n00 + n11) / float(n__)  # Observed agreement (i.e. overall concordance)
    Pc = float(n0_ * n_0 + n1_ * n_1) / float(n__**2)   # Chance agreement
    assert 0 <= Po <= 1, f"Po {Po} is not a proportion."
    assert 0 <= Pc <= 1, f"Pc {Pc} is not a proportion."
    iqs = float("nan") if Pc == 1 else (Po - Pc) / (1 - Pc)
    return iqs
```

Plugging this in:

```
def compute_iqs(original_samples, inferred_ts, which_missing):
    iqs = 0
    count = 0
    for original_variant, inferred_variant, missing in zip(
        original_samples.variants(),
        inferred_ts.variants(),
        which_missing,
    ):
        # Need to be careful here, because the allele order in the two may be different
        # (the original might contain extra alleles), so we map the inferred index to the orig
        allele_map = np.array([original_variant.alleles.index(a) for a in inferred_variant.alleles])
        inferred_genotypes = allele_map[inferred_variant.genotypes]
        iqs += compute_iqs_haploid(original_variant.genotypes, inferred_genotypes)
        count += 1

    return iqs / count

print(f"Average IQS = {compute_iqs(original_data, inferred_ts, missing_mask)}")
```