# PGSE

Protein Gravity Seed Extension: mining protein complexes by extending seeds with protein gravity. This is the code of a 2017 undergraduate thesis.

## Usage

```sh
make            # builds build/pgse
make test       # checks gravity against figure 3-3 of the thesis
./build/pgse <network> <output prefix> <Tin,...> <Tout,...> [or|and]
./build/pgse ecc.txt out/ecc 0.3,0.4 0.1,0.2
```

- Each line of the network is `proteinA proteinB [weight]`; a missing weight is 1. Self loops and duplicate edges are ignored.
- Every pair of thresholds writes `<output prefix>_<Tin>_<Tout>.txt`, one complex of at least 3 proteins per line.
- `Tin` is the density threshold of the first extension and `Tout` the gravity threshold of the second. Tune them again after changing the edge weight.
- The last argument is the seed condition: `or` (default) needs a degree or a weight of at least the average, `and` needs both above the average.

## Differences from the thesis

- **Gravity**: the original `getPH` normalized inside the loop over edges, so the result depended on the order of edges in the file. It now matches eq. 3.12 and gives 0.3005 for figure 3-3.
- **Seeds**: the thesis requires a high degree *and* a high weight; the code has always used *or*. *Or* is still the default, and the `and` argument selects the thesis condition.
- **Merging**: the thesis merges overlapping complexes into P∪Q; the code has always kept only the larger one. Unchanged.
- **Evaluation in the thesis**: CAC is computed from the known complexes in CYC2008 and the results are scored on MIPS. The two catalogues may overlap, so the scores in the thesis may be too high. In table 3-2 the names of recall and precision are also swapped, and the number of matching *predictions* (not of matched reference complexes) is divided by the number of reference complexes, so similar predictions are counted more than once.

## Experiment: other edge weights

```sh
make
experiments/fetch_data.sh                    # downloads public data into data/
pip install numpy
python3 experiments/run.py                   # all networks, or name some, e.g. collins2007
python3 experiments/run.py --seeds and       # with the seed condition of the thesis
```

The data are the public ClusterONE benchmark (networks and MIPS reference complexes) and the GSE3431 expression data. The thesis used DIP, so the numbers cannot be compared with it directly.

Each split halves MIPS: one half tunes the thresholds (and provides CAC for `thesis (CAC)`), and only the other half is scored. Complexes that share at least 2 proteins always stay in the same half. The table shows the mean F over 5 splits:

| Edge weight | BioGRID | Krogan core | Krogan extended | Gavin | Collins |
|---|---|---|---|---|---|
| thesis (CAC) | 0.082 | 0.101 | 0.052 | 0.114 | 0.178 |
| thesis-noCAC | 0.346 | 0.309 | 0.279 | 0.314 | 0.239 |
| thesis-noCAC, no gravity | 0.295 | 0.307 | 0.227 | 0.328 | 0.232 |
| ecc | 0.375 | 0.369 | 0.394 | 0.336 | 0.273 |
| ecc, no gravity | 0.324 | 0.383 | 0.375 | 0.325 | 0.239 |
| jaccard | 0.421 | 0.408 | 0.414 | 0.360 | 0.335 |
| jaccard, no gravity | 0.368 | 0.406 | 0.404 | 0.402 | 0.239 |

- `thesis (CAC)`: eq. 3.8 with the fixed gravity. `thesis-noCAC`: the same formula with CAC set to 0.
- `ecc`: edge clustering coefficient, eq. 3.1. `jaccard`: intersection over union of the two neighbourhoods, each including the protein itself.
- `no gravity`: without the second extension.

Findings:

- CAC, computed from known complexes, biases the algorithm towards complexes it has seen and makes unseen ones hard to find.
- `ecc` or `jaccard` alone beats the combined weight of the thesis and needs only the network.
- The effect of the gravity extension depends on the network: a clear gain on BioGRID and Collins, little difference on Krogan, and a loss on Gavin with `jaccard`.
- Results vary considerably between the 5 splits, so differences of 0.01 to 0.02 mean little. The weights were compared and chosen on the same data; a firm conclusion needs a separate dataset.

### Seed condition and merging

The two places where the code differs from the thesis, compared separately (mean F over the five networks, all with the gravity extension):

| Variant | ecc | jaccard | thesis-noCAC |
|---|---|---|---|
| Code: *or* + keep the larger | 0.349 | 0.388 | 0.297 |
| Seeds changed to *and* | 0.337 | 0.371 | 0.293 |
| Merging changed to P∪Q | 0.345 | 0.384 | 0.299 |
| Thesis: *and* + P∪Q | 0.335 | 0.373 | 0.291 |

The seed condition mainly trades precision against recall:

| Edge weight | Seeds | Precision | Recall |
|---|---|---|---|
| ecc | or | 0.360 | 0.381 |
| ecc | and | 0.416 | 0.314 |
| jaccard | or | 0.404 | 0.415 |
| jaccard | and | 0.448 | 0.340 |

- The mean differences are smaller than the variation between splits, so all that can be said is that the thesis variant is not better. The original behaviour stays the default.
- Use `and` when precision matters more. Networks disagree: with `jaccard`, `and` is better on BioGRID (0.448 against 0.421) and worse on Collins (0.265 against 0.335).
- The two ways of merging hardly differ, so the program has no option for P∪Q; those rows come from a one-off experiment.
