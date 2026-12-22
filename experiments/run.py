"""Compare edge weights for PGSE, scoring only held-out MIPS complexes.

Usage: make && experiments/fetch_data.sh && python3 experiments/run.py [network ...]

Each split halves MIPS: one half tunes the thresholds (and provides CAC for the
thesis weight), the other is used only for scoring. Complexes that share at
least 2 proteins always stay in the same half.
"""
import argparse
import collections
import concurrent.futures
import glob
import gzip
import itertools
import os
import random
import subprocess

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "build", "experiments")
PGSE = os.path.join(ROOT, "build", "pgse")
NETWORKS = {
    "krogan2006_core": "krogan2006_core.txt",
    "krogan2006_extended": "krogan2006_extended.txt",
    "gavin2006": "gavin2006_socioaffinities_rescaled.txt",
    "collins2007": "collins2007.txt",
    "biogrid": "biogrid_yeast_physical_unweighted.txt",
}
TIN = "0.02 0.05 0.1 0.15 0.2 0.25 0.3 0.35 0.4 0.45 0.5 0.6 0.7".split()
TOUT = "0.01 0.03 0.06 0.1 0.15 0.2 0.3".split()
NO_GRAVITY = "99"  # unreachable, so the second extension adds nothing
SPLITS = 5
MATCH = 0.2  # minimum overlap score (OS) for a match


def read_complexes(path):
    with open(path) as f:
        return [c for c in (frozenset(line.split()) for line in f) if len(c) >= 3]


def read_edges(path):
    edges = set()
    with open(path) as f:
        for line in f:
            a, b = line.split()[:2]
            if a != b:
                edges.add((min(a, b), max(a, b)))
    edges = sorted(edges)
    random.Random(1).shuffle(edges)
    return edges


def read_expression():
    """Protein -> normalized 36-point expression; a dot product is the Pearson correlation."""
    orf, in_table = {}, False
    with gzip.open(os.path.join(DATA, "GPL90.annot.gz"), "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            fields = line.rstrip("\n").split("\t")
            if in_table and len(fields) > 11 and fields[11]:
                orf[fields[0]] = fields[11].strip()
    expression = {}
    with gzip.open(os.path.join(DATA, "GSE3431.txt.gz"), "rt") as f:
        for line in f:
            fields = line.rstrip().split("\t")
            name = orf.get(fields[0].strip('"'))
            if not fields[0].endswith('_at"') or not name:
                continue
            v = np.array([float(x or "nan") for x in fields[1:]])
            v -= v.mean()
            norm = np.sqrt((v ** 2).sum())
            if norm > 0:
                expression[name] = v / norm
    return expression


class Weights:
    def __init__(self, edges, expression):
        self.edges = edges
        self.nb = collections.defaultdict(set)
        for a, b in edges:
            self.nb[a].add(b)
            self.nb[b].add(a)
        self.ecc = {(a, b): len(self.nb[a] & self.nb[b]) / min(len(self.nb[a]), len(self.nb[b]))
                    for a, b in edges}
        self.pcc = {(a, b): float(expression[a] @ expression[b])
                    if a in expression and b in expression else 0.0 for a, b in edges}

    def jaccard(self):
        closed = {p: n | {p} for p, n in self.nb.items()}
        return {(a, b): len(closed[a] & closed[b]) / len(closed[a] | closed[b]) for a, b in self.edges}

    def cac(self, complexes):
        """Connected affinity coefficient, thesis eq. 3.6."""
        total = collections.defaultdict(float)
        for c in complexes:
            pairs = [p for p in itertools.combinations(sorted(c), 2) if p[1] in self.nb.get(p[0], ())]
            for p in pairs:
                total[p] += len(c) / len(pairs)
        return total

    def thesis(self, complexes=()):
        """Central connected affinity, thesis eq. 3.8; CAC is 0 without known complexes."""
        cac = self.cac(complexes)
        return {e: 0.4 * self.ecc[e] * self.pcc[e] + 0.3 * cac.get(e, 0.0) + 0.3 for e in self.edges}


def split_reference(reference, seed):
    parent = list(range(len(reference)))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for i, j in itertools.combinations(range(len(reference)), 2):
        if len(reference[i] & reference[j]) >= 2:
            parent[find(i)] = find(j)
    groups = collections.defaultdict(list)
    for i in range(len(reference)):
        groups[find(i)].append(i)
    groups = list(groups.values())
    random.Random(seed).shuffle(groups)
    tune, test = [], []
    for g in sorted(groups, key=len, reverse=True):
        (tune if len(tune) <= len(test) else test).extend(g)
    return (test, tune) if seed % 2 else (tune, test)


def match_matrix(predicted, reference):
    """Boolean [predicted, reference] matrix: does OS (thesis eq. 3.16) reach MATCH?"""
    members = collections.defaultdict(list)
    for j, r in enumerate(reference):
        for p in r:
            members[p].append(j)
    shared = np.zeros((len(predicted), len(reference)))
    for i, c in enumerate(predicted):
        for p in c:
            for j in members.get(p, ()):
                shared[i, j] += 1
    if not predicted:
        return shared.astype(bool)
    sizes = np.outer([len(c) for c in predicted], [len(r) for r in reference])
    return shared ** 2 / sizes >= MATCH


def score(matches, target, other):
    """Return F, precision and recall.

    Recall counts matched reference complexes, so similar predictions are not counted twice.
    Predictions that match only the other half count as neither right nor wrong.
    """
    if not len(matches):
        return 0.0, 0.0, 0.0
    hit = matches[:, target].any(1)
    counted = ~(matches[:, other].any(1) & ~hit)
    precision = hit.sum() / max(1, counted.sum())
    recall = matches[:, target].any(0).mean()
    f = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return f, precision, recall


def run_pgse(job):
    network, prefix, tin, seeds = job
    subprocess.run([PGSE, network, prefix, tin, ",".join(TOUT + [NO_GRAVITY]), seeds], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("networks", nargs="*", metavar="network", help="default: all of " + " ".join(NETWORKS))
    parser.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    parser.add_argument("--seeds", choices=("or", "and"), default="or",
                        help="seeds need a high degree or/and a high weight (default: or)")
    args = parser.parse_args()
    unknown = set(args.networks) - set(NETWORKS)
    if unknown:
        parser.error("unknown networks: " + " ".join(sorted(unknown)))
    if not os.path.exists(PGSE):
        parser.error("run make first")

    reference = read_complexes(os.path.join(DATA, "gold", "gold_standard", "mips_3_100.txt"))
    expression = read_expression()
    splits = [split_reference(reference, s) for s in range(SPLITS)]
    for network in args.networks or NETWORKS:
        w = Weights(read_edges(os.path.join(DATA, "networks", "datasets", NETWORKS[network])), expression)
        weights = {"thesis-noCAC": w.thesis(), "ecc": w.ecc, "jaccard": w.jaccard()}
        for s, (tune, _) in enumerate(splits):
            weights[f"thesis-{s}"] = w.thesis([reference[i] for i in tune])

        folder = os.path.join(OUT, network)
        os.makedirs(folder, exist_ok=True)
        for old in glob.glob(os.path.join(glob.escape(folder), "*.txt")):
            os.remove(old)
        jobs = []
        for name, weight in weights.items():
            path = os.path.join(folder, name + ".net")
            with open(path, "w") as f:
                f.writelines(f"{a} {b} {weight[a, b]:.6f}\n" for a, b in w.edges)
            jobs += [(path, os.path.join(folder, name), tin, args.seeds) for tin in TIN]
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            list(pool.map(run_pgse, jobs))

        def load(name, touts):
            return {(i, o): match_matrix(read_complexes(os.path.join(folder, f"{name}_{i}_{o}.txt")), reference)
                    for i in TIN for o in touts}

        rows = [("thesis (CAC)", [f"thesis-{s}" for s in range(SPLITS)], TOUT)]
        for name in ("thesis-noCAC", "ecc", "jaccard"):
            rows.append((name, [name], TOUT))
            rows.append((name + ", no gravity", [name], [NO_GRAVITY]))
        for label, names, touts in rows:
            loaded = [load(name, touts) for name in names]
            results = []
            for s, (tune, test) in enumerate(splits):
                candidates = loaded[s % len(loaded)]
                best = max(candidates, key=lambda t: score(candidates[t], tune, test)[0])
                results.append(score(candidates[best], test, tune))
            f, precision, recall = np.mean(results, axis=0)
            print(f"{network:20s} {label:26s} F={f:.3f} P={precision:.3f} R={recall:.3f}  "
                  + " ".join(f"{r[0]:.3f}" for r in results), flush=True)


if __name__ == "__main__":
    main()
