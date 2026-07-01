import networkx as nx
import random
import sys
import json
from itertools import product


class CPNetGenerator:
    def __init__(self, n=10, c=3, d=2, acyclic=True, seed=None):
        """
        n: number of variables
        c: max number of parents per variable
        d: domain size per variable (e.g. 2 -> {0,1}, 3 -> {0,1,2})
        acyclic: whether the dependency graph must be a DAG
        seed: RNG seed for reproducibility (None = random each run)
        """
        self.n = n
        self.c = c
        self.d = d
        self.acyclic = acyclic
        self.rng = random.Random(seed)
        self.graph = nx.DiGraph()
        self.graph.add_nodes_from(range(n))
        self.domains = {f"x{i+1}": list(range(d)) for i in range(n)}
        self.cpt = {}

    # -----------------------------
    # DAG or general graph control
    # -----------------------------
    def generate_structure(self):
        nodes = list(self.graph.nodes())
        self.rng.shuffle(nodes)

        for i, child in enumerate(nodes):
            possible_parents = nodes[:i] if self.acyclic else nodes
            possible_parents = [p for p in possible_parents if p != child]
            k = self.rng.randint(0, min(self.c, len(possible_parents)))
            parents = self.rng.sample(possible_parents, k) if k > 0 else []
            for p in parents:
                if self.graph.in_degree(child) < self.c:
                    self.graph.add_edge(p, child)

        # If NOT acyclic, randomly add extra edges (still respecting max indegree)
        if not self.acyclic:
            for u in self.graph.nodes():
                for v in self.graph.nodes():
                    if u != v and self.rng.random() < 0.2:
                        if self.graph.in_degree(v) < self.c and not self.graph.has_edge(u, v):
                            self.graph.add_edge(u, v)

    # -----------------------------
    # Generate CPTs
    # -----------------------------
    def generate_cpt(self):
        for node in self.graph.nodes():
            parents = list(self.graph.predecessors(node))
            self.cpt[node] = {}
            parent_domains = [self.domains[f"x{p+1}"] for p in parents]
            assignments = list(product(*parent_domains)) if parents else [()]

            domain = self.domains[f"x{node+1}"]

            for a in assignments:
                prefs = list(domain)
                self.rng.shuffle(prefs)
                self.cpt[node][a] = prefs

            # If there ARE parents, avoid degenerate CPTs
            # (i.e. every parent assignment yields the exact same ordering,
            # meaning the parents have no actual influence)
            if parents and len(assignments) > 1:
                orderings = set(tuple(p) for p in self.cpt[node].values())
                if len(orderings) == 1:
                    flip_idx = self.rng.randrange(len(assignments))
                    a = assignments[flip_idx]
                    current = self.cpt[node][a]
                    new_pref = list(current)
                    while tuple(new_pref) == tuple(current):
                        self.rng.shuffle(new_pref)
                    self.cpt[node][a] = new_pref

    # -----------------------------
    # Generate full CP-net
    # -----------------------------
    def generate(self):
        self.generate_structure()
        self.generate_cpt()

    # -----------------------------
    # Format condition string
    # -----------------------------
    def format_condition(self, parents, assignment):
        if not parents:
            return "TRUE"
        parts = [f"x{p+1}={val}" for p, val in zip(parents, assignment)]
        return ", ".join(parts)

    # -----------------------------
    # Format preference ordering string, e.g. "2 > 0 > 1"
    # -----------------------------
    def format_preference(self, pref):
        return " > ".join(str(v) for v in pref)

    # -----------------------------
    # Export in your format
    # -----------------------------
    def export(self, filename="cpnet.txt"):
        with open(filename, "w") as f:
            # VAR section
            for i in range(self.n):
                domain_str = ",".join(str(v) for v in self.domains[f"x{i+1}"])
                f.write(f"VAR x{i+1} : {domain_str}\n")
            f.write("\n")

            # PREF section
            for node in sorted(self.graph.nodes()):
                var = f"x{node+1}"
                parents = list(self.graph.predecessors(node))
                for assignment, pref in self.cpt[node].items():
                    cond = self.format_condition(parents, assignment)
                    f.write(f"PREF {var} : {cond} : {self.format_preference(pref)}\n")
                f.write("\n")


# -----------------------------
# Config loading
# -----------------------------
DEFAULT_CONFIG = {
    "n": 10,
    "c": 3,
    "d": 2,
    "acyclic": True,
    "seed": None,
    "output": "cpnet_output.txt"
}


def load_config(path):
    with open(path, "r") as f:
        user_config = json.load(f)

    config = DEFAULT_CONFIG.copy()
    config.update(user_config)
    return config


# -----------------------------
# Main
# -----------------------------
if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python cpnet_generator.py <config_file.json>")
        sys.exit(1)

    config_path = sys.argv[1]
    config = load_config(config_path)

    gen = CPNetGenerator(
        n=config["n"],
        c=config["c"],
        d=config["d"],
        acyclic=config["acyclic"],
        seed=config["seed"]
    )
    gen.generate()
    gen.export(config["output"])

    print(f"CP-net generated and saved to '{config['output']}'")
    print(f"Config used: {config}")