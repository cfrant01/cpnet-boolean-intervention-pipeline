#!/usr/bin/env python3
"""
Batch CP-net pipeline:

XML CP-net -> .cpnet -> .bnet -> intervention CSV + plot.

Example:
    python batch_cpnet_pipeline.py
"""

import argparse
import math
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from itertools import product
from pathlib import Path


VALUE_MAP = {
    "1": "0",
    "2": "1",
}


R_ANALYSIS_SCRIPT = r'''
suppressPackageStartupMessages(library(BoolNet))
suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 7) {
  stop("Usage: Rscript runner.R <network.bnet> <csv> <plot> <max_cp_vars> <method> <start_states> <network_name>")
}

file_path <- args[1]
csv_path <- args[2]
plot_path <- args[3]
max_cp_vars <- as.integer(args[4])
method <- args[5]
start_states <- as.integer(args[6])
network_name <- args[7]

net <- loadNetwork(file_path)
genes <- net$genes

if (is.null(genes)) {
  stop("Could not extract genes from network.")
}

data_genes <- genes[grepl("_b[0-9]+$", genes)]
cp_vars <- unique(sub("_b[0-9]+$", "", data_genes))

if (!is.na(max_cp_vars) && max_cp_vars == 0) {
  cp_vars <- character(0)
} else if (!is.na(max_cp_vars) && max_cp_vars > 0) {
  cp_vars <- head(cp_vars, max_cp_vars)
}

selected_genes <- data_genes[sub("_b[0-9]+$", "", data_genes) %in% cp_vars]

compute_attr <- function(n) {
  if (method == "exhaustive") {
    getAttractors(n, type = "synchronous", method = "exhaustive")
  } else if (method == "random") {
    fixed_count <- 0
    if (!is.null(n$fixed)) {
      fixed_count <- sum(n$fixed != -1)
    }
    active_genes <- max(0, length(n$genes) - fixed_count)
    possible_states <- 2 ^ active_genes

    if (is.na(start_states) || start_states <= 0) {
      start_states <- min(1000, possible_states)
    }

    effective_start_states <- min(start_states, possible_states)
    if (effective_start_states >= possible_states) {
      getAttractors(n, type = "synchronous", method = "exhaustive")
    } else {
      getAttractors(n, type = "synchronous", method = "random", startStates = effective_start_states)
    }
  } else {
    stop(paste("Unknown method:", method))
  }
}

results <- data.frame(
  setting = character(),
  cp_variable = character(),
  gene = character(),
  fixed_value = character(),
  num_attractors = numeric(),
  stringsAsFactors = FALSE
)

baseline <- compute_attr(net)
results <- rbind(
  results,
  data.frame(
    setting = "baseline",
    cp_variable = "",
    gene = "",
    fixed_value = "",
    num_attractors = length(baseline$attractors),
    stringsAsFactors = FALSE
  )
)

for (g in selected_genes) {
  cp_var <- sub("_b[0-9]+$", "", g)

  for (val in c(0, 1)) {
    label <- paste0(g, "=", val)
    net_fixed <- fixGenes(net, g, val)
    attr_fixed <- compute_attr(net_fixed)

    results <- rbind(
      results,
      data.frame(
        setting = label,
        cp_variable = cp_var,
        gene = g,
        fixed_value = as.character(val),
        num_attractors = length(attr_fixed$attractors),
        stringsAsFactors = FALSE
      )
    )
  }
}

write.csv(results, csv_path, row.names = FALSE)

p <- ggplot(results, aes(x = setting, y = num_attractors)) +
  geom_bar(stat = "identity") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = paste("CP-net Intervention Analysis:", network_name),
    x = "Intervention (fixed variable)",
    y = "Number of attractors"
  )

ggsave(plot_path, p, width = 7, height = 7)

cat("Network:", file_path, "\n")
cat("Genes:", length(genes), "\n")
cat("Data genes selected:", length(selected_genes), "\n")
cat("CSV:", csv_path, "\n")
cat("Plot:", plot_path, "\n")
'''


class CPNet:
    def __init__(self):
        self.variables = []
        self.domains = {}
        self.parents = {}
        self.tables = {}

    def add_variable(self, name, domain):
        self.variables.append(name)
        self.domains[name] = domain
        self.parents[name] = []
        self.tables[name] = {}


def safe_stem(path):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", path.stem)


def convert_condition(condition):
    match = re.match(r"(\w+)\s*=\s*(\d+)", condition)
    if not match:
        raise ValueError(f"Cannot parse condition: {condition}")

    var = match.group(1)
    value = match.group(2)
    return f"{var}={VALUE_MAP[value]}"


def convert_preference(pref):
    better, worse = pref.split(":")
    return f"{VALUE_MAP[better.strip()]} > {VALUE_MAP[worse.strip()]}"


def xml_to_cpnet(xml_path, output_path):
    tree = ET.parse(xml_path)
    root = tree.getroot()
    lines = []

    for var in root.findall("PREFERENCE-VARIABLE"):
        name = var.find("VARIABLE-NAME").text.strip()
        lines.append(f"VAR {name} : 0,1")

    lines.append("")

    for stmt in root.findall("PREFERENCE-STATEMENT"):
        target = stmt.find("PREFERENCE-VARIABLE").text.strip()
        pref = stmt.find("PREFERENCE").text.strip()
        conditions = [convert_condition(cond.text.strip()) for cond in stmt.findall("CONDITION")]
        condition_text = ", ".join(conditions) if conditions else "TRUE"
        lines.append(f"PREF {target} : {condition_text} : {convert_preference(pref)}")

    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_condition(text):
    if text == "TRUE":
        return [], []

    parents = []
    values = []
    for assignment in text.split(","):
        name, value = assignment.strip().split("=", 1)
        parents.append(name.strip())
        values.append(value.strip())
    return parents, values


def parse_cpnet_file(path):
    cpnet = CPNet()
    parent_orders = {}
    tables = {}

    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]

    for line in lines:
        if line.startswith("VAR "):
            left, raw_domain = [part.strip() for part in line.split(":", 1)]
            _, name = left.split(maxsplit=1)
            cpnet.add_variable(name, [value.strip() for value in raw_domain.split(",")])
            continue

        if line.startswith("PREF "):
            _, rest = line.split("PREF ", 1)
            var, condition_text, preference_text = [part.strip() for part in rest.split(":", 2)]

            if var not in cpnet.domains:
                raise ValueError(f"Unknown variable {var}.")

            parents, parent_values = parse_condition(condition_text)
            preferred_value = preference_text.split(">", 1)[0].strip()

            if var not in parent_orders:
                parent_orders[var] = parents
            elif parent_orders[var] != parents:
                raise ValueError(f"Inconsistent parent order for {var}.")

            tables.setdefault(var, {})[tuple(parent_values)] = preferred_value
            continue

        raise ValueError(f"Invalid CP-net line: {line}")

    for var in cpnet.variables:
        cpnet.parents[var] = parent_orders.get(var, [])
        cpnet.tables[var] = tables.get(var, {})

    validate_cpnet(cpnet)
    return cpnet


def validate_cpnet(cpnet):
    for var in cpnet.variables:
        domain = cpnet.domains[var]
        parents = cpnet.parents[var]
        table = cpnet.tables[var]

        if not domain:
            raise ValueError(f"Empty domain for {var}.")

        for parent in parents:
            if parent not in cpnet.domains:
                raise ValueError(f"Unknown parent {parent} for {var}.")

        expected_rows = set(product(*(cpnet.domains[parent] for parent in parents)))
        actual_rows = set(table)
        if expected_rows != actual_rows:
            raise ValueError(f"Incomplete CPT for {var}.")

        for value in table.values():
            if value not in domain:
                raise ValueError(f"Invalid CPT value for {var}.")


class Encoder:
    def __init__(self, cpnet):
        self.bits = {}
        self.encodings = {}

        for var in cpnet.variables:
            domain = cpnet.domains[var]
            bit_count = max(1, math.ceil(math.log2(len(domain))))
            self.bits[var] = bit_count
            self.encodings[var] = {
                value: tuple((index >> offset) & 1 for offset in range(bit_count))
                for index, value in enumerate(domain)
            }


class BNetExporter:
    def __init__(self, cpnet):
        self.cpnet = cpnet
        self.encoder = Encoder(cpnet)

    def bit_node(self, var, bit_index):
        return f"{var}_b{bit_index}"

    def control_node(self, var):
        return f"{var}_c"

    def wrap(self, expr):
        if expr in {"TRUE", "FALSE"}:
            return expr
        if all(char.isalnum() or char in {"_", "!"} for char in expr):
            return expr
        return f"({expr})"

    def negate(self, expr):
        if expr == "TRUE":
            return "FALSE"
        if expr == "FALSE":
            return "TRUE"
        if expr.startswith("!") and all(char.isalnum() or char in {"_", "!"} for char in expr):
            return expr[1:]
        return f"!{self.wrap(expr)}"

    def conj(self, terms):
        terms = [term for term in terms if term != "TRUE"]
        if "FALSE" in terms:
            return "FALSE"
        if not terms:
            return "TRUE"
        return " & ".join(self.wrap(term) for term in terms)

    def disj(self, terms):
        terms = [term for term in terms if term != "FALSE"]
        if "TRUE" in terms:
            return "TRUE"
        if not terms:
            return "FALSE"
        return " | ".join(self.wrap(term) for term in terms)

    def equals_value_expr(self, var, value):
        bits = self.encoder.encodings[var][value]
        return self.conj(
            self.bit_node(var, bit_index) if bit else f"!{self.bit_node(var, bit_index)}"
            for bit_index, bit in enumerate(bits)
        )

    def valid_value_expr(self, var):
        if len(self.cpnet.domains[var]) == 2 ** self.encoder.bits[var]:
            return "TRUE"
        return self.disj(self.equals_value_expr(var, value) for value in self.cpnet.domains[var])

    def parent_assignment_expr(self, var, parent_values):
        return self.conj(
            self.equals_value_expr(parent, value)
            for parent, value in zip(self.cpnet.parents[var], parent_values)
        )

    def parents_valid_expr(self, var):
        return self.conj(self.valid_value_expr(parent) for parent in self.cpnet.parents[var])

    def others_zero_expr(self, var):
        return self.conj(
            f"!{self.control_node(other)}"
            for other in self.cpnet.variables
            if other != var
        )

    def target_bit_expr(self, var, bit_index):
        return self.disj(
            self.parent_assignment_expr(var, parent_values)
            for parent_values, target_value in self.cpnet.tables[var].items()
            if self.encoder.encodings[var][target_value][bit_index] == 1
        )

    def target_match_expr(self, var):
        return self.disj(
            self.conj([
                self.parent_assignment_expr(var, parent_values),
                self.equals_value_expr(var, target_value),
            ])
            for parent_values, target_value in self.cpnet.tables[var].items()
        )

    def data_bit_formula(self, var, bit_index):
        control = self.control_node(var)
        node = self.bit_node(var, bit_index)
        parents_valid = self.parents_valid_expr(var)
        target_bit = self.target_bit_expr(var, bit_index)

        inactive_guard = f"!{control}"
        if parents_valid != "TRUE":
            inactive_guard = self.disj([inactive_guard, self.negate(parents_valid)])

        keep_current = self.conj([node, inactive_guard])
        update_terms = [control, target_bit]
        if parents_valid != "TRUE":
            update_terms.insert(1, parents_valid)

        return self.disj([keep_current, self.conj(update_terms)])

    def control_formula(self, var):
        control = self.control_node(var)
        parents_valid = self.parents_valid_expr(var)
        activation_window = self.others_zero_expr(var)

        if parents_valid != "TRUE":
            activation_window = self.conj([activation_window, parents_valid])

        return self.conj([
            self.negate(self.target_match_expr(var)),
            self.disj([control, activation_window]),
        ])

    def export_text(self):
        lines = ["targets, factors"]
        for var in self.cpnet.variables:
            for bit_index in range(self.encoder.bits[var]):
                lines.append(f"{self.bit_node(var, bit_index)}, {self.data_bit_formula(var, bit_index)}")
            lines.append(f"{self.control_node(var)}, {self.control_formula(var)}")
        return "\n".join(lines) + "\n"


def cpnet_to_bnet(cpnet_path, bnet_path):
    cpnet = parse_cpnet_file(cpnet_path)
    bnet_path.write_text(BNetExporter(cpnet).export_text(), encoding="utf-8")


def ensure_output_dirs(output_dir):
    paths = {
        "cpnets": output_dir / "cpnets",
        "bnets": output_dir / "bnets",
        "results": output_dir / "results",
        "plots": output_dir / "plots",
        "logs": output_dir / "logs",
        "tools": output_dir / "_tools",
    }
    for path in paths.values():
        path.mkdir(parents=True, exist_ok=True)
    return paths


def run_intervention(
    rscript,
    runner_path,
    bnet_path,
    csv_path,
    plot_path,
    log_path,
    max_vars,
    method,
    start_states,
    network_name,
    timeout_seconds,
):
    command = [
        rscript,
        str(runner_path),
        str(bnet_path),
        str(csv_path),
        str(plot_path),
        str(max_vars),
        method,
        str(start_states),
        network_name,
    ]

    try:
        process = subprocess.Popen(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    except FileNotFoundError as exc:
        raise RuntimeError(
            f"Could not find Rscript command '{rscript}'. Install R or pass the full path with --rscript."
        ) from exc

    try:
        stdout, stderr = process.communicate(timeout=timeout_seconds if timeout_seconds and timeout_seconds > 0 else None)
        returncode = process.returncode
    except subprocess.TimeoutExpired as exc:
        process.kill()
        stdout, stderr = process.communicate()
        if sys.platform.startswith("win"):
            subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"], capture_output=True, text=True)
        log_path.write_text(
            "COMMAND\n"
            + " ".join(command)
            + f"\n\nTIMED OUT after {timeout_seconds} seconds\n\nSTDOUT\n"
            + (stdout or "")
            + "\n\nSTDERR\n"
            + (stderr or ""),
            encoding="utf-8",
        )
        raise RuntimeError(f"R analysis timed out after {timeout_seconds} seconds for {bnet_path}. See {log_path}") from exc

    log_path.write_text(
        "COMMAND\n"
        + " ".join(command)
        + "\n\nSTDOUT\n"
        + stdout
        + "\n\nSTDERR\n"
        + stderr,
        encoding="utf-8",
    )

    if returncode != 0:
        raise RuntimeError(f"R analysis failed for {bnet_path}. See {log_path}")


def natural_key(path):
    return [
        int(part) if part.isdigit() else part.lower()
        for part in re.split(r"(\d+)", path.name)
    ]


def discover_xml_files(input_dir):
    return sorted((path for path in input_dir.glob("*.xml") if path.is_file()), key=natural_key)


def resolve_rscript(rscript):
    direct_path = Path(rscript)
    if direct_path.exists():
        return str(direct_path)

    found = shutil.which(rscript)
    if found:
        return found

    program_files = [
        Path("C:/Program Files/R"),
        Path("C:/Program Files (x86)/R"),
    ]

    candidates = []
    for root in program_files:
        if root.exists():
            candidates.extend(root.glob("R-*/bin/Rscript.exe"))

    if candidates:
        return str(sorted(candidates)[-1])

    return None


def build_parser():
    parser = argparse.ArgumentParser(
        description="Convert a folder of CP-net XML files to .cpnet/.bnet and produce intervention plots."
    )
    parser.add_argument(
        "xml_dir",
        nargs="?",
        default="xmlToCpFormat/reference_cpnets",
        help="Folder containing .xml CP-net files.",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="pipeline_outputs",
        help="Folder where generated .cpnet, .bnet, CSV, plots, and logs are written.",
    )
    parser.add_argument(
        "--max-intervention-vars",
        type=int,
        default=10,
        help="How many CP-net variables to intervene on per network. Use 0 for baseline only, -1 for all.",
    )
    parser.add_argument(
        "--method",
        choices=["exhaustive", "random"],
        default="random",
        help="Attractor method used by BoolNet for baseline and interventions.",
    )
    parser.add_argument(
        "--start-states",
        type=int,
        default=500,
        help="Number of random start states when --method random is used.",
    )
    parser.add_argument(
        "--rscript",
        default="Rscript",
        help="Path to Rscript if auto-detection does not find it.",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Process only the first N XML files after natural sorting. Useful for testing.",
    )
    parser.add_argument(
        "--analysis-timeout",
        type=int,
        default=300,
        help="Maximum seconds allowed for each network's R analysis. Use 0 for no timeout.",
    )
    parser.add_argument(
        "--plot-format",
        choices=["pdf", "png"],
        default="pdf",
        help="Plot file format. Defaults to pdf to match Rplots.pdf.",
    )
    return parser


def main():
    args = build_parser().parse_args()
    input_dir = Path(args.xml_dir)
    output_dir = Path(args.output_dir)

    if not input_dir.exists():
        raise SystemExit(f"XML folder does not exist: {input_dir}")

    xml_files = discover_xml_files(input_dir)
    if args.limit is not None:
        xml_files = xml_files[:args.limit]

    if not xml_files:
        raise SystemExit(f"No .xml files found in: {input_dir}")

    rscript = resolve_rscript(args.rscript)
    if rscript is None:
        raise SystemExit(
            f"Could not find Rscript command '{args.rscript}'. "
            "Install R, add Rscript to PATH, or pass the full path with --rscript."
        )

    paths = ensure_output_dirs(output_dir)
    runner_path = paths["tools"] / "intervention_runner.R"
    runner_path.write_text(R_ANALYSIS_SCRIPT, encoding="utf-8")

    print(f"Found {len(xml_files)} XML file(s) in {input_dir}")
    print(f"Writing outputs under {output_dir}")
    print(f"Intervention limit: {args.max_intervention_vars} CP-net variable(s)")
    print(f"Attractor method: {args.method}")
    print(f"Rscript: {rscript}")

    failures = []

    for index, xml_path in enumerate(xml_files, start=1):
        name = safe_stem(xml_path)
        cpnet_path = paths["cpnets"] / f"{name}.cpnet"
        bnet_path = paths["bnets"] / f"{name}.bnet"
        csv_path = paths["results"] / f"{name}_interventions.csv"
        plot_path = paths["plots"] / f"{name}_interventions.{args.plot_format}"
        log_path = paths["logs"] / f"{name}.log"

        print(f"[{index}/{len(xml_files)}] {xml_path.name}")

        try:
            xml_to_cpnet(xml_path, cpnet_path)
            cpnet_to_bnet(cpnet_path, bnet_path)
            run_intervention(
                rscript,
                runner_path,
                bnet_path,
                csv_path,
                plot_path,
                log_path,
                args.max_intervention_vars,
                args.method,
                args.start_states,
                name,
                args.analysis_timeout,
            )
            print(f"  plot: {plot_path}")
        except Exception as exc:
            failures.append((xml_path, exc))
            print(f"  FAILED: {exc}", file=sys.stderr)

    if failures:
        print("\nFailures:")
        for xml_path, exc in failures:
            print(f"  {xml_path}: {exc}")
        print("\nCompleted remaining files where possible. Check logs for failed networks.")
        return

    print("\nDone.")


if __name__ == "__main__":
    main()
