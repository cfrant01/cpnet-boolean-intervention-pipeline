import argparse
import math
from itertools import product
from pathlib import Path


class CPNet:
    def __init__(self):
        self.variables = []
        self.domains = {}
        self.parents = {}
        self.tables = {}

    def add_variable(self, name, domain, parents, table):
        self.variables.append(name)
        self.domains[name] = domain
        self.parents[name] = parents
        self.tables[name] = table


def parse_cpnet_file(path):
    cpnet = CPNet()
    lines = [line.strip() for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()]
    variable_order = []
    parent_orders = {}
    tables = {}

    for line in lines:
        if line.startswith("VAR "):
            left, raw_domain = [part.strip() for part in line.split(":", 1)]
            _, name = left.split(maxsplit=1)
            domain = [value.strip() for value in raw_domain.split(",")]
            cpnet.add_variable(name, domain, [], {})
            variable_order.append(name)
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

        raise ValueError("Invalid CP-net file format.")

    for var in variable_order:
        cpnet.parents[var] = parent_orders.get(var, [])
        cpnet.tables[var] = tables.get(var, {})

    validate_cpnet(cpnet)
    return cpnet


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

    # This is the preferred target value selected by the CPT for each parent assignment.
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

    # When the control bit is active, the data bits are pushed toward the encoded target.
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

    # The control bit starts an update episode and turns off once the target is reached.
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

    def export_lines(self):
        lines = ["targets, factors"]

        for var in self.cpnet.variables:
            for bit_index in range(self.encoder.bits[var]):
                lines.append(f"{self.bit_node(var, bit_index)}, {self.data_bit_formula(var, bit_index)}")
            lines.append(f"{self.control_node(var)}, {self.control_formula(var)}")

        return lines

    def export_text(self):
        return "\n".join(self.export_lines()) + "\n"


def write_bnet_file(cpnet, output_path):
    Path(output_path).write_text(BNetExporter(cpnet).export_text(), encoding="utf-8")


def build_argument_parser():
    parser = argparse.ArgumentParser(
        description="Convert a deterministic multi-valued CP-net into a Boolean network."
    )
    parser.add_argument("input", nargs="?", default="input.cpnet", help="Input CP-net file.")
    parser.add_argument("-o", "--output", help="Output .bnet file. Defaults to <input>.bnet.")
    return parser


def main():
    args = build_argument_parser().parse_args()
    input_path = Path(args.input)
    output_path = Path(args.output) if args.output else input_path.with_suffix(".bnet")

    cpnet = parse_cpnet_file(input_path)
    write_bnet_file(cpnet, output_path)
    print(f"Wrote Boolean network to: {output_path}")


if __name__ == "__main__":
    main()
