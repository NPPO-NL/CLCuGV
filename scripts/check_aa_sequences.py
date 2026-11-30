#!/usr/bin/env python3
import argparse
import csv
import json
import re
import sys
def parse_mutation(mutation):
    """Parse an Augur amino-acid mutation such as S139N, M1V or R213*."""
    match = re.fullmatch(r"([A-Z*?-])(\d+)([A-Z*?-])", mutation)
    if not match:
        raise ValueError(f"Cannot parse amino-acid mutation: {mutation}")
    position = int(match.group(2))
    new_aa = match.group(3)
    return position, new_aa
def get_parent_map(tree_file):
    """Read the Newick tree and return the tree and parent relationships."""
    from Bio import Phylo
    tree = Phylo.read(tree_file, "newick")
    parent_map = {}
    def walk(parent):
        for child in parent.clades:
            parent_map[child] = parent
            walk(child)
    walk(tree.root)
    return tree, parent_map
def get_node_name(node):
    """Return the name of a tree node."""
    if node.name:
        return node.name
    return None
def reconstruct_sequences(data, tree):
    """Reconstruct complete amino-acid sequences from Augur translate output."""
    reference = data.get("reference", {})
    nodes = data.get("nodes", {})
    sequences = {}
    def apply_mutations(sequence, mutations):
        sequence = list(sequence)
        for mutation in mutations:
            position, new_aa = parse_mutation(mutation)
            index = position - 1
            if index < 0 or index >= len(sequence):
                raise ValueError(f"Mutation {mutation} is outside sequence (length={len(sequence)})")
            sequence[index] = new_aa
        return "".join(sequence)
    def reconstruct_node(node, parent_sequences):
        node_name = get_node_name(node)
        if node_name is None:
            raise ValueError("Tree contains an unnamed node. Run augur refine so that internal nodes have names.")
        node_data = nodes.get(node_name, {})
        aa_muts = node_data.get("aa_muts", {})
        if node == tree.root:
            current_sequences = {gene: seq for gene, seq in reference.items() if gene != "nuc"}
        else:
            current_sequences = dict(parent_sequences)
        for gene, mutations in aa_muts.items():
            if gene == "nuc":
                continue
            if gene not in current_sequences:
                raise ValueError(f"Gene '{gene}' in node '{node_name}' not found in reference sequences.")
            current_sequences[gene] = apply_mutations(current_sequences[gene], mutations)
        sequences[node_name] = current_sequences
        for child in node.clades:
            reconstruct_node(child, current_sequences)
    reconstruct_node(tree.root, None)
    return sequences
def check_sequences(sequences, output_file):
    """Check amino-acid sequences for start methionine, internal stops and terminal stop codon."""
    problems = []
    for sequence_name, genes in sequences.items():
        for gene, aa_sequence in genes.items():
            if not aa_sequence:
                continue
            ungapped = aa_sequence.replace("-", "")
            if not ungapped:
                continue
            ungapped_positions = []
            ungapped_position = 0
            for gapped_position, aa in enumerate(aa_sequence, start=1):
                if aa != "-":
                    ungapped_position += 1
                    ungapped_positions.append((ungapped_position, gapped_position, aa))
            if not ungapped_positions:
                continue
            first_ungapped_position, first_gapped_position, first_aa = ungapped_positions[0]
            if first_aa != "M":
                problems.append({
                    "sequence_name": sequence_name,
                    "cds": gene,
                    "position_ungapped": first_ungapped_position,
                    "position_gapped": first_gapped_position,
                    "problem": f"does not start with M (starts with {first_aa})",
                })
            for ungapped_position, gapped_position, aa in ungapped_positions[:-1]:
                if aa == "*":
                    problems.append({
                        "sequence_name": sequence_name,
                        "cds": gene,
                        "position_ungapped": ungapped_position,
                        "position_gapped": gapped_position,
                        "problem": "internal stop codon (*)",
                    })
            last_ungapped_position, last_gapped_position, last_aa = ungapped_positions[-1]
            if last_aa != "*":
                problems.append({
                    "sequence_name": sequence_name,
                    "cds": gene,
                    "position_ungapped": last_ungapped_position,
                    "position_gapped": last_gapped_position,
                    "problem": "does not end with stop codon (*)",
                })
    with open(output_file, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "sequence_name",
                "cds",
                "position_ungapped",
                "position_gapped",
                "problem",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(problems)
    return problems
def main():
    parser = argparse.ArgumentParser(
        description="Check amino-acid sequences generated by augur translate for missing start methionines, internal stop codons and missing terminal stop codons."
    )
    parser.add_argument(
        "--aa-node-data",
        required=True,
        help="Augur translate node-data JSON",
    )
    parser.add_argument(
        "--tree",
        required=True,
        help="Newick tree used by augur translate",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV containing detected problems",
    )
    args = parser.parse_args()
    with open(args.aa_node_data) as handle:
        data = json.load(handle)
    tree, parent_map = get_parent_map(args.tree)
    sequences = reconstruct_sequences(data, tree)
    problems = check_sequences(sequences, args.output)
    if problems:
        print(
            f"Found {len(problems)} amino-acid sequence problem(s).",
            file=sys.stderr,
        )
        for problem in problems:
            print(
                f"{problem['sequence_name']} | "
                f"{problem['cds']} | "
                f"ungapped position {problem['position_ungapped']} | "
                f"gapped position {problem['position_gapped']} | "
                f"{problem['problem']}",
                file=sys.stderr,
            )
    else:
        print(
            "No amino-acid sequence problems detected.",
            file=sys.stderr,
        )
if __name__ == "__main__":
    main()
