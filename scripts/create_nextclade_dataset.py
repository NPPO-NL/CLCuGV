#!/usr/bin/env python3

import os
import json
import argparse
import logging

from Bio import SeqIO


# ============================================================
# LOGGING
# ============================================================

def setup_logging():
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s"
    )


# ============================================================
# ARGUMENTS
# ============================================================

def parse_arguments():

    parser = argparse.ArgumentParser(
        description=(
            "Create a Nextclade dataset from a GenBank reference "
            "and optionally an Auspice JSON tree."
        )
    )

    parser.add_argument(
        "--reference",
        required=True,
        help="Reference GenBank file"
    )

    parser.add_argument(
        "--tree",
        required=False,
        default=None,
        help="Optional Auspice JSON tree"
    )

    parser.add_argument(
        "--output-pathogen",
        required=True,
        help="Output pathogen.json"
    )

    parser.add_argument(
        "--output-reference",
        required=True,
        help="Output reference.fasta"
    )

    parser.add_argument(
        "--output-gff",
        required=True,
        help="Output reference.gff"
    )

    parser.add_argument(
        "--output-tree",
        required=False,
        default=None,
        help="Output tree.json; required only when --tree is provided"
    )

    args = parser.parse_args()

    # --------------------------------------------------------
    # Validate tree arguments
    # --------------------------------------------------------

    if args.tree and not args.output_tree:
        parser.error(
            "--output-tree is required when --tree is provided"
        )

    if args.output_tree and not args.tree:
        parser.error(
            "--tree is required when --output-tree is provided"
        )

    return args


# ============================================================
# FILESYSTEM
# ============================================================

def ensure_directory(filename):

    directory = os.path.dirname(
        os.path.abspath(filename)
    )

    os.makedirs(
        directory,
        exist_ok=True
    )


# ============================================================
# REFERENCE
# ============================================================

def get_reference_record(reference_file):

    logging.info(
        "Reading reference GenBank: %s",
        reference_file
    )

    return SeqIO.read(
        reference_file,
        "genbank"
    )


def get_reference_accession(record):

    # Usually BioPython record.id contains the accession
    if record.id:
        return record.id

    # Fallback to GenBank annotations
    if record.annotations.get("accessions"):

        accession = record.annotations["accessions"][0]

        version = record.annotations.get(
            "sequence_version"
        )

        if version:
            return f"{accession}.{version}"

        return accession

    return "reference"


def get_reference_name(record):

    organism = record.annotations.get(
        "organism",
        ""
    )

    if organism:
        return organism

    description = record.description or ""

    if description:
        return description.split(",")[0].strip()

    return "Reference"


# ============================================================
# REFERENCE FASTA
# ============================================================

def write_reference_fasta(
    record,
    output_file
):

    ensure_directory(
        output_file
    )

    reference_id = get_reference_accession(
        record
    )

    sequence = str(
        record.seq
    ).upper()

    with open(
        output_file,
        "w"
    ) as handle:

        handle.write(
            f">{reference_id}\n"
        )

        for start in range(
            0,
            len(sequence),
            80
        ):

            handle.write(
                sequence[
                    start:start + 80
                ] + "\n"
            )

    logging.info(
        "Reference FASTA created: %s",
        output_file
    )


# ============================================================
# GFF
# ============================================================

def escape_gff_value(value):

    value = str(
        value
    )

    value = value.replace(
        "%",
        "%25"
    )

    value = value.replace(
        ";",
        "%3B"
    )

    value = value.replace(
        "=",
        "%3D"
    )

    value = value.replace(
        "\t",
        "%09"
    )

    value = value.replace(
        "\n",
        "%0A"
    )

    return value


def format_gff_attributes(attributes):

    result = []

    for key, value in attributes.items():

        if value is None:
            continue

        if value == "":
            continue

        result.append(
            f"{key}={escape_gff_value(value)}"
        )

    return ";".join(
        result
    )


def get_qualifier(
    feature,
    name
):

    values = feature.qualifiers.get(
        name,
        []
    )

    if values:
        return values[0]

    return ""


def get_cds_name(
    feature,
    index
):

    # Preferred names
    for qualifier in [
        "gene",
        "label",
        "Name",
        "locus_tag"
    ]:

        value = get_qualifier(
            feature,
            qualifier
        )

        if value:
            return value

    # Fallback to product
    product = get_qualifier(
        feature,
        "product"
    )

    if product:
        return product

    return f"CDS{index}"


def write_reference_gff(
    record,
    output_file
):

    ensure_directory(
        output_file
    )

    reference_id = get_reference_accession(
        record
    )

    sequence_length = len(
        record.seq
    )

    lines = [
        "##gff-version 3",
        (
            f"##sequence-region\t"
            f"{reference_id}\t"
            f"1\t"
            f"{sequence_length}"
        )
    ]

    # --------------------------------------------------------
    # Region
    # --------------------------------------------------------

    region_attributes = {
        "ID": (
            f"{reference_id}:"
            f"1..{sequence_length}"
        )
    }

    organism = record.annotations.get(
        "organism",
        ""
    )

    if organism:
        region_attributes["Name"] = organism

    lines.append(
        "\t".join(
            [
                reference_id,
                "GenBank",
                "region",
                "1",
                str(sequence_length),
                ".",
                "+",
                ".",
                format_gff_attributes(
                    region_attributes
                )
            ]
        )
    )

    # --------------------------------------------------------
    # CDS
    # --------------------------------------------------------

    cds_index = 0

    for feature in record.features:

        if (
            feature.type != "CDS"
            or feature.location is None
        ):
            continue

        cds_index += 1

        start = (
            int(
                feature.location.start
            ) + 1
        )

        end = int(
            feature.location.end
        )

        strand = "+"

        if feature.location.strand == -1:
            strand = "-"

        elif feature.location.strand == 0:
            strand = "."

        name = get_cds_name(
            feature,
            cds_index
        )

        product = get_qualifier(
            feature,
            "product"
        )

        protein_id = get_qualifier(
            feature,
            "protein_id"
        )

        attributes = {
            "Name": name,
            "gbkey": "Prot"
        }

        if protein_id:
            attributes[
                "protein_id"
            ] = protein_id

        if product:
            attributes[
                "product"
            ] = product

        attributes["ID"] = (
            f"id-{name}:"
            f"{start}..{end}"
        )

        lines.append(
            "\t".join(
                [
                    reference_id,
                    "GenBank",
                    "CDS",
                    str(start),
                    str(end),
                    ".",
                    strand,
                    "0",
                    format_gff_attributes(
                        attributes
                    )
                ]
            )
        )

    with open(
        output_file,
        "w"
    ) as handle:

        handle.write(
            "\n".join(lines)
            + "\n"
        )

    logging.info(
        "Reference GFF created with %s CDS features: %s",
        cds_index,
        output_file
    )


# ============================================================
# INTERNAL STOP CODONS
# ============================================================

def find_internal_stop_codons(record):

    ignored_stop_codons = []

    sequence = record.seq

    for feature in record.features:

        if (
            feature.type != "CDS"
            or feature.location is None
        ):
            continue

        try:

            cds_sequence = feature.location.extract(
                sequence
            )

        except Exception:

            logging.warning(
                "Could not extract CDS at %s",
                feature.location
            )

            continue

        if len(cds_sequence) < 3:
            continue

        cds_name = get_cds_name(
            feature,
            0
        )

        try:

            translation = cds_sequence.translate(
                to_stop=False
            )

        except Exception:

            continue

        for codon_index, amino_acid in enumerate(
            translation
        ):

            if amino_acid != "*":
                continue

            # Ignore terminal stop codon
            if codon_index == len(
                translation
            ) - 1:

                continue

            ignored_stop_codons.append(
                {
                    "codon": codon_index,
                    "cdsName": cds_name
                }
            )

    return ignored_stop_codons


# ============================================================
# PATHOGEN JSON
# ============================================================

def create_pathogen_json(
    record,
    output_file,
    output_reference,
    output_gff,
    output_tree=None
):

    ensure_directory(
        output_file
    )

    reference_id = get_reference_accession(
        record
    )

    reference_name = get_reference_name(
        record
    )

    ignored_stop_codons = (
        find_internal_stop_codons(
            record
        )
    )

    # --------------------------------------------------------
    # Base pathogen configuration
    # --------------------------------------------------------

    pathogen = {

        "schemaVersion": "3.0.0",

        "files": {

            "reference": os.path.basename(
                output_reference
            ),

            "pathogenJson": os.path.basename(
                output_file
            ),

            "genomeAnnotation": os.path.basename(
                output_gff
            )
        },

        "attributes": {

            "name": reference_name,

            "reference name": reference_name,

            "reference accession": reference_id
        },

        "qc": {

            "schemaVersion": "1.2.0",

            "missingData": {
                "enabled": True,
                "missingDataThreshold": 1,
                "scoreBias": 1,
                "scoreWeight": 100
            },

            "snpClusters": {
                "enabled": True,
                "windowSize": 100,
                "clusterCutOff": 6,
                "scoreWeight": 50
            },

            "mixedSites": {
                "enabled": True,
                "mixedSitesThreshold": 1,
                "scoreWeight": 50
            },

            "frameShifts": {
                "enabled": True,
                "scoreWeight": 100
            },

            "stopCodons": {
                "enabled": True,
                "scoreWeight": 100
            }
        }
    }

    # --------------------------------------------------------
    # Add tree information when supplied
    # --------------------------------------------------------

    if output_tree:

        pathogen["files"]["treeJson"] = (
            os.path.basename(
                output_tree
            )
        )

    # --------------------------------------------------------
    # Internal stop codons
    #
    # Only add this section when there are actual internal
    # stop codons.
    # --------------------------------------------------------

    if ignored_stop_codons:

        pathogen["qc"]["stopCodons"][
            "ignored"
        ] = ignored_stop_codons

        logging.warning(
            "Found %s internal stop codons",
            len(
                ignored_stop_codons
            )
        )

    # --------------------------------------------------------
    # Write pathogen.json
    # --------------------------------------------------------

    with open(
        output_file,
        "w"
    ) as handle:

        json.dump(
            pathogen,
            handle,
            indent=2,
            ensure_ascii=False
        )

        handle.write(
            "\n"
        )

    logging.info(
        "Pathogen JSON created: %s",
        output_file
    )


# ============================================================
# TREE
# ============================================================

def copy_tree(
    input_tree,
    output_tree
):

    ensure_directory(
        output_tree
    )

    # --------------------------------------------------------
    # Read JSON to validate it and then write it back.
    # This also gives us a clean JSON output.
    # --------------------------------------------------------

    logging.info(
        "Reading Auspice tree: %s",
        input_tree
    )

    with open(
        input_tree,
        "r"
    ) as handle:

        tree = json.load(
            handle
        )

    # --------------------------------------------------------
    # Basic validation
    # --------------------------------------------------------

    if not isinstance(
        tree,
        dict
    ):

        raise ValueError(
            "Auspice tree must contain a JSON object"
        )

    if "tree" not in tree:

        raise ValueError(
            "Auspice JSON does not contain a 'tree' object"
        )

    # --------------------------------------------------------
    # Write tree.json
    #
    # Nextclade reference trees use Auspice JSON v2 format.
    # Therefore the tree is kept in that format rather than
    # converting it to Newick or another representation.
    # --------------------------------------------------------

    with open(
        output_tree,
        "w"
    ) as handle:

        json.dump(
            tree,
            handle,
            indent=2,
            ensure_ascii=False
        )

        handle.write(
            "\n"
        )

    logging.info(
        "Reference tree created: %s",
        output_tree
    )


# ============================================================
# MAIN
# ============================================================

def main():

    setup_logging()

    args = parse_arguments()

    logging.info(
        "Starting Nextclade dataset creation"
    )

    logging.info(
        "Reference: %s",
        args.reference
    )

    # --------------------------------------------------------
    # Read reference
    # --------------------------------------------------------

    record = get_reference_record(
        args.reference
    )

    reference_id = get_reference_accession(
        record
    )

    reference_name = get_reference_name(
        record
    )

    logging.info(
        "Reference accession: %s",
        reference_id
    )

    logging.info(
        "Reference name: %s",
        reference_name
    )

    logging.info(
        "Reference length: %s nt",
        len(record.seq)
    )

    # --------------------------------------------------------
    # Create reference FASTA
    # --------------------------------------------------------

    write_reference_fasta(
        record,
        args.output_reference
    )

    # --------------------------------------------------------
    # Create GFF
    # --------------------------------------------------------

    write_reference_gff(
        record,
        args.output_gff
    )

    # --------------------------------------------------------
    # Create pathogen.json
    # --------------------------------------------------------

    create_pathogen_json(
        record,
        args.output_pathogen,
        args.output_reference,
        args.output_gff,
        args.output_tree
    )

    # --------------------------------------------------------
    # Create tree.json when supplied
    # --------------------------------------------------------

    if args.tree:

        copy_tree(
            args.tree,
            args.output_tree
        )

    # --------------------------------------------------------
    # Final verification
    # --------------------------------------------------------

    required_outputs = [
        args.output_pathogen,
        args.output_reference,
        args.output_gff
    ]

    if args.output_tree:
        required_outputs.append(
            args.output_tree
        )

    missing_outputs = [
        filename
        for filename in required_outputs
        if not os.path.isfile(filename)
    ]

    if missing_outputs:

        raise RuntimeError(
            "The following expected output files "
            "were not created:\n"
            + "\n".join(
                missing_outputs
            )
        )

    logging.info(
        "Nextclade dataset created successfully"
    )

    for filename in required_outputs:

        logging.info(
            "Output: %s",
            filename
        )


# ============================================================
# ENTRY POINT
# ============================================================

if __name__ == "__main__":

    main()
