#!/usr/bin/env python3

import argparse
import copy

from Bio import SeqIO
from Bio.SeqFeature import FeatureLocation, CompoundLocation


def str2bool(value):

    if isinstance(value, bool):
        return value

    if value.lower() in ("true", "yes", "1"):
        return True

    if value.lower() in ("false", "no", "0"):
        return False

    raise argparse.ArgumentTypeError(
        f"Boolean value expected, got '{value}'"
    )


def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "Prepare a GenBank reference for Nextstrain: "
            "strip accession versions, add missing /gene "
            "qualifiers (from /product), optionally trim "
            "the sequence to the CDS region, and keep only "
            "source/gene/CDS features."
        )
    )

    parser.add_argument(
        "--input-reference",
        required=True,
        help="Path to the input GenBank reference file."
    )

    parser.add_argument(
        "--output-reference",
        required=True,
        help="Path to write the edited GenBank reference to."
    )

    parser.add_argument(
        "--trim-reference",
        required=True,
        type=str2bool,
        help=(
            "Whether to trim the reference sequence to the "
            "min/max CDS coordinates (true/false)."
        )
    )

    return parser.parse_args()


args = parse_args()

input_gb = args.input_reference
output_gb = args.output_reference
trim_reference = args.trim_reference


record = SeqIO.read(input_gb, "genbank")


# Remove accession version suffix
def remove_accession_version(rec):

    if "." in rec.id:
        rec.id = rec.id.split(".")[0]

    if "." in rec.name:
        rec.name = rec.name.split(".")[0]

    if "accessions" in rec.annotations:
        rec.annotations["accessions"] = [
            acc.split(".")[0]
            for acc in rec.annotations["accessions"]
        ]

    rec.annotations.pop(
        "sequence_version",
        None
    )


remove_accession_version(record)


# Add missing /gene qualifier to CDS features, using /product as fallback name
def add_missing_gene_qualifier(rec):

    for feature in rec.features:

        if feature.type != "CDS":
            continue

        if "gene" in feature.qualifiers:
            continue

        product = feature.qualifiers.get("product")

        if not product:
            continue

        feature.qualifiers["gene"] = [product[0]]

        print(
            f"Added missing /gene qualifier "
            f"'{product[0]}' to CDS at "
            f"{feature.location}"
        )


add_missing_gene_qualifier(record)


# Keep original metadata
original_annotations = copy.deepcopy(
    record.annotations
)

original_dbxrefs = copy.deepcopy(
    record.dbxrefs
)

original_id = record.id
original_name = record.name
original_description = record.description


# Find CDS
cds_features = [
    f for f in record.features
    if f.type == "CDS"
]


if not cds_features:
    raise ValueError(
        "No CDS features found in reference GenBank."
    )


# Determine trimming

if trim_reference:

    trim_start = min(
        int(f.location.start)
        for f in cds_features
    )

    trim_end = max(
        int(f.location.end)
        for f in cds_features
    )

    new_seq = record.seq[trim_start:trim_end]

    offset = trim_start

    print(
        f"Reference trimmed to CDS region "
        f"{trim_start}-{trim_end}"
    )

else:

    trim_start = 0
    trim_end = len(record.seq)

    new_seq = record.seq

    offset = 0

    print(
        "Reference trimming disabled"
    )


# Create new record while preserving metadata

from Bio.SeqRecord import SeqRecord

edited_record = SeqRecord(
    new_seq,
    id=original_id,
    name=original_name,
    description=original_description,
)

edited_record.annotations = original_annotations
edited_record.dbxrefs = original_dbxrefs


def adjust_location(location):

    """
    Adjust feature coordinates after trimming.
    Supports CompoundLocation.
    """

    if isinstance(location, CompoundLocation):

        parts = []

        for part in location.parts:

            start = max(
                int(part.start) - offset,
                0
            )

            end = min(
                int(part.end) - offset,
                trim_end - offset
            )

            if end > start:

                parts.append(
                    FeatureLocation(
                        start,
                        end,
                        strand=part.strand
                    )
                )

        if not parts:
            return None

        if len(parts) == 1:
            return parts[0]

        return CompoundLocation(
            parts,
            operator=location.operator
        )


    start = max(
        int(location.start) - offset,
        0
    )

    end = min(
        int(location.end) - offset,
        trim_end - offset
    )

    if end <= start:
        return None


    return FeatureLocation(
        start,
        end,
        strand=location.strand
    )


# Keep only selected features

keep_features = {
    "source",
    "gene",
    "CDS"
}


new_features = []


for feature in record.features:

    if feature.type not in keep_features:
        continue


    if feature.type == "source":

        location = FeatureLocation(
            0,
            len(new_seq),
            strand=feature.location.strand
        )

    else:

        location = adjust_location(
            feature.location
        )


    if location is None:
        continue


    new_feature = copy.deepcopy(feature)

    new_feature.location = location

    new_features.append(
        new_feature
    )


edited_record.features = new_features


# Remove accession versions again

remove_accession_version(
    edited_record
)


# Write GenBank

SeqIO.write(
    edited_record,
    output_gb,
    "genbank"
)


print(
    f"Written edited reference: {output_gb}"
)
