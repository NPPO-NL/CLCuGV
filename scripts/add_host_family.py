#!/usr/bin/env python3

import os
import csv
import logging
import argparse
from Bio import Entrez


NCBI_HOST_CACHE = {}


def setup_logging():
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s",
    )


def parse_arguments():
    parser = argparse.ArgumentParser(
        description=(
            "Add host family from NCBI Taxonomy to "
            "Nextstrain metadata."
        )
    )

    parser.add_argument(
        "--input-metadata",
        required=True,
        help="Input Nextstrain metadata TSV",
    )

    parser.add_argument(
        "--output-metadata",
        required=True,
        help="Output Nextstrain metadata TSV",
    )

    parser.add_argument(
        "--entrez-email",
        required=True,
        help="E-mail address for NCBI Entrez",
    )

    parser.add_argument(
        "--ncbi-api-key",
        default=os.environ.get("NCBI_API_KEY", ""),
        help="NCBI API key",
    )

    return parser.parse_args()


def get_host_family(host):
    """
    Look up the host directly in NCBI Taxonomy and return
    the family from the taxonomic lineage.

    The host value is not curated or otherwise modified
    before the NCBI lookup.
    """

    if not host:
        return ""

    if host in NCBI_HOST_CACHE:
        return NCBI_HOST_CACHE[host]

    logging.info(
        "Checking host with NCBI taxonomy: %s",
        host,
    )

    try:
        handle = Entrez.esearch(
            db="taxonomy",
            term=f'"{host}"[All Names]',
            retmax=20,
        )

        result = Entrez.read(handle)
        ids = result.get("IdList", [])

        if not ids:
            logging.warning(
                "No NCBI taxonomy match for host: %s",
                host,
            )
            NCBI_HOST_CACHE[host] = ""
            return ""

        candidates = []

        for taxid in ids:
            handle = Entrez.efetch(
                db="taxonomy",
                id=taxid,
                retmode="xml",
            )

            records = Entrez.read(handle)

            if not records:
                continue

            record = records[0]

            scientific_name = record.get(
                "ScientificName",
                "",
            )

            rank = str(
                record.get("Rank", "")
            ).lower()

            lineage = record.get(
                "LineageEx",
                [],
            )

            family = ""

            for taxon in lineage:
                taxon_rank = str(
                    taxon.get("Rank", "")
                ).lower()

                if taxon_rank == "family":
                    family = taxon.get(
                        "ScientificName",
                        "",
                    )
                    break

            candidates.append(
                {
                    "taxid": taxid,
                    "scientific_name": scientific_name,
                    "rank": rank,
                    "family": family,
                }
            )

        if not candidates:
            logging.warning(
                "No usable NCBI taxonomy record for host: %s",
                host,
            )
            NCBI_HOST_CACHE[host] = ""
            return ""

        # Prefer an exact scientific-name match.
        exact_candidates = [
            candidate
            for candidate in candidates
            if candidate["scientific_name"].lower()
            == host.lower()
        ]

        if exact_candidates:
            candidates = exact_candidates

        # If several matches remain, prefer a species-level match.
        species_candidates = [
            candidate
            for candidate in candidates
            if candidate["rank"] == "species"
        ]

        if species_candidates:
            candidates = species_candidates

        for candidate in candidates:
            if candidate["family"]:
                family = candidate["family"]

                NCBI_HOST_CACHE[host] = family

                logging.info(
                    "NCBI host family: %s -> %s",
                    host,
                    family,
                )

                return family

        logging.warning(
            "No family found in NCBI lineage for host: %s",
            host,
        )

    except Exception as e:
        logging.warning(
            "NCBI taxonomy failed for %s: %s",
            host,
            e,
        )

    NCBI_HOST_CACHE[host] = ""
    return ""


def read_metadata(filename):
    with open(
        filename,
        newline="",
        encoding="utf-8",
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t",
        )

        metadata = list(reader)
        fields = reader.fieldnames or []

    return metadata, fields


def write_metadata(
    metadata,
    fields,
    filename,
):
    directory = os.path.dirname(filename)

    if directory:
        os.makedirs(
            directory,
            exist_ok=True,
        )

    with open(
        filename,
        "w",
        newline="",
        encoding="utf-8",
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
        )

        writer.writeheader()
        writer.writerows(metadata)


def main():
    args = parse_arguments()

    setup_logging()

    Entrez.email = args.entrez_email
    Entrez.api_key = args.ncbi_api_key

    logging.info(
        "Starting host family lookup"
    )

    metadata, fields = read_metadata(
        args.input_metadata
    )

    if "host" not in fields:
        raise ValueError(
            "Input metadata does not contain a 'host' field."
        )

    # Add host_family directly after host if the column
    # does not already exist.
    if "host_family" not in fields:
        host_index = fields.index("host")
        fields.insert(
            host_index + 1,
            "host_family",
        )

    total = len(metadata)

    looked_up = 0
    found = 0
    existing = 0
    missing_host = 0
    missing_family = 0

    for i, row in enumerate(
        metadata,
        start=1,
    ):
        host = row.get(
            "host",
            "",
        )

        existing_family = row.get(
            "host_family",
            "",
        ).strip()

        # Do not replace an existing host_family value.
        if existing_family:
            existing += 1
            continue

        if not host:
            row["host_family"] = ""
            missing_host += 1
            continue

        looked_up += 1

        family = get_host_family(host)

        row["host_family"] = family

        if family:
            found += 1
        else:
            missing_family += 1

        if i % 100 == 0:
            logging.info(
                "Processed %s/%s metadata rows",
                i,
                total,
            )

    write_metadata(
        metadata,
        fields,
        args.output_metadata,
    )

    logging.info(
        "Finished host family lookup"
    )

    logging.info(
        "Total rows: %s",
        total,
    )

    logging.info(
        "Existing families kept: %s",
        existing,
    )

    logging.info(
        "Hosts looked up: %s",
        looked_up,
    )

    logging.info(
        "Families found: %s",
        found,
    )

    logging.info(
        "Missing hosts: %s",
        missing_host,
    )

    logging.info(
        "Families not found: %s",
        missing_family,
    )


if __name__ == "__main__":
    main()

