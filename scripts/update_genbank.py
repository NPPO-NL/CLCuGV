#!/usr/bin/env python3
"""
Update Nextstrain dataset automatically from GenBank.

Features:
- Download only new GenBank records
- Add only new accessions
- Ignore accession versions (.1, .2)
- Generate Nextstrain-compatible metadata
- Extract publication information from GenBank references
- Optionally exclude reference sequence from FASTA output
- Normalize plant host names using NCBI taxonomy
- Save host name changes
- Note: continent is named region
- Note: state is named division
"""

import os
import csv
import re
import logging
import argparse
from datetime import datetime

from Bio import Entrez, SeqIO
import country_converter as coco


CC = coco.CountryConverter()

NCBI_HOST_CACHE = {}
HOST_CHANGES = []

DEFAULT_METADATA_FIELDS = [
    "strain",
    "isolate",
    "subsample",
    "date",
    "virus",
    "region",
    "country",
    "division",
    "municipality",
    "host",
    "sampled",
    "db",
    "segment",
    "authors",
    "title",
    "journal",
    "paper_url",
    "url"
]


def get_metadata_fields(metadata):

    fields = []

    for field in DEFAULT_METADATA_FIELDS:
        if field not in fields:
            fields.append(field)

    for row in metadata:
        for field in row.keys():
            if field not in fields:
                fields.append(field)

    return fields


def setup_logging():

    os.makedirs("results", exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s",
        handlers=[
            logging.FileHandler("results/update_genbank.log"),
            logging.StreamHandler()
        ]
    )


def parse_arguments():

    parser = argparse.ArgumentParser(
        description="Update Nextstrain dataset automatically from GenBank."
    )

    parser.add_argument(
        "--existing-fasta",
        required=True,
        help="Bestaande FASTA met reeds gedownloade sequenties"
    )

    parser.add_argument(
        "--existing-metadata",
        required=True,
        help="Bestaande metadata TSV"
    )

    parser.add_argument(
        "--exclude",
        required=True,
        help="Bestand met te negeren accessions"
    )

    parser.add_argument(
        "--output-fasta",
        required=True,
        help="Pad voor de uitvoer FASTA"
    )

    parser.add_argument(
        "--output-metadata",
        required=True,
        help="Pad voor de uitvoer metadata TSV"
    )

    parser.add_argument(
        "--host-changes",
        required=True,
        help="TSV bestand met oude en nieuwe hostnamen"
    )

    parser.add_argument(
        "--genbank-query",
        required=True,
        help="GenBank zoekopdracht"
    )

    parser.add_argument(
        "--min-length",
        required=True,
        type=int,
        help="Minimale sequentielengte"
    )

    parser.add_argument(
        "--entrez-email",
        required=True,
        help="E-mailadres voor NCBI Entrez"
    )

    parser.add_argument(
        "--reference",
        required=False,
        default=None,
        help="Optioneel: GenBank referentiebestand (.gb)"
    )

    parser.add_argument(
        "--ncbi-api-key",
        default=os.environ.get("NCBI_API_KEY", ""),
        help="NCBI API key"
    )

    args = parser.parse_args()

    if args.min_length <= 0:
        parser.error("--min-length moet een positief getal zijn")

    return {
        "existing_fasta": args.existing_fasta,
        "existing_metadata": args.existing_metadata,
        "exclude": args.exclude,
        "output_fasta": args.output_fasta,
        "output_metadata": args.output_metadata,
        "host_changes": args.host_changes,
        "genbank_query": args.genbank_query,
        "min_length": args.min_length,
        "entrez_email": args.entrez_email,
        "reference": args.reference,
        "ncbi_api_key": args.ncbi_api_key
    }


def normalize_accession(accession):

    return accession.split(".")[0]


def get_virus_name(record):

    virus = record.annotations.get("organism", "")

    if not virus:

        for feature in record.features:

            if feature.type == "source":

                values = feature.qualifiers.get("organism")

                if values:
                    virus = values[0]

                break

    if virus == ".":
        virus = ""

    return virus.strip()


def prepare_host_name(name):
    """
    Clean GenBank host names before NCBI taxonomy lookup.

    Examples:

    Abelmoschus esculentus (L.) Moench (okra) OK-03
    ->
    Abelmoschus esculentus

    Solanum lycopersicum cv moneymaker
    ->
    Solanum lycopersicum

    capsicum
    ->
    capsicum
    """

    if not name:
        return ""

    name = name.strip()

    # Remove author names and bracketed information
    name = re.sub(
        r"\s+\([^)]*\)",
        "",
        name
    )

    # Remove cultivar indicators
    name = re.sub(
        r"\s+(cv\.?|cultivar).*",
        "",
        name,
        flags=re.IGNORECASE
    )

    words = name.split()

    if len(words) >= 2:

        return (
            words[0]
            + " "
            + words[1]
        )

    if len(words) == 1:

        return words[0]

    return ""


def clean_species_name(name):
    """
    Keep only genus or genus + species.

    Examples:

    Abutilon angulatum (Guill. & Perr.) Mast.
    ->
    Abutilon angulatum

    Capsicum
    ->
    Capsicum
    """

    if not name:
        return ""

    name = re.sub(
        r"\s+\([^)]*\)",
        "",
        name
    )

    words = name.split()

    if len(words) >= 2:

        return (
            words[0]
            + " "
            + words[1]
        )

    if len(words) == 1:

        return words[0]

    return ""


def match_plant_name(name):
    """
    Normalize host names using NCBI Taxonomy.
    Accept genus and species level matches.
    """

    original_raw = (name or "").strip()

    if not original_raw:
        return ""

    if original_raw in NCBI_HOST_CACHE:
        return NCBI_HOST_CACHE[original_raw]

    cleaned_input = prepare_host_name(
        original_raw
    )

    if original_raw != cleaned_input:

        logging.info(
            "Cleaning host before NCBI lookup: %s -> %s",
            original_raw,
            cleaned_input
        )

    else:

        logging.info(
            "Checking host with NCBI taxonomy: %s",
            original_raw
        )

    try:

        handle = Entrez.esearch(
            db="taxonomy",
            term=f'"{cleaned_input}"[All Names]',
            retmax=20
        )

        result = Entrez.read(
            handle
        )

        ids = result.get(
            "IdList",
            []
        )

        candidates = []

        for taxid in ids:

            handle = Entrez.efetch(
                db="taxonomy",
                id=taxid,
                retmode="xml"
            )

            records = Entrez.read(
                handle
            )

            if not records:
                continue

            record = records[0]

            scientific_name = record.get(
                "ScientificName",
                ""
            )

            rank = str(
                record.get(
                    "Rank",
                    ""
                )
            ).lower()

            if not scientific_name:
                continue

            candidates.append(
                {
                    "name":
                        clean_species_name(
                            scientific_name
                        ),
                    "rank":
                        rank,
                    "scientific_name":
                        scientific_name
                }
            )

        if candidates:

            # Prefer exact scientific name
            for candidate in candidates:

                if (
                    candidate["scientific_name"].lower()
                    ==
                    cleaned_input.lower()
                ):

                    result_name = candidate["name"]

                    NCBI_HOST_CACHE[original_raw] = result_name

                    logging.info(
                        "NCBI exact match: %s -> %s",
                        original_raw,
                        result_name
                    )

                    return result_name

            # Prefer species over genus
            for candidate in candidates:

                if candidate["rank"] == "species":

                    result_name = candidate["name"]

                    NCBI_HOST_CACHE[original_raw] = result_name

                    logging.info(
                        "NCBI species match: %s -> %s",
                        original_raw,
                        result_name
                    )

                    return result_name

            # Accept genus level
            for candidate in candidates:

                if candidate["rank"] == "genus":

                    result_name = candidate["name"]

                    NCBI_HOST_CACHE[original_raw] = result_name

                    logging.info(
                        "NCBI genus match: %s -> %s",
                        original_raw,
                        result_name
                    )

                    return result_name

    except Exception as e:

        logging.warning(
            "NCBI taxonomy failed for %s: %s",
            original_raw,
            e
        )

    NCBI_HOST_CACHE[original_raw] = cleaned_input

    logging.info(
        "No NCBI taxonomy match: %s",
        original_raw
    )

    return cleaned_input


def get_source_qualifier(record, qualifier):

    for feature in record.features:

        if feature.type == "source":

            values = feature.qualifiers.get(
                qualifier
            )

            if values:
                return values[0]

    return ""


def get_host(record):

    accession = normalize_accession(
        record.id
    )

    old_host = get_source_qualifier(
        record,
        "host"
    )

    if not old_host:
        return ""

    old_host = old_host.strip()

    new_host = match_plant_name(
        old_host
    )

    if old_host != new_host:

        HOST_CHANGES.append(
            {
                "accession": accession,
                "old_host": old_host,
                "new_host": new_host
            }
        )

    return new_host


def download_genbank_records(
    query,
    existing_accessions,
    excluded
):

    logging.info(
        "Searching GenBank"
    )

    result = Entrez.read(
        Entrez.esearch(
            db="nuccore",
            term=query,
            retmax=100000
        )
    )

    ids = result["IdList"]

    logging.info(
        "Found %s GenBank records",
        len(ids)
    )

    if not ids:
        return []

    ids_to_download = []

    batch_size = 500

    for start in range(
        0,
        len(ids),
        batch_size
    ):

        batch = ids[
            start:start + batch_size
        ]

        handle = Entrez.esummary(
            db="nuccore",
            id=",".join(batch),
            retmode="xml"
        )

        summaries = Entrez.read(
            handle
        )

        for summary in summaries:

            accession = normalize_accession(
                summary["AccessionVersion"]
            )

            if accession in existing_accessions:
                continue

            if accession in excluded:
                continue

            ids_to_download.append(
                summary["Id"]
            )

    logging.info(
        "New GenBank records to download: %s",
        len(ids_to_download)
    )

    if not ids_to_download:
        return []

    handle = Entrez.efetch(
        db="nuccore",
        id=",".join(ids_to_download),
        rettype="gb",
        retmode="text"
    )

    records = list(
        SeqIO.parse(
            handle,
            "genbank"
        )
    )

    logging.info(
        "Downloaded %s GenBank records",
        len(records)
    )

    return records


def convert_collection_date(date):

    if not date:
        return ""

    date = date.strip()

    formats = [
        "%Y-%m-%d",
        "%Y-%m",
        "%d-%b-%Y",
        "%d-%B-%Y",
        "%b-%Y",
        "%B-%Y"
    ]

    for fmt in formats:

        try:

            parsed = datetime.strptime(
                date,
                fmt
            )

            if "%d" in fmt:
                return parsed.strftime(
                    "%Y-%m-%d"
                )

            return parsed.strftime(
                "%Y-%m"
            )

        except ValueError:
            pass

    if re.match(
        r"^\d{4}$",
        date
    ):
        return date

    logging.warning(
        "Unknown date format: %s",
        date
    )

    return ""


def get_authors(record):

    direct_submission = None

    for reference in record.annotations.get(
        "references",
        []
    ):

        title = reference.title or ""
        journal = reference.journal or ""

        if (
            "Direct Submission" in title
            or "Submitted" in journal
        ):

            direct_submission = reference
            continue

        if reference.authors:
            return reference.authors.strip()

    if (
        direct_submission
        and
        direct_submission.authors
    ):

        return direct_submission.authors.strip()

    return ""


def get_reference_info(record):

    direct_submission = None

    for reference in record.annotations.get(
        "references",
        []
    ):

        title = reference.title or ""
        journal = reference.journal or ""

        if (
            "Direct Submission" in title
            or "Submitted" in journal
        ):

            direct_submission = reference
            continue

        return (
            title,
            journal,
            extract_doi(reference)
        )

    if direct_submission:

        return (
            direct_submission.title or "",
            direct_submission.journal or "",
            extract_doi(direct_submission)
        )

    return (
        "",
        "",
        ""
    )


def extract_doi(reference):

    text = ""

    if reference.comment:
        text += reference.comment

    if reference.journal:
        text += " " + reference.journal

    match = re.search(
        r"10\.\d{4,9}/[-._;()/:A-Za-z0-9]+",
        text
    )

    if match:

        return (
            "https://www.doi.org/"
            + match.group(0)
        )

    return ""


def get_country(record):

    country = get_source_qualifier(
        record,
        "geo_loc_name"
    )

    if not country:

        country = get_source_qualifier(
            record,
            "country"
        )

    if not country:
        return ""

    if ":" in country:
        country = country.split(":")[0]

    country = country.strip()

    normalized = CC.convert(
        names=country,
        to="name_short"
    )

    if normalized != "not found":
        country = normalized

    return country


def get_division(record):

    location = get_source_qualifier(
        record,
        "geo_loc_name"
    )

    if not location:
        return ""

    if ":" not in location:
        return ""

    return location.split(
        ":",
        1
    )[1].strip()


def get_region(country):

    if not country:
        return ""

    region = CC.convert(
        names=country.replace("_", " "),
        to="continent_7"
    )

    if region == "not found":
        return ""

    return region.strip()


def read_reference_accession(reference_file):

    record = SeqIO.read(
        reference_file,
        "genbank"
    )

    return normalize_accession(
        record.id
    )


def create_metadata(record, email):

    accession = normalize_accession(
        record.id
    )

    title, journal, doi = get_reference_info(
        record
    )

    return {
        "strain": accession,

        "isolate": get_source_qualifier(
            record,
            "isolate"
        ),

        "subsample": "",

        "date": convert_collection_date(
            get_source_qualifier(
                record,
                "collection_date"
            )
        ),

        "virus": get_virus_name(
            record
        ),

        "region": get_region(
            get_country(record)
        ),

        "country": get_country(
            record
        ),

        "division": get_division(
            record
        ),

        "municipality": "",

        "host": get_host(
            record
        ),

        "sampled": (
            get_source_qualifier(
                record,
                "isolation_source"
            ).strip()
            if get_source_qualifier(
                record,
                "isolation_source"
            )
            else ""
        ),

        "db": "genbank",

        "segment": "genome",

        "authors": get_authors(
            record
        ),

        "title": title,

        "journal": journal,

        "paper_url": doi,

        "url": (
            "https://www.ncbi.nlm.nih.gov/nuccore/"
            + accession
        )
    }


def read_existing_accessions(fasta):

    accessions = set()

    if not os.path.exists(fasta):
        return accessions

    for record in SeqIO.parse(
        fasta,
        "fasta"
    ):

        accessions.add(
            normalize_accession(
                record.id
            )
        )

    return accessions


def read_existing_metadata(filename):

    metadata = []

    if not os.path.exists(filename):
        return metadata

    with open(
        filename,
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for row in reader:
            metadata.append(row)

    return metadata


def read_exclude_file(filename):

    excluded = set()

    if not os.path.exists(filename):
        return excluded

    with open(filename) as f:

        for line in f:

            line = line.strip()

            if (
                line
                and
                not line.startswith("#")
            ):

                excluded.add(
                    normalize_accession(
                        line
                    )
                )

    return excluded


def process_genbank_records(
    records,
    existing_accessions,
    excluded,
    min_length,
    email
):

    new_sequences = []
    new_metadata = []

    seen = set()

    stats = {
        "added": 0,
        "existing": 0,
        "excluded": 0,
        "short": 0,
        "duplicate": 0
    }

    for record in records:

        accession = normalize_accession(
            record.id
        )

        if accession in existing_accessions:

            stats["existing"] += 1
            continue

        if accession in excluded:

            stats["excluded"] += 1
            continue

        if accession in seen:

            stats["duplicate"] += 1
            continue

        seen.add(
            accession
        )

        if len(record.seq) < min_length:

            stats["short"] += 1
            continue

        record.id = accession
        record.name = accession
        record.description = ""

        new_sequences.append(
            record
        )

        new_metadata.append(
            create_metadata(
                record,
                email
            )
        )

        stats["added"] += 1

    logging.info(
        "Added: %s",
        stats["added"]
    )

    logging.info(
        "Existing: %s",
        stats["existing"]
    )

    logging.info(
        "Excluded: %s",
        stats["excluded"]
    )

    logging.info(
        "Too short: %s",
        stats["short"]
    )

    logging.info(
        "Duplicates: %s",
        stats["duplicate"]
    )

    return (
        new_sequences,
        new_metadata
    )


def write_fasta(
    sequences,
    filename
):

    directory = os.path.dirname(
        filename
    )

    if directory:

        os.makedirs(
            directory,
            exist_ok=True
        )

    with open(
        filename,
        "w"
    ) as handle:

        SeqIO.write(
            sequences,
            handle,
            "fasta"
        )


def write_metadata(
    metadata,
    filename
):

    directory = os.path.dirname(
        filename
    )

    if directory:

        os.makedirs(
            directory,
            exist_ok=True
        )

    with open(
        filename,
        "w",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=get_metadata_fields(
                metadata
            ),
            delimiter="\t",
            extrasaction="ignore"
        )

        writer.writeheader()

        writer.writerows(
            metadata
        )


def write_host_changes(filename):

    directory = os.path.dirname(
        filename
    )

    if directory:

        os.makedirs(
            directory,
            exist_ok=True
        )

    with open(
        filename,
        "w",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=[
                "accession",
                "old_host",
                "new_host"
            ],
            delimiter="\t"
        )

        writer.writeheader()

        if HOST_CHANGES:
            writer.writerows(
                HOST_CHANGES
            )


def main():

    args = parse_arguments()

    setup_logging()

    Entrez.email = args["entrez_email"]
    Entrez.api_key = args["ncbi_api_key"]

    logging.info(
        "Starting GenBank update"
    )

    existing_accessions = read_existing_accessions(
        args["existing_fasta"]
    )

    existing_metadata = read_existing_metadata(
        args["existing_metadata"]
    )

    excluded = read_exclude_file(
        args["exclude"]
    )

    # ---------------------------------------------------------
    # Optional reference
    # ---------------------------------------------------------

    reference_accession = None

    if args["reference"]:

        reference_accession = read_reference_accession(
            args["reference"]
        )

        excluded.add(
            reference_accession
        )

        logging.info(
            "Reference excluded from FASTA: %s",
            reference_accession
        )

    else:

        logging.info(
            "No reference provided; "
            "no reference will be excluded from FASTA"
        )

    # ---------------------------------------------------------
    # Download and process GenBank records
    # ---------------------------------------------------------

    records = download_genbank_records(
        args["genbank_query"],
        existing_accessions,
        excluded
    )

    new_sequences, new_metadata = process_genbank_records(
        records,
        existing_accessions,
        excluded,
        args["min_length"],
        args["entrez_email"]
    )

    # ---------------------------------------------------------
    # Combine existing and new sequences
    # ---------------------------------------------------------

    old_sequences = list(
        SeqIO.parse(
            args["existing_fasta"],
            "fasta"
        )
    )

    all_sequences = (
        old_sequences
        +
        new_sequences
    )

    all_metadata = (
        existing_metadata
        +
        new_metadata
    )

    # ---------------------------------------------------------
    # Remove reference only when one was provided
    # ---------------------------------------------------------

    if reference_accession:

        filtered_sequences = []

        for record in all_sequences:

            accession = normalize_accession(
                record.id
            )

            if accession != reference_accession:

                filtered_sequences.append(
                    record
                )

        all_sequences = filtered_sequences

    # ---------------------------------------------------------
    # Add reference metadata only when reference was provided
    # ---------------------------------------------------------

    if reference_accession:

        reference_present = False

        for row in all_metadata:

            if normalize_accession(
                row.get("strain", "")
            ) == reference_accession:

                reference_present = True
                break

        if not reference_present:

            reference_record = SeqIO.read(
                args["reference"],
                "genbank"
            )

            all_metadata.append(
                create_metadata(
                    reference_record,
                    args["entrez_email"]
                )
            )

    # ---------------------------------------------------------
    # Write output
    # ---------------------------------------------------------

    write_fasta(
        all_sequences,
        args["output_fasta"]
    )

    write_metadata(
        all_metadata,
        args["output_metadata"]
    )

    write_host_changes(
        args["host_changes"]
    )

    logging.info(
        "Finished. Total sequences: %s",
        len(all_sequences)
    )


if __name__ == "__main__":
    main()
