# Fill in the configuration parameters
# Find a suitable reference and place the .gb file in /config. Enter the accession number in reference
# Place the metadata and FASTA files in /data
# Complete /config/auspice_config.json and /config/description.md
# Optionally, use /config/exclude_accessions.txt to exclude accessions
# The new metadata, FASTA, host_changes, and reference files will be placed in the /updated_files directory
# The Nextclade files will be placed in the /Nextclade directory.
# This Snakefile: prepares the reference (trim, annotations), downloads new accessions from GenBank and parses the metadata using country_converter and NCBI taxonomy, runs nextstrain, prepares nextclade files and validates nextclade files

# ============================================================
# CONFIGURATION
# ============================================================

VIRUS = "CLCuGV"
DATE = "20261001"
REFERENCE = "AF155064"
GENBANK_QUERY = """
("Cotton leaf curl Gezira virus"[Organism] OR "Hollyhock leaf crumple virus"[Organism] OR "Althea rosea enation virus"[Organism]) AND ("2600"[SLEN] : "2800"[SLEN])
"""
MIN_LENGTH = 2600
ENTREZ_EMAIL = "INSERT_EMAIL"
NCBI_API_KEY = "INSERT_NCBI_API_KEY"
TRIM_REFERENCE = False
TREE_ARGS = "-ninit 2 -me 0.05 -redo -B 10000"
TREE_SUBS_MODEL = "GTR"
build_url = "https://github.com/NPPO-NL/nextstrain-CLCuGV"

# ============================================================
# FILES
# ============================================================

input_fasta = f"data/{VIRUS}_{DATE}.fa"
input_metadata = f"data/meta_{VIRUS}_{DATE}.tsv"
reference = f"config/{REFERENCE}.gb"
colors = "config/colors.tsv"
lat_longs = "config/lat_longs.tsv"
description = "config/description.md"
warning = "config/warning.md"
auspice_config = "config/auspice_config.json"
clades = "config/clades.tsv"
exclude_accessions = "config/exclude_accessions.txt"
updated_fasta = "updated_files/fasta_updated.fa"
updated_metadata = "updated_files/meta_table_updated.tsv"
host_changes = "updated_files/host_changes.tsv"
reference_edit = "updated_files/reference_updated.gb"
nextclade_dataset_pathogen = "results/pathogen.json"
nextclade_dataset_reference = "results/reference.fasta"
nextclade_dataset_gff = "results/reference.gff"

# ============================================================
# START PIPELINE
# ============================================================

rule all:
    input:
        auspice = f"auspice/{VIRUS}_{DATE}.json",
        nextclade_pathogen = "Nextclade/pathogen.json",
        nextclade_reference = "Nextclade/reference.fasta",
        nextclade_gff = "Nextclade/reference.gff",
        nextclade_tree = "Nextclade/tree.json",
        nextclade_validation = "Nextclade/validation.tsv",
        aa_sequence_check = "results/aa_sequence_problems.tsv",
        frequencies = f"auspice/{VIRUS}_{DATE}_tip-frequencies.json",


rule reference_edit:
    message:
        """
        Editing reference GenBank
        """
    input:
        reference=reference
    output:
        reference=reference_edit
    params:
        trim_reference=TRIM_REFERENCE
    shell:
        """
        python scripts/reference_edit.py \
            --input-reference {input.reference} \
            --output-reference {output.reference} \
            --trim-reference {params.trim_reference}
        """

rule create_nextclade_dataset_align:
    message:
        "Creating Nextclade dataset"
    input:
        reference = rules.reference_edit.output.reference,
    output:
        nextclade_dataset_pathogen = nextclade_dataset_pathogen,
        nextclade_dataset_reference = nextclade_dataset_reference,
        nextclade_dataset_gff = nextclade_dataset_gff,
    shell:
        """
        python scripts/create_nextclade_dataset.py \
            --reference {input.reference:q} \
            --output-pathogen {output.nextclade_dataset_pathogen:q} \
            --output-reference {output.nextclade_dataset_reference:q} \
            --output-gff {output.nextclade_dataset_gff:q} \
        """
        
rule update_genbank:
    message:
        "Updating dataset from GenBank"
    input:
        fasta = input_fasta,
        metadata = input_metadata,
        exclude = exclude_accessions,
        reference = rules.reference_edit.output.reference
    output:
        fasta = updated_fasta,
        metadata = updated_metadata,
        host_changes = host_changes
    params:
        genbank_query = GENBANK_QUERY,
        min_length = MIN_LENGTH,
        entrez_email = ENTREZ_EMAIL,
        ncbi_api_key = NCBI_API_KEY
    shell:
        """
        python scripts/update_genbank.py \
            --existing-fasta {input.fasta:q} \
            --existing-metadata {input.metadata:q} \
            --exclude {input.exclude:q} \
            --output-fasta {output.fasta:q} \
            --output-metadata {output.metadata:q} \
            --genbank-query {params.genbank_query:q} \
            --reference {input.reference:q} \
            --min-length {params.min_length:q} \
            --entrez-email {params.entrez_email:q} \
            --ncbi-api-key {params.ncbi_api_key:q} \
            --host-changes {output.host_changes:q}
        """

rule add_host_family:
    message:
        "Adding host family from NCBI Taxonomy"
    input:
        metadata = rules.update_genbank.output.metadata
    output:
        metadata = "updated_files/meta_host_family.tsv"
    params:
        entrez_email = ENTREZ_EMAIL,
        ncbi_api_key = NCBI_API_KEY
    shell:
        """
        python scripts/add_host_family.py \
            --input-metadata {input.metadata:q} \
            --output-metadata {output.metadata:q} \
            --entrez-email {params.entrez_email:q} \
            --ncbi-api-key {params.ncbi_api_key:q}
        """

rule curate_format_dates:
    message: "Formatting dates"
    input:
        metadata = rules.add_host_family.output.metadata
    output:
        metadata = "updated_files/meta_dates.tsv"
    shell:
        """
        augur curate format-dates \
            --metadata {input.metadata} \
            --output-metadata {output.metadata} \
            --date-fields date \
            --expected-date-formats %d-%m-%Y %Y %Y-%m \
        """

rule curate_geolocation:
    message: "Applying geolocation rules"
    input:
        metadata = rules.curate_format_dates.output.metadata
    output:
        metadata = "updated_files/meta_geolocation.tsv"
    shell:
        """
        augur curate apply-geolocation-rules \
            --metadata {input.metadata} \
            --output-metadata {output.metadata} \
        """

rule curate_authors:
    message: "Abbreviating authors"
    input:
        metadata = rules.curate_geolocation.output.metadata
    output:
        metadata = "updated_files/meta_curated.tsv"
    shell:
        """
        augur curate abbreviate-authors \
            --metadata {input.metadata} \
            --output-metadata {output.metadata} \
            --authors-field authors \
        """

rule align:
    message:
        """
        Aligning sequences
        """
    input:
        sequences = rules.update_genbank.output.fasta,
        reference = rules.create_nextclade_dataset_align.output.nextclade_dataset_reference,
        pathogen = rules.create_nextclade_dataset_align.output.nextclade_dataset_pathogen,
        gff = rules.create_nextclade_dataset_align.output.nextclade_dataset_gff,
    output:
        alignment = "results/aligned.fasta",
        tsv = "results/nextclade.tsv",
    shell:
        """
        nextclade run \
            --input-ref {input.reference:q} \
            --input-annotation {input.gff:q} \
            --input-pathogen-json {input.pathogen:q} \
            --include-reference true \
            --retry-reverse-complement true \
            --no-translate-past-stop false \
            --output-fasta {output.alignment} \
            --output-tsv {output.tsv} \
            --alignment-preset high-diversity \
            --output-translations=results/{{cds}}_alignment.fasta \
            {input.sequences} \
        """

rule tree:
    message: "Building tree"
    input:
        alignment = rules.align.output.alignment
    output:
        tree = "results/tree.nwk"
    params:
        tree_builder_args = TREE_ARGS,
        substitution_model = TREE_SUBS_MODEL,
    shell:
        """
        augur tree \
            --alignment {input.alignment} \
            --method iqtree \
            --output {output.tree}\
            --substitution-model {params.substitution_model} \
            --nthreads auto\
            --override-default-args \
            --tree-builder-args {params.tree_builder_args:q} \
        """

rule refine:
    message:
        """
        Refining tree
          - estimate timetree
          - use {params.coalescent} coalescent timescale
          - estimate {params.date_inference} node dates
        """
    input:
        tree = rules.tree.output.tree,
        alignment = rules.align.output.alignment,
        metadata = rules.curate_authors.output.metadata
    output:
        tree = "results/refined_tree.nwk",
        node_data = "results/branch_lengths.json"
    params:
        coalescent = "opt",
        date_inference = "marginal",
    shell:
        """
        augur refine \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --metadata {input.metadata} \
            --output-tree {output.tree} \
            --output-node-data {output.node_data} \
            --timetree \
            --coalescent {params.coalescent} \
            --date-confidence \
            --date-inference {params.date_inference} \
            --stochastic-resolve
        """

rule traits:
    message: "Infer ancestral traits from an existing phylogenetic tree and the metadata annotating each tip of the tree"
    input:
        tree = rules.refine.output.tree,
        metadata = rules.curate_authors.output.metadata,
    output:
        traits = "results/traits.json"
    params:
        columns = "region country division municipality host",

    shell:
        """
        augur traits \
        --tree {input.tree} \
        --metadata {input.metadata} \
        --output {output.traits} \
        --columns {params.columns}\
        --confidence \
        """

rule ancestral:
    message: "Reconstructing ancestral sequences and mutations"
    input:
        tree = rules.refine.output.tree,
        alignment = rules.align.output.alignment,
        reference = rules.reference_edit.output.reference,
        gff = rules.create_nextclade_dataset_align.output.nextclade_dataset_gff,
    output:
        node_data = "results/muts.json",
        sequences = "results/nucleotide-mutations.fasta"
    params:
        inference = "joint",
    shell:
        """
        genes=$(awk -F'\\t' '$3 == "CDS" {{
            match($9, /Name=[^;]+/)
            print substr($9, RSTART + 5, RLENGTH - 5)
        }}' {input.gff:q} | paste -sd' ' -)

        echo "CDS genes: $genes"

        augur ancestral \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --output-node-data {output.node_data} \
            --output-sequences {output.sequences}\
            --inference {params.inference}\
            --root-sequence {input.reference} \
            --translations "results/%GENE_alignment.fasta" \
            --annotation {input.reference} \
            --genes $genes
        """

rule check_aa_sequences:
    message:
        """
        Checking translated CDS amino-acid sequences
- Checking CDS start amino acid
- Checking internal stop codons
        """
    input:
        muts = rules.ancestral.output.node_data,
        tree = rules.refine.output.tree
    output:
        report = "results/aa_sequence_problems.tsv"
    shell:
        """
        python scripts/check_aa_sequences.py \
            --aa-node-data {input.muts:q} \
            --tree {input.tree:q} \
            --output {output.report:q}
        """

rule frequencies:
    message:
        """
        Calculating mutation and clade frequencies
        """
    input:
        tree = rules.refine.output.tree,
        alignment = rules.align.output.alignment,
        metadata = rules.curate_authors.output.metadata
    output:
        frequencies = rules.all.input.frequencies,
    params:
        method = "kde",
    shell:
        """
        augur frequencies \
            --method {params.method} \
            --metadata {input.metadata} \
            --tree {input.tree} \
            --alignments {input.alignment} \
            --gene-names genome \
            --output {output.frequencies}
        """


rule export:
    message: "Exporting data files for auspice"
    input:
        tree = rules.refine.output.tree,
        metadata = rules.curate_authors.output.metadata,
        branch_lengths = rules.refine.output.node_data,
        traits = rules.traits.output.traits,
        muts = rules.ancestral.output.node_data,
        description = description,
        warning = warning,
        lat_longs = lat_longs,
        auspice_config = auspice_config
    output:
        auspice = rules.all.input.auspice,
    params:
        build_url = build_url,
    shell:
        """
        augur export v2 \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --node-data {input.branch_lengths} {input.traits} {input.muts} \
            --lat-longs {input.lat_longs} \
            --auspice-config {input.auspice_config} \
            --description {input.description} \
            --build-url {params.build_url} \
            --output {output.auspice} \
            --include-root-sequence-inline \
        """
        
rule create_nextclade_dataset:
    message:
        "Creating Nextclade dataset"
    input:
        reference = rules.reference_edit.output.reference,
        tree = rules.export.output.auspice
    output:
        nextclade_pathogen = "Nextclade/pathogen.json",
        nextclade_reference = "Nextclade/reference.fasta",
        nextclade_gff = "Nextclade/reference.gff",
        nextclade_tree = "Nextclade/tree.json"
    shell:
        """
        python scripts/create_nextclade_dataset.py \
            --reference {input.reference:q} \
            --tree {input.tree:q} \
            --output-pathogen {output.nextclade_pathogen:q} \
            --output-reference {output.nextclade_reference:q} \
            --output-gff {output.nextclade_gff:q} \
            --output-tree {output.nextclade_tree:q} \
        """

rule validate_nextclade:
    message:
        """
        Testing Nextclade dataset
          - Pathogen JSON: {input.pathogen}
          - Reference:      {input.reference}
          - Annotation GFF: {input.gff}
          - Reference tree: {input.tree}
        """
    input:
        pathogen = rules.create_nextclade_dataset.output.nextclade_pathogen,
        reference = rules.create_nextclade_dataset.output.nextclade_reference,
        gff = rules.create_nextclade_dataset.output.nextclade_gff,
        tree = rules.create_nextclade_dataset.output.nextclade_tree
    output:
        validation = "Nextclade/validation.tsv"
    shell:
        """
        nextclade run \
            --input-ref {input.reference:q} \
            --input-annotation {input.gff:q} \
            --input-tree {input.tree:q} \
            --input-pathogen-json {input.pathogen:q} \
            --output-tsv {output.validation:q} \
            {input.reference:q}
        """
