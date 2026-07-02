# Genomic Data Integration Pipeline for OMOP CDM Extended (G-CDM)

An automated data engineering pipeline designed to orchestrate variant annotation engines (**Ensembl VEP** and **ANNOVAR**) and execute high-performance ETL pipelines into an extended instance of the **OMOP Common Data Model (G-CDM)**. This software standardizes clinical phenotypes, tracks sample metadata, and processes structural variant frequencies smoothly into a central database.

---

## 📂 Repository Structure

```text
omop-gcdm-pipeline/
├── src/
│   └── core_pipeline.py  # Core ETL data processing script
├── run_pipeline.sh              # Batch directory driver script
├── .env.example                 # Configuration layout schema template
├── .gitignore                   # Keeps configurations and large genomic data local
└── README.md                    # System documentation
```

## 🛠️ Step 1: System Prerequisites

Before executing the batch suite, ensure your operating environment satisfies the following system tools and dependencies:

### 1. Host Bioinformatic Frameworks

Your system command paths must have global access to these annotation binaries:

- **bcftools**: High-speed structural stream parsing and variant conditioning.
- **Ensembl VEP (v110+)**: Set up with your system's offline assembly reference cache (e.g., GRCh37).
- **ANNOVAR**: Explicit access to `table_annovar.pl` alongside download tracks for `refGene`, `exac03`, `clinvar_20221231`, and `avsnp150`.

Verify engine accessibility using terminal lookups:

```bash
bcftools --version
vep --help
perl table_annovar.pl --help
```

### 2. Runtime Python Environment

Install the core data-frame handling and transactional database client packages:

```bash
pip install pandas>=2.0.0 psycopg2-binary>=2.9.0
```

## ⚙️ Step 2: Configuration Deployment (.env)

This architecture keeps sensitive credentials completely decoupled from execution paths.

Duplicate the template layout file:

```bash
cp .env.example .env
```

Open the newly created `.env` file and fill in your absolute filesystem routes and target server connection configurations:

```plaintext
# Target PostgreSQL Instance Specifications
DB_HOST=localhost
DB_PORT=5432
DB_NAME=omop_cdm
DB_USER=postgres
DB_PASS=your_database_password

# Master File Allocation Pathways
TARGET_DIR=/absolute/path/to/raw/vcf_subfolders
METADATA_CSV_DIR=/absolute/path/to/clinical/metadata_sheets

# Engine Workspace Base Paths
ANNOVAR_DIR=/absolute/path/to/annovar
ANNOVAR_DB=/absolute/path/to/annovar/humandb
VEP_MODULES_ROOT=/absolute/path/to/ensembl_dependencies_workspace
```

## 🚀 Step 3: Usage & Execution Guides

### 1. Running the Automated Batch Pipeline

To fully automate variant parsing across all subdirectories located inside your `TARGET_DIR`, simply provision executable rights to the bash wrapper and run it:

```bash
chmod +x run_pipeline.sh
./run_pipeline.sh
```

The workflow will dynamically:

- Verify that your configuration paths match existing resources.
- Strip useless non-variant (`<NON_REF>`) genomic overhead logs via bcftools.
- Run parallel annotation threads across both VEP and ANNOVAR.
- Automatically resolve sample clinical records from `METADATA_CSV_DIR`.
- Load variant mappings safely into your PostgreSQL instance and purge unneeded temp storage.

### 2. Standalone Processing or Dry-Run Sandbox

If you already have precompiled output records generated from VEP and ANNOVAR, you can query the Python transformer natively. Append the `--dry-run` flag to generate mock output validation CSV logs without writing alterations onto your database:

```bash
python3 src/vcf_to_gcdm_extended.py \
    --annovar "path/to/sample_multianno.txt" \
    --vep     "path/to/sample_vep.txt" \
    --host    "localhost" \
    --port    5432 \
    --dbname  "omop_cdm" \
    --user    "postgres" \
    --password "yourpassword" \
    --metadata-dir "path/to/metadata/csv/folder" \
    --dry-run
```

## 📊 Relational Database Destination Schemas

When executed successfully, data assets automatically register across six target schemas in the database instance:

- **cdm.person**: Assigns unique target IDs mapped from tracking datasets.
- **cdm.visit_occurrence**: Formulates operational contextual metrics.
- **cdm.condition_occurrence**: Interrogates active relational maps to match text strings with standard SNOMED-CT domain properties.
- **cdm.procedure_occurrence**: Tracks machine platforms and batch timeline constraints.
- **cdm.specimen**: Extracts biological tissue configurations from underlying study metrics.
- **cdm.variant_occurrence & cdm.variant_annotation**: Houses fully reconciled genomic expressions containing unified HGVS, variant features, ClinVar parameters, and allele tracking variables.

## 📄 License

This architecture is released under the standard open-source MIT License. Free to deploy, alter, or reference with appropriate citation to this master's thesis research.
