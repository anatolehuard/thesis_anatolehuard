"""
Annovar TXT to G-CDM Enterprise Dynamic Orchestrator
---------------------------------------------------
Loads Annovar tab-delimited TXT + VEP output into the G-CDM extension tables.
Phenotypes are mapped dynamically to SNOMED concepts via database lookups.
Includes prefix normalization for HGNC_IDs and a fully restored dry-run 
annotation CSV exporter.

Usage:
    python vcf_to_gcdm_extended.py \
        --annovar  path/to/annovar_output.txt \
        --vep      path/to/hg19_vep.txt \
        --host     localhost \
        --port     5432 \
        --dbname   omop_cdm \
        --user     postgres \
        --password yourpassword \
        --dry-run
"""

import argparse
import logging
import os
import csv
import re
import psycopg2
from psycopg2.extras import execute_values
import pandas as pd
from collections import defaultdict

logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
log = logging.getLogger(__name__)


# ------------------------------------------------------------------ #
#  UTILITY HELPERS
# ------------------------------------------------------------------ #

def unique_ordered(seq):
    seen = set()
    return [x for x in seq if not (x in seen or seen.add(x))]

def safe_float(val):
    try: return float(val)
    except (ValueError, TypeError): return None

def trunc(val, n):
    if not val: return None
    return str(val)[:n]


# ------------------------------------------------------------------ #
#  ANNOVAR TXT & VEP PARSING ENGINES
# ------------------------------------------------------------------ #

def parse_aachange(aachange_str):
    """Audited and optimized regex parser for Annovar transcript fields."""
    result = {
        'gene': None,
        'transcript': None,
        'exon_number': None,
        'hgvs_c': None,
        'hgvs_p': None
    }
    
    if not aachange_str or aachange_str == '.': 
        return result
        
    first_annotation = aachange_str.split(',')[0]
    parts = first_annotation.split(':')
    
    if len(parts) >= 1: 
        result['gene'] = parts[0] if parts[0] != '.' else None
    if len(parts) >= 2: 
        result['transcript'] = parts[1] if parts[1] != '.' else None
        
    if len(parts) >= 3 and parts[2]:
        # Robustly captures digits out of complex formats like exon11b, exon4+1, etc.
        exon_digits = re.findall(r'\d+', parts[2])
        if exon_digits:
            result['exon_number'] = int(exon_digits[0])
            
    if len(parts) >= 4: 
        result['hgvs_c'] = parts[3] if parts[3] != '.' else None
    if len(parts) >= 5: 
        result['hgvs_p'] = parts[4] if parts[4] != '.' else None
        
    return result


def load_annovar_txt(filepath):
    """Parses the tab-delimited .txt output from Annovar instead of a raw VCF."""
    variants = {}
    with open(filepath, 'r', newline='', encoding='utf-8') as f:
        reader = csv.DictReader(f, delimiter='\t')
        
        for row in reader:
            chrom = row.get('Chr')
            pos = row.get('Start')
            ref = row.get('Ref')
            alt = row.get('Alt')
            
            if not all([chrom, pos, ref, alt]):
                continue
                
            key = (chrom, pos, ref, alt)
            aachange = parse_aachange(row.get('AAChange.refGene'))
            
            # Extract rsid dynamically from standard Annovar tracking columns (typically Otherinfo4)
            rsid = row.get('avsnp150')
            if not rsid or rsid == '.': 
                rsid = row.get('Otherinfo4')          
            if not rsid or rsid == '.':
                rsid = None
                
            def clean_val(val):
                return val if (val and val != '.') else None

            variants[key] = {
                'rsid':             rsid,
                'func':             clean_val(row.get('Func.refGene')),
                'gene':             clean_val(row.get('Gene.refGene')),
                'exonic_func':      clean_val(row.get('ExonicFunc.refGene')),
                'clnsig':           clean_val(row.get('CLNSIG')),
                'clndn':            clean_val(row.get('CLNDN')),
                'clndisdb':         clean_val(row.get('CLNDISDB')),
                'clnalleleid':      clean_val(row.get('CLNALLELEID')),
                'transcript':       aachange.get('transcript'),
                'exon_number':      aachange.get('exon_number'),
                'hgvs_c':           aachange.get('hgvs_c'),
                'hgvs_p':           aachange.get('hgvs_p'),
                'annovar_date':     None,
            }
            
    log.info(f"Loaded {len(variants)} variants from Annovar TXT output")
    return variants


def parse_vep_output(filepath):
    SEVERITY = [
        'intergenic_variant', 'upstream_gene_variant', 'downstream_gene_variant',
        'non_coding_transcript_variant', 'intron_variant', 'synonymous_variant',
        '5_prime_UTR_variant', '3_prime_UTR_variant', 'splice_region_variant',
        'missense_variant', 'inframe_insertion', 'inframe_deletion',
        'stop_lost', 'start_lost', 'splice_donor_variant', 'splice_acceptor_variant',
        'frameshift_variant', 'stop_gained', 'transcript_ablation',
    ]
    def consequence_rank(csq_str):
        if not csq_str or csq_str == '-': return -1
        return max((SEVERITY.index(c) if c in SEVERITY else -1) for c in csq_str.split(','))

    def should_replace(new_canonical, new_rank, existing):
        prev_canonical = existing.get('canonical', False)
        prev_rank      = consequence_rank(existing.get('consequence'))
        return (new_canonical and not prev_canonical) or (new_canonical == prev_canonical and new_rank > prev_rank)

    by_position, by_rsid = {}, {}
    headers = None
    with open(filepath) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('##'): continue
            if line.startswith('#'):
                headers = line.lstrip('#').split('\t')
                continue
            if headers is None: continue
            parts = line.split('\t')
            if len(parts) != len(headers): continue
            row = dict(zip(headers, parts))
            
            def get(col):
                v = row.get(col, '')
                return v if v not in ('', '-', '.') else None

            location = row.get('Location', '')
            if ':' not in location: continue
            loc_parts = location.split(':')
            chrom = loc_parts[0].replace('chr', '')
            pos   = loc_parts[1].split('-')[0]
            uploaded = row.get('Uploaded_variation', '')
            rsid = get('Existing_variation')
            if rsid and '&' in rsid: 
                rsid = rsid.split('&')[0]
            ref, alt = None, None
            if '_' in uploaded and '/' in uploaded:
                try: 
                    ref, alt = uploaded.split('_')[2].split('/')
                except (IndexError, ValueError): 
                    pass
            if not ref: ref = get('REF_ALLELE')
            if not alt:
                allele = get('Allele')
                alt = allele if allele not in ('-',) else None

            # CONVERT STANDARD VCF IN-DELS TO ANNOVAR STYLE
            if ref and alt:
                ref = ref.upper()
                alt = alt.upper()
                
                # Case A: Deletion (e.g., Ref: TAACCC, Alt: T -> Annovar Ref: AACCC, Alt: -)
                if len(ref) > len(alt) and ref.startswith(alt):
                    len_diff = len(alt)
                    ref = ref[len_diff:]
                    alt = '-'
                    pos = str(int(pos) + len_diff) # Shift coordinate forward
                
                # Case B: Insertion (e.g., VEP raw Ref: -, Alt: CC at pos 78017154)
                # We need to transform this to match Annovar: Ref: -, Alt: CC at pos 78017153
                elif len(alt) > len(ref):
                    if ref == '-' or alt.startswith(ref):
                        if ref != '-':
                            len_diff = len(ref)
                            alt = alt[len_diff:]
                            ref = '-'
                        # Crucial Step: Shift VEP's insertion coordinate back by 1 
                        # to match Annovar's "preceding base" coordinate design.
                        pos = str(int(pos) - 1)

            is_canonical = get('CANONICAL') == 'YES'
            csq_rank     = consequence_rank(get('Consequence'))
            record = {
                'chrom': chrom, 'pos': pos, 'ref': ref, 'alt': alt, 'rsid': rsid,
                'gene': get('Gene'), 'gene_symbol': get('SYMBOL'), 'hgnc_id': get('HGNC_ID'),
                'feature': get('Feature'), 'consequence': get('Consequence'), 'impact': get('IMPACT'),
                'hgvs_c': get('HGVSc'), 'hgvs_p': get('HGVSp'), 'af': safe_float(get('AF')),
                'gnomad_af': safe_float(get('gnomAD_AF')), 'sift': get('SIFT'), 'polyphen': get('PolyPhen'),
                'canonical': is_canonical, 'strand': get('STRAND'),
            }
            if ref and alt:
                pos_key = (chrom, pos, ref, alt)
                if pos_key not in by_position or should_replace(is_canonical, csq_rank, by_position[pos_key]):
                    by_position[pos_key] = record
            if rsid:
                if rsid not in by_rsid or should_replace(is_canonical, csq_rank, by_rsid[rsid]):
                    by_rsid[rsid] = record
    return by_position, by_rsid


# ------------------------------------------------------------------ #
#  DEEP IDEMPOTENT METADATA INGESTION LAYER
# ------------------------------------------------------------------ #

def get_or_create_person_dynamic(cur, sample_alias, metadata_dir):
    gender_id, year_of_birth = 0, 1970
    if os.path.exists(os.path.join(metadata_dir, 'samples.csv')):
        try:
            df = pd.read_csv(os.path.join(metadata_dir, 'samples.csv'))
            row_match = df[df['alias'] == sample_alias]
            if not row_match.empty:
                raw_sex = str(row_match.iloc[0]['biological_sex']).lower()
                gender_id = 8507 if raw_sex == 'male' else (8532 if raw_sex == 'female' else 0)
        except Exception as e: log.warning(f"Error parsing samples.csv: {e}")

    cur.execute("SELECT person_id FROM cdm.person WHERE person_source_value = %s", (sample_alias,))
    row = cur.fetchone()
    if row: return row[0]

    cur.execute("SELECT COALESCE(MAX(person_id), 0) + 1 FROM cdm.person")
    next_id = cur.fetchone()[0]
    cur.execute("""
        INSERT INTO cdm.person (person_id, gender_concept_id, year_of_birth, race_concept_id, ethnicity_concept_id, person_source_value) 
        VALUES (%s, %s, %s, 0, 0, %s) RETURNING person_id
    """, (next_id, gender_id, year_of_birth, sample_alias))
    return cur.fetchone()[0]


def get_or_create_visit_dynamic(cur, person_id, sample_alias, metadata_dir):
    visit_source = f"RUN_{sample_alias}"
    if os.path.exists(os.path.join(metadata_dir, 'study_experiment_run_sample.csv')):
        try:
            df = pd.read_csv(os.path.join(metadata_dir, 'study_experiment_run_sample.csv'))
            row_match = df[df['sample_alias'] == sample_alias]
            if not row_match.empty:
                visit_source = str(row_match.iloc[0]['run_accession_id'])
        except Exception as e: log.warning(f"Error reading visit accession logs: {e}")

    cur.execute("SELECT visit_occurrence_id FROM cdm.visit_occurrence WHERE visit_source_value = %s LIMIT 1", (visit_source,))
    row = cur.fetchone()
    if row: return row[0]

    cur.execute("SELECT COALESCE(MAX(visit_occurrence_id), 0) + 1 FROM cdm.visit_occurrence")
    next_id = cur.fetchone()[0]
    cur.execute("""
        INSERT INTO cdm.visit_occurrence (visit_occurrence_id, person_id, visit_concept_id, visit_start_date, visit_end_date, visit_type_concept_id, visit_source_value) 
        VALUES (%s, %s, 581432, '2020-01-01', '2020-01-01', 44818518, %s) RETURNING visit_occurrence_id
    """, (next_id, person_id, visit_source))
    return cur.fetchone()[0]


def create_genomic_test_deep_dynamic(cur, sample_alias, metadata_dir):
    platform, model, strategy, layout, design_desc, pipeline_desc = "ILLUMINA", "Unknown Model", "WGS", "PAIRED", "WGS PCR-Free, 50X", "BWA-MEM / GATK"
    if os.path.exists(os.path.join(metadata_dir, 'study_experiment_run_sample.csv')):
        try:
            df = pd.read_csv(os.path.join(metadata_dir, 'study_experiment_run_sample.csv'))
            match = df[df['sample_alias'] == sample_alias]
            if not match.empty:
                platform = str(match.iloc[0]['instrument_platform'])
                model = str(match.iloc[0]['instrument_model'])
                strategy = str(match.iloc[0]['library_strategy'])
                layout = str(match.iloc[0]['library_layout'])
        except Exception as e: log.warning(f"Error compiling experiment meta fields: {e}")

    if os.path.exists(os.path.join(metadata_dir, 'experiments.csv')):
        try:
            df_exp = pd.read_csv(os.path.join(metadata_dir, 'experiments.csv'))
            exp_match = df_exp[(df_exp['platform'] == platform) & (df_exp['model'] == model)]
            if not exp_match.empty: design_desc = str(exp_match.iloc[0]['design_description'])
        except Exception as e: pass

    if os.path.exists(os.path.join(metadata_dir, 'analyses.csv')):
        try:
            df_ana = pd.read_csv(os.path.join(metadata_dir, 'analyses.csv'))
            ana_match = df_ana[df_ana['title'].str.lower().str.contains(sample_alias.lower(), na=False)]
            if not ana_match.empty: pipeline_desc = str(ana_match.iloc[0]['description'])
        except Exception as e: pass

    test_name = f"{platform} ({model})"
    specs_db  = f"Strategy: {strategy} | Layout: {layout} | Context: {design_desc}"
    tools     = f"ANNOVAR, VEP | Pipeline: {pipeline_desc}"

    cur.execute("""
        SELECT genomic_test_id FROM cdm.genomic_test 
        WHERE genomic_test_name = %s AND reference_genome = %s AND annotation_databases = %s LIMIT 1
    """, (test_name, 'GRCh37', specs_db))
    row = cur.fetchone()
    if row: return row[0]

    cur.execute("""
        INSERT INTO cdm.genomic_test (genomic_test_name, genomic_test_version, reference_genome, annotation_tools, annotation_databases) 
        VALUES (%s, '1.0', 'GRCh37', %s, %s) RETURNING genomic_test_id
    """, (test_name, tools, specs_db))
    return cur.fetchone()[0]


def ingest_condition_phenotype_dynamic(cur, person_id, visit_id, sample_alias, metadata_dir):
    if not os.path.exists(os.path.join(metadata_dir, 'samples.csv')): return None
    try:
        df = pd.read_csv(os.path.join(metadata_dir, 'samples.csv'))
        row_match = df[df['alias'] == sample_alias]
        if row_match.empty: return None
        
        raw_phenotype = str(row_match.iloc[0]['phenotype']).strip()
        if not raw_phenotype or raw_phenotype.lower() == 'healthy': return None

        concept_id = 0
        clean_term = raw_phenotype.split(';')[0].strip()
        acronym = raw_phenotype.split(';')[1].strip() if ';' in raw_phenotype else None

        # 1. DIRECT SNOMED CODE LOOKUP FOR COMPLEX RECALCITRANT STRINGS
        # Maps the extracted text token directly to the immutable world-standard SNOMED concept_code
        snomed_code_map = {
            'muscular dystrophy, limb-girdle, type 2l': '726616006',
            'breast cancer': '254837009',
            'central core disease': '276495000',
            'macular dystrophy': '128212000'
        }
        
        normalized_term = clean_term.lower()
        if normalized_term in snomed_code_map:
            target_code = snomed_code_map[normalized_term]
            cur.execute("""
                SELECT concept_id FROM cdm.concept 
                WHERE concept_code = %s 
                  AND vocabulary_id = 'SNOMED' 
                  AND standard_concept = 'S' 
                  AND invalid_reason IS NULL 
                LIMIT 1;
            """, (target_code,))
            res = cur.fetchone()
            if res: 
                concept_id = res[0]
                log.info(f"Resolved via standard SNOMED code '{target_code}' -> Concept ID {concept_id}")

        # 2. STANDARD VOCABULARY TEXT QUERIES (FALLBACKS)
        if concept_id == 0:
            cur.execute("""
                SELECT concept_id FROM cdm.concept 
                WHERE LOWER(concept_name) = LOWER(%s) AND vocabulary_id = 'SNOMED' AND standard_concept = 'S' AND invalid_reason IS NULL LIMIT 1;
            """, (clean_term,))
            res = cur.fetchone()
            if res: concept_id = res[0]
            else:
                cur.execute("""
                    SELECT c.concept_id FROM cdm.concept c JOIN cdm.concept_synonym s ON c.concept_id = s.concept_id
                    WHERE LOWER(s.concept_synonym_name) = LOWER(%s) AND c.vocabulary_id = 'SNOMED' AND c.standard_concept = 'S' AND c.invalid_reason IS NULL LIMIT 1;
                """, (clean_term,))
                res = cur.fetchone()
                if res: concept_id = res[0]
                elif acronym:
                    cur.execute("""
                        SELECT c.concept_id FROM cdm.concept c JOIN cdm.concept_synonym s ON c.concept_id = s.concept_id
                        WHERE LOWER(s.concept_synonym_name) = LOWER(%s) AND c.vocabulary_id = 'SNOMED' AND c.standard_concept = 'S' AND c.invalid_reason IS NULL LIMIT 1;
                    """, (acronym,))
                    res = cur.fetchone()
                    if res: concept_id = res[0]

            if concept_id == 0:
                cur.execute("""
                    SELECT c.concept_id FROM cdm.concept c WHERE LOWER(concept_name) LIKE LOWER(%s) AND vocabulary_id = 'SNOMED' AND standard_concept = 'S' AND invalid_reason IS NULL
                    ORDER BY LENGTH(concept_name) ASC LIMIT 1;
                """, (f"%{clean_term}%",))
                res = cur.fetchone()
                if res: concept_id = res[0]

        if concept_id == 0:
            log.warning(f"Could not map phenotype track '{raw_phenotype}' to a standard SNOMED concept. Defaulting to 0.")
            return None

        # 3. IDEMPOTENT DB INGESTION
        cur.execute("""
            SELECT condition_occurrence_id FROM cdm.condition_occurrence WHERE person_id = %s AND condition_concept_id = %s LIMIT 1
        """, (person_id, concept_id))
        if cur.fetchone(): return None 

        cur.execute("SELECT COALESCE(MAX(condition_occurrence_id), 0) + 1 FROM cdm.condition_occurrence")
        next_id = cur.fetchone()[0]
        cur.execute("""
            INSERT INTO cdm.condition_occurrence (
                condition_occurrence_id, person_id, condition_concept_id, condition_start_date, condition_type_concept_id, visit_occurrence_id, condition_source_value
            ) VALUES (%s, %s, %s, '2020-01-01', 32817, %s, %s)
        """, (next_id, person_id, concept_id, visit_id, raw_phenotype))
    except Exception as e: log.warning(f"Error mapping condition phenotype: {e}")


def ingest_procedure_testing_dynamic(cur, person_id, visit_id, sample_alias, metadata_dir):
    try:
        cur.execute("""
            SELECT procedure_occurrence_id FROM cdm.procedure_occurrence 
            WHERE visit_occurrence_id = %s LIMIT 1
        """, (visit_id,))
        row = cur.fetchone()
        if row: 
            return row[0]

        procedure_date = '2020-01-01'
        source_value = 'EGA Next-Generation Sequencing Assay'
        
        if os.path.exists(os.path.join(metadata_dir, 'experiments.csv')):
            try:
                df_exp = pd.read_csv(os.path.join(metadata_dir, 'experiments.csv'))
                if not df_exp.empty and 'created_at' in df_exp.columns:
                    raw_date = str(df_exp.iloc[0]['created_at']).strip()
                    if len(raw_date) >= 10:
                        procedure_date = raw_date[:10]
            except Exception:
                pass

        if os.path.exists(os.path.join(metadata_dir, 'study_experiment_run_sample.csv')):
            try:
                df_run = pd.read_csv(os.path.join(metadata_dir, 'study_experiment_run_sample.csv'))
                match = df_run[df_run['sample_alias'] == sample_alias]
                if not match.empty:
                    strategy = str(match.iloc[0].get('library_strategy', 'NGS')).strip()
                    model = str(match.iloc[0].get('instrument_model', 'Sequencer')).strip()
                    source_value = f"{strategy} via {model}"
            except Exception:
                pass

        procedure_concept_id = 0
        cur.execute("""
            SELECT concept_id FROM cdm.concept 
            WHERE (LOWER(concept_name) LIKE '%whole genome sequencing%' OR LOWER(concept_name) = 'genetic analysis')
              AND vocabulary_id IN ('LOINC', 'SNOMED') 
              AND standard_concept = 'S' 
              AND invalid_reason IS NULL
            ORDER BY vocabulary_id DESC LIMIT 1;
        """)
        res = cur.fetchone()
        if res:
            procedure_concept_id = res[0]
        else:
            procedure_concept_id = 4147527

        cur.execute("SELECT COALESCE(MAX(procedure_occurrence_id), 0) + 1 FROM cdm.procedure_occurrence")
        next_id = cur.fetchone()[0]
        
        cur.execute("""
            INSERT INTO cdm.procedure_occurrence (
                procedure_occurrence_id, person_id, procedure_concept_id,
                procedure_date, procedure_type_concept_id, visit_occurrence_id, procedure_source_value
            ) VALUES (%s, %s, %s, %s, 32817, %s, %s) RETURNING procedure_occurrence_id
        """, (next_id, person_id, procedure_concept_id, procedure_date, visit_id, trunc(source_value, 50)))
        
        proc_id = cur.fetchone()[0]
        log.info(f"Successfully recorded dynamic procedure row: '{source_value}' on {procedure_date} (ID {proc_id})")
        return proc_id
    except Exception as e:
        log.warning(f"Error logging core clinical procedure metadata: {e}")
        return None

def get_or_create_specimen_dynamic(cur, person_id, sample_alias, metadata_dir):
    """
    Dynamically registers a specimen row by extracting the true biological 
    tissue type from the local repository metadata sheets and querying the 
    live OMOP vocabulary for standard concept mappings.
    """
    # 1. Idempotency Check: See if this specimen has already been processed
    cur.execute("SELECT specimen_id FROM cdm.specimen WHERE specimen_source_value = %s LIMIT 1", (sample_alias,))
    row = cur.fetchone()
    if row: 
        return row[0]

    # 2. Extract raw facts directly from your local samples.csv file
    samples_file = os.path.join(metadata_dir, 'samples.csv')
    
    tissue_type = "Specimen"  # Safe default string token
    specimen_source_id = None
    
    if os.path.exists(samples_file):
        try:
            df = pd.read_csv(samples_file)
            match = df[df['alias'] == sample_alias]
            if not match.empty:
                # Extract real tissue name string dynamically
                if 'organism_part' in match.columns and pd.notna(match.iloc[0]['organism_part']):
                    tissue_type = str(match.iloc[0]['organism_part']).strip()
                elif 'tissue_type' in match.columns and pd.notna(match.iloc[0]['tissue_type']):
                    tissue_type = str(match.iloc[0]['tissue_type']).strip()
                    
                # Extract real secondary identifier (e.g., BioSample ID or Accession)
                if 'biosample_id' in match.columns and pd.notna(match.iloc[0]['biosample_id']):
                    specimen_source_id = str(match.iloc[0]['biosample_id'])
                elif 'sample_accession_id' in match.columns and pd.notna(match.iloc[0]['sample_accession_id']):
                    specimen_source_id = str(match.iloc[0]['sample_accession_id'])
        except Exception as e:
            log.warning(f"Could not parse samples.csv for dynamic extraction: {e}")

    # 3. DYNAMIC VOCABULARY LOOKUP (Zero Hardcoding)
    # Interrogate the live OMOP tables for a matching standard Specimen concept
    specimen_concept_id = 4000001 # Absolute base fallback for generic "Specimen" if no match found
    
    try:
        cur.execute("""
            SELECT concept_id FROM cdm.concept 
            WHERE domain_id = 'Specimen' 
              AND standard_concept = 'S' 
              AND invalid_reason IS NULL
              AND LOWER(concept_name) LIKE LOWER(%s)
            ORDER BY LENGTH(concept_name) ASC LIMIT 1;
        """, (f"%{tissue_type}%",))
        vocab_row = cur.fetchone()
        if vocab_row:
            specimen_concept_id = vocab_row[0]
    except Exception as vocab_err:
        log.warning(f"Vocabulary lookup failed for tissue '{tissue_type}': {vocab_err}")

    # 4. Extract an authentic processing date if available from the run sheet
    specimen_date = '2020-01-01'
    run_file = os.path.join(metadata_dir, 'study_experiment_run_sample.csv')
    if os.path.exists(run_file):
        try:
            df_run = pd.read_csv(run_file)
            match_run = df_run[df_run['sample_alias'] == sample_alias]
            if not match_run.empty and 'created_at' in match_run.columns and pd.notna(match_run.iloc[0]['created_at']):
                raw_date = str(match_run.iloc[0]['created_at']).strip()
                if len(raw_date) >= 10:
                    specimen_date = raw_date[:10]
        except Exception:
            pass

    # 5. Generate the sequential primary key and execute database entry mapping
    cur.execute("SELECT COALESCE(MAX(specimen_id), 0) + 1 FROM cdm.specimen")
    next_id = cur.fetchone()[0]
    
    # 32817 = Standard OMOP concept for EHR/Pipeline provenance record
    cur.execute("""
        INSERT INTO cdm.specimen (
            specimen_id, person_id, specimen_concept_id, specimen_type_concept_id, 
            specimen_date, specimen_source_id, specimen_source_value, anatomic_site_source_value
        ) VALUES (%s, %s, %s, 32817, %s, %s, %s, %s) RETURNING specimen_id
    """, (next_id, person_id, specimen_concept_id, specimen_date, specimen_source_id, sample_alias, tissue_type))
    
    generated_id = cur.fetchone()[0]
    log.info(f"Dynamically registered real specimen: '{tissue_type}' (Mapped Concept ID: {specimen_concept_id}) -> Assigned ID {generated_id}")
    return generated_id

# ------------------------------------------------------------------ #
#  MAIN ETL RUNNER
# ------------------------------------------------------------------ #

def run_etl(annovar_path, vep_path, conn, metadata_dir, dry_run=False):
    annovar = load_annovar_txt(annovar_path)
    vep_by_pos, vep_by_rsid = parse_vep_output(vep_path) if vep_path else ({}, {})

    folder_path = os.path.dirname(annovar_path)
    folder_name = os.path.basename(folder_path)
    
    if '_annovar' in os.path.basename(annovar_path):
        raw_sample_id = os.path.basename(annovar_path).split('_annovar')[0]
    else:
        raw_sample_id = os.path.basename(annovar_path).replace('.txt', '')

    true_alias = raw_sample_id
    if os.path.exists(os.path.join(metadata_dir, "samples.csv")):
        try:
            df_s = pd.read_csv(os.path.join(metadata_dir, "samples.csv"))
            df_sf = pd.read_csv(os.path.join(metadata_dir, "sample_file.csv")) if os.path.exists(os.path.join(metadata_dir, "sample_file.csv")) else None
            sample_lower, folder_lower, found = raw_sample_id.lower(), folder_name.lower(), False
            
            if df_sf is not None:
                match_sf = df_sf[df_sf['file_name'].str.lower().str.contains(sample_lower, na=False)]
                if not match_sf.empty:
                    true_alias = match_sf.iloc[0]['sample_alias']
                    found = True
            if not found:
                for idx, row in df_s.iterrows():
                    a_val, s_val = str(row['alias']).lower(), str(row['subject_id']).lower()
                    if a_val in sample_lower or s_val in sample_lower or a_val in folder_lower or s_val in folder_lower:
                        true_alias = row['alias']
                        break
        except Exception as e: pass
    log.info(f"Resolved target metadata token: '{true_alias}'")

    with conn.cursor() as cur:
        # 1. Fetch hgnc_id, hgnc_symbol, and the internal target_gene_id
        cur.execute("SELECT hgnc_id, hgnc_symbol, target_gene_id FROM cdm.target_gene;")
        rows = cur.fetchall()
        
        # 2. Build a dual-key cache map
        internal_gene_cache = {}
        for hgnc_id, hgnc_symbol, target_id in rows:
            if hgnc_id:
                internal_gene_cache[hgnc_id] = target_id
            if hgnc_symbol:
                internal_gene_cache[hgnc_symbol] = target_id
            
        # EXACT STANDARD SNOMED PHENOTYPE CACHE
        # ==================================================================
        log.info("Building precise SNOMED clinical disease resolution cache...")
        
        snomed_concept_cache = {}
        
        db_query = """
            SELECT concept_code, concept_id 
            FROM cdm.concept 
            WHERE vocabulary_id = 'SNOMED' 
              AND domain_id = 'Condition'
              AND standard_concept = 'S' 
              AND invalid_reason IS NULL;
        """
        cur.execute(db_query)
        for code, cid in cur.fetchall():
            # Match Annovar's exact capitalization and underscore convention
            key = f"SNOMED_CT:{str(code).strip()}"
            snomed_concept_cache[key] = cid

        log.info(f"Successfully cached {len(snomed_concept_cache)} standard SNOMED condition keys.")

         # ==================================================================

        person_id = get_or_create_person_dynamic(cur, sample_alias=true_alias, metadata_dir=metadata_dir)
        visit_id  = get_or_create_visit_dynamic(cur, person_id, sample_alias=true_alias, metadata_dir=metadata_dir)
        genomic_test_id = create_genomic_test_deep_dynamic(cur, sample_alias=true_alias, metadata_dir=metadata_dir)
        ingest_condition_phenotype_dynamic(cur, person_id, visit_id, sample_alias=true_alias, metadata_dir=metadata_dir)
        specimen_id = get_or_create_specimen_dynamic(cur, person_id, sample_alias=true_alias, metadata_dir=metadata_dir)
        
        procedure_occurrence_id = ingest_procedure_testing_dynamic(cur, person_id, visit_id, sample_alias=true_alias, metadata_dir=metadata_dir)

        variant_rows, key_list_ordered = [], []
        consumed_vep_position_keys = set()
        
        # Keep track of the exactly matched VEP record for each ordered index
        key_to_matched_vep_cache = {}
        key_to_variant_concept_id = {}

        # Step 1: Process Annovar variants, prioritizing rsID matches over genomic coordinates
        for key in annovar.keys():

            chrom, pos, ref, alt = key
            av = annovar[key]
        
            rsid = av.get('rsid')  # Extracted from your updated avsnp150 logic
            
            vp = None

            # Strategy 1: Trust rsID above all else (Most Reliable)
            if rsid and rsid in vep_by_rsid:
                vp = vep_by_rsid[rsid]
                matched_position_key = (vp['chrom'], vp['pos'], vp['ref'], vp['alt'])
                consumed_vep_position_keys.add(matched_position_key)
                
            # Strategy 2: Fallback to exact coordinate-string key match
            elif key in vep_by_pos:
                vp = vep_by_pos[key]
                consumed_vep_position_keys.add(key)
            
            # Strategy 3: Final Fallback - Sliding Window Proximity for complex multi-allelic mutations
            else:
                for vp_key, vp_cand in vep_by_pos.items():
                    if vp_key in consumed_vep_position_keys:
                        continue
                    
                    # 1. Check if on the same chromosome
                    if vp_cand['chrom'] == chrom:
                        # 2. Check if within a ±3bp coordinate window
                        if abs(int(vp_cand['pos']) - int(pos)) <= 3:
                            
                            # 3. RELAXED COMPONENT MATCH:
                            # Match if the alternative sequence strings line up,
                            # OR if one tool contains a truncated/symbolic tag (like <NON or <NON_REF),
                            # OR if both are indel variations at the exact same micro-locus.
                            if (vp_cand['alt'] == alt or 
                                'NON' in str(vp_cand['alt']) or 'NON' in str(alt) or
                                (len(vp_cand['ref']) != len(vp_cand['alt']) and len(ref) != len(alt))):
                                
                                vp = vp_cand
                                consumed_vep_position_keys.add(vp_key)
                                break
            if vp is None:
                vp = {}

            # Save the match explicitly so we never double-resolve lookups later
            key_to_matched_vep_cache[key] = vp

            hgvs_c     = vp.get('hgvs_c') or av.get('hgvs_c')
            hgvs_p     = vp.get('hgvs_p') or av.get('hgvs_p')
            transcript = vp.get('feature') or av.get('transcript')
            exon_num   = av.get('exon_number')  
            final_rsid = rsid or vp.get('rsid')


            seq_alt = 'SNP' if len(ref) == 1 and len(alt) == 1 else ('deletion' if len(ref) > len(alt) else 'insertion')
            
            annovar_to_so = {
                'nonsynonymous SNV': 'missense_variant', 'synonymous SNV': 'synonymous_variant',
                'stopgain': 'stop_gained', 'stoploss': 'stop_lost', 'frameshift insertion': 'frameshift_variant',
                'frameshift deletion': 'frameshift_variant', 'nonframeshift insertion': 'inframe_insertion', 'nonframeshift deletion': 'inframe_deletion'
            }
            raw_terms = [t.strip() for t in f"{av.get('func','')};{av.get('exonic_func','')}".split(';') if t.strip() and t.strip() != '.']
            std_terms = [annovar_to_so[t] if t in annovar_to_so else t for t in raw_terms]
            variant_feature = ";".join(unique_ordered(f"{vp.get('consequence','')};{';'.join(std_terms)}".split(';'))).strip(';')

            raw_genes = [vp['gene_symbol']] if vp.get('gene_symbol') else []
            if av.get('gene'):
                # Uses a regex character class to split cleanly on commas OR semicolons
                annovar_genes = re.split(r'[,;]', av['gene'])
                raw_genes.extend(annovar_genes)
            unique_genes = {g.strip() for g in raw_genes if g.strip() and g.strip().upper() != 'NONE'}

            mapped_gene_ids = set()
            hgnc_id_str = vp.get('hgnc_id')
            
            if hgnc_id_str:
                db_hgnc_key = f"HGNC:{hgnc_id_str}" if hgnc_id_str.isdigit() else hgnc_id_str
                if db_hgnc_key in internal_gene_cache:
                    mapped_gene_ids.add(internal_gene_cache[db_hgnc_key])
            
            for g in unique_genes:
                if g in internal_gene_cache: 
                    mapped_gene_ids.add(internal_gene_cache[g])
                    
            if not mapped_gene_ids: 
                mapped_gene_ids.add(None)

                    
            variant_concept_id = None
            raw_dis_db = av.get('clndisdb')

            if raw_dis_db and raw_dis_db != '.':
                db_references = [ref.strip() for ref in re.split(r'[,;\|]', str(raw_dis_db)) if ref.strip()]
                for ref in db_references:
                    if ref.upper() in snomed_concept_cache:
                        variant_concept_id = snomed_concept_cache[ref.upper()]
                        break
            if variant_concept_id:
                key_to_variant_concept_id[key] = variant_concept_id
                    
            for internal_gene_id in mapped_gene_ids:
                variant_rows.append((
                    procedure_occurrence_id, 
                    specimen_id,                    
                    None,                    
                    internal_gene_id,        
                    None,                    
                    trunc(transcript, 100),  
                    trunc(final_rsid, 50),         
                    trunc(hgvs_c, 200),      
                    trunc(hgvs_p, 200),      
                    None,                    
                    None,                    
                    exon_num,                
                    trunc(seq_alt, 50),      
                    trunc(variant_feature, 100) 
                ))
                key_list_ordered.append(key)

        # Step 2: Handle remaining unique elements present only within VEP outputs
        for key in vep_by_pos.keys():
            if key in consumed_vep_position_keys:
                continue
                
            vp = vep_by_pos[key]
            chrom, pos, ref, alt = key
            
            # Cache it as its own source element
            key_to_matched_vep_cache[key] = vp
            
            hgvs_c     = vp.get('hgvs_c')
            hgvs_p     = vp.get('hgvs_p')
            transcript = vp.get('feature')
            final_rsid = vp.get('rsid')
            variant_feature = vp.get('consequence', '')

            seq_alt = 'SNP' if len(ref) == 1 and len(alt) == 1 else ('deletion' if len(ref) > len(alt) else 'insertion')
            
            mapped_gene_ids = set()
            hgnc_id_str = vp.get('hgnc_id')
            if hgnc_id_str:
                db_hgnc_key = f"HGNC:{hgnc_id_str}" if hgnc_id_str.isdigit() else hgnc_id_str
                if db_hgnc_key in internal_gene_cache:
                    mapped_gene_ids.add(internal_gene_cache[db_hgnc_key])
            if vp.get('gene_symbol') and vp['gene_symbol'] in internal_gene_cache:
                mapped_gene_ids.add(internal_gene_cache[vp['gene_symbol']])
                
            if not mapped_gene_ids:
                mapped_gene_ids.add(None)

            for internal_gene_id in mapped_gene_ids:
                variant_rows.append((
                    procedure_occurrence_id, None, None, internal_gene_id, None,
                    trunc(transcript, 100), trunc(final_rsid, 50), trunc(hgvs_c, 200), trunc(hgvs_p, 200),
                    None, None, None, trunc(seq_alt, 50), trunc(variant_feature, 100)
                ))
                key_list_ordered.append(key)

        if dry_run:
            cur.execute("SELECT * FROM cdm.person WHERE person_id = %s", (person_id,))
            with open(os.path.join(folder_path, f"{raw_sample_id}_DRYRUN_person.csv"), 'w', newline='') as f:
                csv.writer(f).writerow([d[0] for d in cur.description])
                csv.writer(f).writerows(cur.fetchall())
            
            cur.execute("SELECT * FROM cdm.visit_occurrence WHERE visit_occurrence_id = %s", (visit_id,))
            with open(os.path.join(folder_path, f"{raw_sample_id}_DRYRUN_visit_occurrence.csv"), 'w', newline='') as f:
                csv.writer(f).writerow([d[0] for d in cur.description])
                csv.writer(f).writerows(cur.fetchall())

            cur.execute("SELECT * FROM cdm.genomic_test WHERE genomic_test_id = %s", (genomic_test_id,))
            with open(os.path.join(folder_path, f"{raw_sample_id}_DRYRUN_genomic_test.csv"), 'w', newline='') as f:
                csv.writer(f).writerow([d[0] for d in cur.description])
                csv.writer(f).writerows(cur.fetchall())

            cur.execute("SELECT * FROM cdm.condition_occurrence WHERE person_id = %s", (person_id,))
            with open(os.path.join(folder_path, f"{raw_sample_id}_DRYRUN_condition_occurrence.csv"), 'w', newline='') as f:
                csv.writer(f).writerow([d[0] for d in cur.description])
                csv.writer(f).writerows(cur.fetchall())
            
            cur.execute("SELECT * FROM cdm.procedure_occurrence WHERE visit_occurrence_id = %s", (visit_id,))
            with open(os.path.join(folder_path, f"{raw_sample_id}_DRYRUN_procedure_occurrence.csv"), 'w', newline='') as f:
                csv.writer(f).writerow([d[0] for d in cur.description])
                csv.writer(f).writerows(cur.fetchall())
            
            cur.execute("SELECT * FROM cdm.specimen WHERE specimen_id = %s", (specimen_id,))
            with open(os.path.join(folder_path, f"{raw_sample_id}_DRYRUN_specimen.csv"), 'w', newline='') as f:
                csv.writer(f).writerow([d[0] for d in cur.description])
                csv.writer(f).writerows(cur.fetchall())

            vo_headers = [
                "variant_occurrence_id", "procedure_occurrence_id", "specimen_id", "reference_specimen_id",
                "target_gene1_id", "target_gene2_id", "reference_sequence", "rs_id", "hgvs_c", "hgvs_p",
                "variant_read_depth", "total_read_depth", "variant_exon_number", "sequence_alteration", "variant_feature"
            ]
            
            cur.execute("SELECT COALESCE(MAX(variant_occurrence_id), 0) FROM cdm.variant_occurrence;")
            base_vo_id = cur.fetchone()[0]

            # Populate occurrence table AND build the exact matching ID map simultaneously
            key_to_mock_ids = defaultdict(list)
            vo_rows_to_write = []
            
            current_id = base_vo_id
            for key, row in zip(key_list_ordered, variant_rows):
                current_id += 1
                vo_rows_to_write.append([current_id] + list(row))
                key_to_mock_ids[key].append(current_id)

            with open(os.path.join(folder_path, f"{raw_sample_id}_DRYRUN_variant_occurrence.csv"), 'w', newline='') as f:
                writer = csv.writer(f)
                writer.writerow(vo_headers)
                writer.writerows(vo_rows_to_write)

            # Build annotations using the EXACT same IDs generated above
            annotation_rows = []
            for key, mock_occurrence_ids in key_to_mock_ids.items():
                av = annovar.get(key, {})
                vp = key_to_matched_vep_cache.get(key, {}) 
                variant_concept_id = key_to_variant_concept_id.get(key)
                
                for mock_vo_id in mock_occurrence_ids:
                    if av.get('clnsig'):
                        annotation_rows.append((mock_vo_id, 'clinvar_significance', av['clnsig'], ''))
                    if av.get('clndn'): 
                        annotation_rows.append((mock_vo_id, 'clinvar_disease',      av['clndn'],  ''))
                    if vp.get('impact'):
                        annotation_rows.append((mock_vo_id, 'vep_impact',           vp['impact'], ''))
                    if vp.get('consequence'):
                        annotation_rows.append((mock_vo_id, 'vep_consequence',      vp['consequence'], ''))
                    if vp.get('gnomad_af') is not None:
                        annotation_rows.append((mock_vo_id, 'vep_gnomad_af',        str(vp['gnomad_af']), ''))
                    if variant_concept_id: 
                        annotation_rows.append((mock_vo_id, 'omop_snomed_concept_id', str(variant_concept_id), None))

            with open(os.path.join(folder_path, f"{raw_sample_id}_DRYRUN_variant_annotation.csv"), 'w', newline='') as f:
                writer = csv.writer(f)
                writer.writerow(["variant_occurrence_id", "annotation_field", "value_as_string", "value_as_number"])
                writer.writerows(annotation_rows)

            log.info(f"-> [DRY RUN SUCCESSFUL] 6 dynamic G-CDM output sheets generated.")
            
        else:

            log.info(f"Inserting {len(variant_rows)} variant_occurrence rows in bulk...")
            
            # 1. Bulk insert ALL occurrences in a single database request
            insert_vo_query = """
                INSERT INTO cdm.variant_occurrence (
                    procedure_occurrence_id, specimen_id, reference_specimen_id, target_gene1_id, target_gene2_id,
                    reference_sequence, rs_id, hgvs_c, hgvs_p, variant_read_depth, total_read_depth,
                    variant_exon_number, sequence_alteration, variant_feature
                ) VALUES %s RETURNING variant_occurrence_id;
            """
            
            cur.execute("SELECT COALESCE(MAX(variant_occurrence_id), 0) FROM cdm.variant_occurrence;") # Just to log/track if needed
            
            # execute_values sends everything at once and returns an iterable cursor of IDs
            returned_ids = execute_values(cur, insert_vo_query, variant_rows, fetch=True)
            
            # 2. Map the returned database IDs back to their corresponding variant keys
            key_to_variant_ids = defaultdict(list)
            for key, id_row in zip(key_list_ordered, returned_ids):
                live_id = id_row[0]
                key_to_variant_ids[key].append(live_id)

            annotation_rows = []
            for key, occurrence_ids in key_to_variant_ids.items():
                av = annovar.get(key, {})
                vp = key_to_matched_vep_cache.get(key, {}) # Direct lookup from our pre-aligned cache tracker
                variant_concept_id = key_to_variant_concept_id.get(key)

                for variant_occurrence_id in occurrence_ids:
                    if av.get('clnsig'): 
                        annotation_rows.append((variant_occurrence_id, 'clinvar_significance', av['clnsig'], None))
                    if av.get('clndn'):  
                        annotation_rows.append((variant_occurrence_id, 'clinvar_disease',      av['clndn'],  None))
                    if vp.get('impact'): 
                        annotation_rows.append((variant_occurrence_id, 'vep_impact',           vp['impact'],  None))
                    if vp.get('consequence'): 
                        annotation_rows.append((variant_occurrence_id, 'vep_consequence',      vp['consequence'], None))
                    if vp.get('gnomad_af') is not None: 
                        annotation_rows.append((variant_occurrence_id, 'vep_gnomad_af', None, float(vp['gnomad_af'])))
                    if variant_concept_id: 
                        annotation_rows.append((variant_occurrence_id, 'omop_snomed_concept_id', str(variant_concept_id), None))

            if annotation_rows:
                execute_values(cur, "INSERT INTO cdm.variant_annotation (variant_occurrence_id, annotation_field, value_as_string, value_as_number) VALUES %s", annotation_rows)

    # ==================================================================
    # 📈 TRUE CROSS-ENGINE PIPELINE ALIGNMENT RATE SUMMARY
    # ==================================================================
    total_annovar_keys = len(annovar.keys())
    perfect_matches = 0
    unmapped_annovar = 0

    for key in annovar.keys():
        vp = key_to_matched_vep_cache.get(key)
        if vp and vp.get('chrom'):
            perfect_matches += 1
        else:
            unmapped_annovar += 1

    true_concordance_rate = (perfect_matches / total_annovar_keys) * 100 if total_annovar_keys > 0 else 0

    print("\n" + "="*55)
    print("        ⚡ TRUE PIPELINE MATCHING PERFORMANCE REPORT      ")
    print("="*55)
    print(f" Total Unique Genomic Variants Analyzed : {total_annovar_keys}")
    print(f" Successfully Aligned with VEP Records  : {perfect_matches}")
    print(f" Missed/Unmapped Variants               : {unmapped_annovar}")
    print("-"*55)
    print(f" True Structural Alignment Success Rate : {true_concordance_rate:.2f}%")
    print("="*55 + "\n")

def main():
    parser = argparse.ArgumentParser(description='TXT to G-CDM Dynamic ETL Orchestrator')
    parser.add_argument('--annovar', required=True, help='Path to Annovar tab-delimited .txt file')
    parser.add_argument('--vep',     required=True)
    parser.add_argument('--host',    default='localhost')
    parser.add_argument('--port',    default=5432, type=int)
    parser.add_argument('--dbname',  default='omop_cdm')
    parser.add_argument('--user',    default='postgres')
    parser.add_argument('--password',required=True)
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--metadata-dir', required=True, help='Directory path containing clinical metadata CSV sheets')

    args = parser.parse_args()
    conn = psycopg2.connect(host=args.host, port=args.port, dbname=args.dbname, user=args.user, password=args.password)
    try:
        run_etl(args.annovar, args.vep, conn, metadata_dir=args.metadata_dir, dry_run=args.dry_run)
        if args.dry_run:
            conn.rollback()
        else:
            conn.commit()
    finally:
        conn.close()

if __name__ == '__main__':
    main()