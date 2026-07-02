#!/bin/bash




ENV_FILE="$(dirname "$0")/.env"

# Ensure the user has created a .env file
if [ ! -f "$ENV_FILE" ]; then
    echo "❌ Error: Configuration file '.env' not found!" >&2
    echo "Please copy '.env.example' to '.env' and fill in your local settings." >&2
    exit 1
fi

# Load environment variables cleanly, ignoring comments and blank lines
echo "⚙️ Loading configuration settings..."
export $(grep -v '^#' "$ENV_FILE" | grep -v '^$' | xargs)

# Comprehensive validation check to ensure all vital paths and keys are populated
if [ -z "$DB_PASS" ] || [ -z "$TARGET_DIR" ] || [ -z "$ANNOVAR_DIR" ] || [ -z "$ANNOVAR_DB" ] || [ -z "$VEP_MODULES_ROOT" ] || [ -z "$METADATA_CSV_DIR" ]; then
    echo "❌ Error: Configuration incomplete!" >&2
    echo "One or more required variables are missing or empty in your '.env' file." >&2
    echo "Please check: DB_PASS, TARGET_DIR, ANNOVAR_DIR, ANNOVAR_DB, VEP_MODULES_ROOT, and METADATA_CSV_DIR." >&2
    exit 1
fi

echo "✅ Environment verified successfully:"
echo "   -> Target Dataset:   $TARGET_DIR"
echo "   -> METADATA CSV Dir: $METADATA_CSV_DIR"
echo "   -> ANNOVAR Root:     $ANNOVAR_DIR"
echo "   -> VEP Modules Base: $VEP_MODULES_ROOT"
echo "--------------------------------------------------"

if [ ! -d "$TARGET_DIR" ] || [ ! -d "$ANNOVAR_DIR" ]; then
    echo "Error: Directory verification failed."
    exit 1
fi

for subfolder in "$TARGET_DIR"/*; do
    
    if [ -d "$subfolder" ]; then
        
        if [ "$MAX_BATCH_SIZE" -gt 0 ] && [ "$processed_folders_count" -ge "$MAX_BATCH_SIZE" ]; then
            echo "=================================================="
            echo "Batch test limit reached ($MAX_BATCH_SIZE folders). Halting process."
            echo "=================================================="
            break
        fi

        gz_file=$(ls "$subfolder"/*.17.g.vcf.gz 2>/dev/null)
        
        if [ -f "$gz_file" ]; then
            
            ((processed_folders_count++))
            file_name=$(basename "$gz_file")
            sample_id="${file_name%.vcf.gz}"
            
            vcf_file="${gz_file%.gz}"
            filtered_vcf="$subfolder/${sample_id}_filtered.vcf"
            output_vep="$subfolder/${sample_id}_vep.vcf"
            output_annovar_prefix="$subfolder/${sample_id}_annovar"
            annovar_txt_out="${output_annovar_prefix}.${BUILD_VER}_multianno.txt"
            
            echo "=================================================="
            echo "Processing folder ($processed_folders_count/$MAX_BATCH_SIZE): $(basename "$subfolder")"
            echo "Active Target: $file_name"
            echo "=================================================="
            
            # 1. Decompress directly to the disk
            echo "-> Extracting raw gVCF..."
            gzcat "$gz_file" > "$vcf_file"
            
            # 1.5. Filter out non-variant <NON_REF> blocks and homozygous reference rows
            echo "-> Stripping non-variant blocks and filtering with bcftools..."
            bcftools view -v snps,indels -i 'GT="het" || GT="hom"' "$vcf_file" -O u | \
            bcftools view -a --trim-alt-alleles -O v -o "$filtered_vcf"

            # 2. Run Ensembl-VEP analysis using the FILTERED variant-only file
            echo "-> Running Ensembl-VEP annotation..."

            # Dynamically construct the Perl library paths from the .env configuration
            export PERL5LIB="$VEP_MODULES_ROOT/ensembl-io/modules:$VEP_MODULES_ROOT/ensembl/modules:$PERL5LIB"[cite: 2]

            ./ensembl-vep/vep \
                -i "$filtered_vcf" \
                -o "$output_vep" \
                --cache --offline --dir_cache ~/.vep --assembly GRCh37 \
                --cache_version 110 \
                --tab --symbol --af \
                --sift b --polyphen b --canonical \
                --allele_number --hgnc \
                --fields "Uploaded_variation,Location,Allele,ALLELE_NUM,REF_ALLELE,Gene,Feature,Feature_type,Consequence,cDNA_position,CDS_position,Protein_position,Amino_acids,Codons,Existing_variation,IMPACT,STRAND,SYMBOL,CANONICAL,HGVSc,HGVSp,AF,SIFT,PolyPhen,HGNC_ID" \
                --force_overwrite
            
            # 3. Run Annovar analysis using the FILTERED variant-only file
            echo "-> Running Annovar annotation..."
            perl "$ANNOVAR_DIR/table_annovar.pl" \
                "$filtered_vcf" \
                "$ANNOVAR_DB" \
                -buildver "$BUILD_VER" \
                -protocol refGene,exac03,clinvar_20221231,avsnp150 \
                -operation g,f,f,f \
                -out "$output_annovar_prefix" \
                -vcfinput

            # 4. Ingest and Commit immediately into database
            if [ -f "$annovar_txt_out" ] && [ -f "$output_vep" ]; then
                echo "-> Executing Python ETL for current file..."
                python3 src/core_pipeline.py \
                    --annovar "$annovar_txt_out" \
                    --vep "$output_vep" \
                    --host "$DB_HOST" \
                    --port "$DB_PORT" \
                    --dbname "$DB_NAME" \
                    --user "$DB_USER" \
                    --password "$DB_PASS" \
                    --metadata-dir "$METADATA_CSV_DIR" \
                    # --dry-run
            else
                echo "Warning: Skipped ETL phase. Custom annotation reports missing for $sample_id."
            fi

            # 5. Clean up local storage
            echo "-> Freeing uncompressed storage slots..."
            for file in "$subfolder"/*; do
                if [ -f "$file" ]; then
                    filename=$(basename "$file")
                    # Exempt raw archives, checksums, avinput, and ALL csv tables
                    if [[ "$filename" != *.vcf.gz && "$filename" != *.vcf.gz.md5 && "$filename" != *.avinput && "$filename" != *.csv ]]; then
                        rm -f "$file"
                    fi
                fi
            done
            
            echo "Done. Subfolder temporary objects purged."
            echo ""
        else
            echo "Notice: No .gz file found in subfolder $(basename "$subfolder")"
        fi
    fi
done

echo "Batch pipeline run completed."