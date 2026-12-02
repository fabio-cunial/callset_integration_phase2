version 1.0


# 
#
workflow CleanIntrachromosomalBnds {
    input {
        File chunk_csv
        Int sequencing_technology
        File tr_bed
        File reference_fai
        String remote_outdir

        String docker_image = "us.gcr.io/broad-dsp-lrma/fcunial/callset_integration_phase2_workpackages"
    }
    parameter_meta {
        chunk_csv: "Format: ID,COVERAGE,PAV_TBI,PAV_VCF_GZ,PBSV_TBI,PBSV_VCF_GZ,SNIFFLES_TBI,SNIFFLES_VCF_GZ"
        sequencing_technology: "0=PacBio, 1=ONT"
        tr_bed: "Assumed to contain at least one record for each standard chromosome"
    }

    call Impl {
        input:
            chunk_csv = chunk_csv,
            sequencing_technology = sequencing_technology,
            tr_bed = tr_bed,
            reference_fai = reference_fai,
            remote_outdir = remote_outdir,
            docker_image = docker_image
    }
    
    output {
    }
}












# 
#
task Impl {
    input {
        File bnd_bcf
        File ultralong_lenient_bcf
        File ultralong_stringent_bcf
        Int truvari_dist_bp = 500
        

        String docker_image
        Int n_cpu = 1
        Int ram_size_gb = 4
        Int disk_size_gb = 10
        Int preemptible_number = 4
    }
    parameter_meta {
    }
    
    String docker_dir = "/callset_integration"

    command <<<
        set -euxo pipefail
        
        TIME_COMMAND="/usr/bin/time --verbose"
        N_SOCKETS="$(lscpu | grep '^Socket(s):' | awk '{print $NF}')"
        N_CORES_PER_SOCKET="$(lscpu | grep '^Core(s) per socket:' | awk '{print $NF}')"
        N_THREADS=$(( 2 * ${N_SOCKETS} * ${N_CORES_PER_SOCKET} ))
        




        # ----------------------- Steps of the pipeline ------------------------

        


        # Puts in canonical form a raw VCF from an SV caller.
        #
        function CanonizeVcf() {
            local SAMPLE_ID=$1
            local CALLER_ID=$2

            mv ${SAMPLE_ID}_${CALLER_ID}.vcf ${SAMPLE_ID}_${CALLER_ID}_in.vcf

            # Ensuring that SVLEN has the correct type for bcftools norm
            bcftools view --header-only ${SAMPLE_ID}_${CALLER_ID}_in.vcf | sed 's/ID=SVLEN,Number=.,/ID=SVLEN,Number=A,/g' > ${SAMPLE_ID}_${CALLER_ID}_header.txt
            ${TIME_COMMAND} bcftools reheader --header ${SAMPLE_ID}_${CALLER_ID}_header.txt --output ${SAMPLE_ID}_${CALLER_ID}_out.vcf ${SAMPLE_ID}_${CALLER_ID}_in.vcf
            rm -f ${SAMPLE_ID}_${CALLER_ID}_in.vcf ; mv ${SAMPLE_ID}_${CALLER_ID}_out.vcf ${SAMPLE_ID}_${CALLER_ID}_in.vcf

            # Splitting multiallelic records into biallelic records
            ${TIME_COMMAND} bcftools norm --multiallelics -any --output-type v ${SAMPLE_ID}_${CALLER_ID}_in.vcf --output ${SAMPLE_ID}_${CALLER_ID}_out.vcf
            rm -f ${SAMPLE_ID}_${CALLER_ID}_in.vcf ; mv ${SAMPLE_ID}_${CALLER_ID}_out.vcf ${SAMPLE_ID}_${CALLER_ID}_in.vcf

            # Removing SNVs and small INDELs to speed up downstream steps
            if [ ${CALLER_ID} = 'pav' ]; then
                ${TIME_COMMAND} bcftools filter --exclude 'SVTYPE="SNV" || ABS(SVLEN)<20' --output-type v ${SAMPLE_ID}_${CALLER_ID}_in.vcf --output ${SAMPLE_ID}_${CALLER_ID}_out.vcf
                rm -f ${SAMPLE_ID}_${CALLER_ID}_in.vcf ; mv ${SAMPLE_ID}_${CALLER_ID}_out.vcf ${SAMPLE_ID}_${CALLER_ID}_in.vcf
            fi

            # Making sure SVLEN and SVTYPE are consistently annotated
            ${TIME_COMMAND} java -cp ~{docker_dir} AddSvtypeSvlen ${SAMPLE_ID}_${CALLER_ID}_in.vcf > ${SAMPLE_ID}_${CALLER_ID}_out.vcf
            rm -f ${SAMPLE_ID}_${CALLER_ID}_in.vcf ; mv ${SAMPLE_ID}_${CALLER_ID}_out.vcf ${SAMPLE_ID}_${CALLER_ID}_in.vcf

            mv ${SAMPLE_ID}_${CALLER_ID}_in.vcf ${SAMPLE_ID}_${CALLER_ID}.vcf
        }
        
        
        


        function Count() {
            local SAMPLE_ID=$1
            local MIN_SV_LENGTH=$2
            local SVTYPE=$3
            local REGIONS_MODE=$4
            
            if [ ${REGIONS_MODE} = "0" ]; then
                local REGIONS_ARG=" "
            elif [ ${REGIONS_MODE} = "1" ]; then
                local REGIONS_ARG="--targets-file tr.bed --targets-overlap pos"
            elif [ ${REGIONS_MODE} = "2" ]; then
                local REGIONS_ARG="--targets-file not_tr.bed --targets-overlap pos"
            fi
            if [ ${SVTYPE} = "BND" -o ${SVTYPE} = "UNK" -o ${SVTYPE} = "SUB" ]; then
                if [ ~{sequencing_technology} -eq 0 ]; then
                    local N_RECORDS_PAV=$(bcftools query --format '%ID\n' --include "SVTYPE='${SVTYPE}'" ${REGIONS_ARG} ${SAMPLE_ID}_pav.vcf | wc -l)
                else
                    local N_RECORDS_PAV="0"
                fi
                local N_RECORDS_PBSV=$(bcftools query --format '%ID\n' --include "SVTYPE='${SVTYPE}'" ${REGIONS_ARG} ${SAMPLE_ID}_pbsv.vcf | wc -l)
                local N_RECORDS_SNIFFLES=$(bcftools query --format '%ID\n' --include "SVTYPE='${SVTYPE}'" ${REGIONS_ARG} ${SAMPLE_ID}_sniffles.vcf | wc -l)
            else
                if [ ~{sequencing_technology} -eq 0 ]; then
                    local N_RECORDS_PAV=$(bcftools query --format '%ID\n' --include "SVTYPE='${SVTYPE}' && ABS(SVLEN)>=${MIN_SV_LENGTH}" ${REGIONS_ARG} ${SAMPLE_ID}_pav.vcf | wc -l)
                else
                    local N_RECORDS_PAV="0"
                fi
                local N_RECORDS_PBSV=$(bcftools query --format '%ID\n' --include "SVTYPE='${SVTYPE}' && ABS(SVLEN)>=${MIN_SV_LENGTH}" ${REGIONS_ARG} ${SAMPLE_ID}_pbsv.vcf | wc -l)
                local N_RECORDS_SNIFFLES=$(bcftools query --format '%ID\n' --include "SVTYPE='${SVTYPE}' && ABS(SVLEN)>=${MIN_SV_LENGTH}" ${REGIONS_ARG} ${SAMPLE_ID}_sniffles.vcf | wc -l)
            fi
            COUNTS="${COUNTS},${N_RECORDS_PAV},${N_RECORDS_PBSV},${N_RECORDS_SNIFFLES}"
        }









        # Removes samples and keeps only intra-chromosomal BNDs in the standard
        # chromosomes.
        #
        function GetIntrachromosomalBnds() {
            local INPUT_BCF=$1
            local OUTPUT_ID=$2

            ${TIME_COMMAND} bcftools view --threads ${N_THREADS} --drop-genotypes --output-type v ${INPUT_BCF} | awk -v mainChrList="${MAIN_CHR_LIST}" '
                BEGIN {
                    FS="\t"; OFS="\t";
                    n=split(mainChrList,tmp," ");
                    for (i=1; i<=n; i++) main[tmp[i]]=1;
                }
                /^#/ { print $0; next }
                {
                    if (!($1 in main)) next;
                    alt=$5;
                    split(alt,altList,",");
                    alt=altList[1];
                    if (split(alt,fields,/[][]/)!=3) next;
                    spec=fields[2];
                    if (!match(spec,/:[0-9]+$/)) next;
                    if (substr(spec,1,RSTART-1)==$1) print $0;
                }' | bgzip -c > ${OUTPUT_ID}.vcf.gz
            tabix -f ${OUTPUT_ID}.vcf.gz
        }


        # Removes samples and creates DUP records for INSDUPs in INS form.
        #
        function PrepareUltralong() {
            local INPUT_BCF=$1
            local OUTPUT_ID=$2

            ${TIME_COMMAND} bcftools view --threads ${N_THREADS} --drop-genotypes --output-type b ${INPUT_BCF} --output ${OUTPUT_ID}_all.bcf
            ${TIME_COMMAND} bcftools view --threads ${N_THREADS} --drop-genotypes --output-type z --include 'SVTYPE="INS" && INFO/INSDUP=1' ${INPUT_BCF} --output ${OUTPUT_ID}_insdups.vcf
            ${TIME_COMMAND} java -cp ~{docker_dir} UltralongInsdups2Dups ${OUTPUT_ID}_insdups.vcf | bcftools sort --threads ${N_THREADS} --output-type b --output ${OUTPUT_ID}_insdups_prime.bcf
            rm -f ${OUTPUT_ID}_insdups.vcf
            ${TIME_COMMAND} bcftools concat --allow-overlaps --output-type z ${OUTPUT_ID}_all.bcf ${OUTPUT_ID}_insdups_prime.bcf --output ${OUTPUT_ID}.vcf.gz
            rm -f ${OUTPUT_ID}_all.bcf* ${OUTPUT_ID}_insdups_prime.bcf*
            tabix -f ${OUTPUT_ID}.vcf.gz
        }


        #
        #
        function GetFps() {
            local BND_VCF_GZ=$1
            local ULTRALONG_LENIENT_VCF_GZ=$2
            local ULTRALONG_STRINGENT_VCF_GZ=$3
            local OUTPUT_ID=$4
            
            rm -rf ./lenient/ ./stringent/
            ${TIME_COMMAND} truvari bench --pick multi --refdist ~{truvari_dist_bp} --bnddist ~{truvari_dist_bp} --max-resolve ${INFINITY} --sizemax ${INFINITY} --comp ${BND_VCF_GZ} --base ${ULTRALONG_LENIENT_VCF_GZ} --output ./${OUTPUT_ID}_lenient/ 
            ${TIME_COMMAND} truvari bench --pick multi --refdist ~{truvari_dist_bp} --bnddist ~{truvari_dist_bp} --max-resolve ${INFINITY} --sizemax ${INFINITY} --comp ${BND_VCF_GZ} --base ${ULTRALONG_STRINGENT_VCF_GZ} --output ./${OUTPUT_ID}_stringent/ 
            bcftools view --header-only ./${OUTPUT_ID}_lenient/fp.vcf.gz > ${OUTPUT_ID}.vcf
            bcftools view --no-header ./${OUTPUT_ID}_lenient/fp.vcf.gz | sort -k3,3 > ${OUTPUT_ID}_lenient.tsv
            bcftools view --no-header ./${OUTPUT_ID}_stringent/fp.vcf.gz | sort -k3,3 > ${OUTPUT_ID}_stringent.tsv
            rm -rf ./${OUTPUT_ID}_lenient/ ./${OUTPUT_ID}_stringent/
            ${TIME_COMMAND} comm -1 -2 ${OUTPUT_ID}_lenient.tsv ${OUTPUT_ID}_stringent.tsv >> ${OUTPUT_ID}.vcf
            rm -f ${OUTPUT_ID}_lenient.tsv ${OUTPUT_ID}_stringent.tsv
        }




        




        # ---------------------------- Main program ----------------------------
        INFINITY="3000000000"
        MAIN_CHR_LIST="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY"

        GetIntrachromosomalBnds ~{bnd_bcf} bnd
        PrepareUltralong ~{ultralong_lenient_bcf} ultralong_lenient
        PrepareUltralong ~{ultralong_stringent_bcf} ultralong_stringent
        GetFps bnd.vcf.gz ultralong_lenient.vcf.gz ultralong_stringent.vcf.gz fps_forward
        
        
        



        
        




        # Initializing BED files
        mv ~{tr_bed} ./tr.bed
        bedtools complement -i tr.bed -g ~{reference_fai} > not_tr.bed

        # Counting
        SV_TYPES_PRIMARY="DEL INS DUP INV"
        SV_TYPES_SECONDARY="BND SUB UNK"
        while read -u 3 LINE || [ -n "${LINE}" ]; do
            SAMPLE_ID=$(echo ${LINE} | cut -d , -f 1)
            COVERAGE=$(echo ${LINE} | cut -d , -f 2)

            # Skipping the sample if it has already been processed
            TEST=$( gsutil ls ~{remote_outdir}/${SAMPLE_ID}.counts || echo "0" )
            if [ ${TEST} != "0" ]; then
                continue
            fi

            # Putting the raw VCFs in canonical form
            LocalizeSample ${SAMPLE_ID} ${LINE}
            CanonizeVcf ${SAMPLE_ID} "pbsv"
            CanonizeVcf ${SAMPLE_ID} "sniffles"
            if [ ~{sequencing_technology} -eq 0 ]; then
                CanonizeVcf ${SAMPLE_ID} "pav"
            fi

            # Counting
            COUNTS="${SAMPLE_ID},${COVERAGE}"
            for SVLEN in 20 50; do
                for REGIONS in 0 1 2; do
                    for SVTYPE in ${SV_TYPES_PRIMARY}; do
                        Count ${SAMPLE_ID} ${SVLEN} ${SVTYPE} ${REGIONS}
                    done
                done
            done
            for REGIONS in 0 1 2; do
                for SVTYPE in ${SV_TYPES_SECONDARY}; do
                    Count ${SAMPLE_ID} 0 ${SVTYPE} ${REGIONS}
                done
            done
            echo "${COUNTS}" > ${SAMPLE_ID}.counts

            # Uploading
            gcloud storage cp ${SAMPLE_ID}.counts ~{remote_outdir}/${SAMPLE_ID}.counts
            DelocalizeSample ${SAMPLE_ID}
            ls -laht
        done 3< ~{chunk_csv}
    >>>

    output {
    }
    runtime {
        docker: docker_image
        cpu: n_cpu
        memory: ram_size_gb + "GB"
        disks: "local-disk " + disk_size_gb + " HDD"
        preemptible: preemptible_number
        zones: "us-central1-a us-central1-b us-central1-c us-central1-f"
    }
}
