version 1.0


# Isolates intra-chromosomal BND records in standard chromosomes, that are not 
# similar to breakends from simple calls.
#
workflow CleanIntrachromosomalBnds {
    input {
        File bnd_bcf
        File ultralong_lenient_bcf
        File ultralong_stringent_bcf
        File main_bcf
        File reference_fai

        Int strict_comparison = 1
        Int max_distance_bp = 500

        String docker_image = "us.gcr.io/broad-dsp-lrma/fcunial/callset_integration_phase2_workpackages"
    }
    parameter_meta {
        strict_comparison: "1=in addition to `truvari bench`, runs another comparison that disregards BND orientation."
        max_distance_bp: "Used to compare corresponding breakpoints of two BND records."
    }

    call Impl {
        input:
            bnd_bcf = bnd_bcf,
            ultralong_lenient_bcf = ultralong_lenient_bcf,
            ultralong_stringent_bcf = ultralong_stringent_bcf,
            main_bcf = main_bcf,
            reference_fai = reference_fai,

            strict_comparison = strict_comparison,
            max_distance_bp = max_distance_bp,

            docker_image = docker_image
    }
    
    output {
        File? fp_truvari_vcf = Impl.fp_truvari_vcf
        File? fp_truvari_tbi = Impl.fp_truvari_tbi
        File? fp_strict_vcf = Impl.fp_strict_vcf
        File? fp_strict_tbi = Impl.fp_strict_tbi
    }
}


# Performance on a 2-core, 8GB VM:
#
# COMMAND                               CPU%            TIME            RAM
# bcftools view --drop-genotypes        100%            20m             500M
# FixUltralongRecords                   
# bcftools concat                       160%            20s             50M
# truvari bench                         100%             2m             800M
# CleanIntrachromosomalBnds             100%             5s             300M
#
task Impl {
    input {
        File bnd_bcf
        File ultralong_lenient_bcf
        File ultralong_stringent_bcf
        File main_bcf
        File reference_fai

        Int strict_comparison
        Int max_distance_bp

        String docker_image
        Int n_cpu = 2
        Int ram_size_gb = 4
        Int disk_size_gb = 100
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

        # Removes samples, and keeps only intra-chromosomal BNDs in standard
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
            rm -f ${INPUT_BCF}*
        }


        # Removes samples, removes INS (since they do not create any new ref-ref
        # adjacency), and converts INSDUPs in INS form to DUPs.
        #
        # Remark: we need to fix END for `truvari bench` to work on symbolic 
        # records: https://github.com/ACEnglish/truvari/issues/290
        #
        function PrepareUltralong() {
            local INPUT_BCF=$1
            local OUTPUT_ID=$2

            ${TIME_COMMAND} bcftools view --threads ${N_THREADS} --drop-genotypes --output-type v --include 'INFO/SVTYPE!="INS"' ${INPUT_BCF} --output ${OUTPUT_ID}_tmp.vcf
            date 1>&2
            java -cp ~{docker_dir} FixUltralongRecords ${OUTPUT_ID}_tmp.vcf ~{reference_fai} | bgzip -c > ${OUTPUT_ID}_not_ins.vcf.gz
            date 1>&2
            rm -f ${OUTPUT_ID}_tmp.vcf ; tabix -f ${OUTPUT_ID}_not_ins.vcf.gz

            ${TIME_COMMAND} bcftools view --threads ${N_THREADS} --drop-genotypes --output-type v --include 'INFO/SVTYPE="INS" && INFO/INSDUP=1' ${INPUT_BCF} --output ${OUTPUT_ID}_insdups.vcf
            ${TIME_COMMAND} java -cp ~{docker_dir} UltralongInsdups2Dups ${OUTPUT_ID}_insdups.vcf > ${OUTPUT_ID}_tmp.vcf
            rm -f ${OUTPUT_ID}_insdups.vcf
            date 1>&2
            java -cp ~{docker_dir} FixUltralongRecords ${OUTPUT_ID}_tmp.vcf ~{reference_fai} | bcftools sort --output-type z --write-index --output ${OUTPUT_ID}_insdups.vcf.gz
            date 1>&2
            rm -f ${OUTPUT_ID}_tmp.vcf

            ${TIME_COMMAND} bcftools concat --allow-overlaps --output-type z ${OUTPUT_ID}_not_ins.vcf.gz ${OUTPUT_ID}_insdups.vcf.gz --output ${OUTPUT_ID}.vcf.gz
            rm -f ${OUTPUT_ID}_not_ins.vcf.gz* ${OUTPUT_ID}_insdups.vcf.gz*
            tabix -f ${OUTPUT_ID}.vcf.gz
            rm -f ${INPUT_BCF}*
        }


        # Removes samples, and keeps only long non-INS calls (since INS do not
        # create any new ref-ref adjacency).
        #
        # Remark: some INS may be DUPs, and those would get lost.
        #
        # Remark: we don't need to add INFO/END since all REF and ALT are
        # explicit.
        #
        function PrepareMain() {
            local INPUT_BCF=$1
            local MIN_SV_LENGTH=$2
            local OUTPUT_ID=$3

            ${TIME_COMMAND} bcftools view --threads ${N_THREADS} --drop-genotypes --include 'INFO/SVTYPE!="INS" && ABS(INFO/SVLEN)>='${MIN_SV_LENGTH} --output-type z ${INPUT_BCF} --output ${OUTPUT_ID}.vcf.gz
            tabix -f ${OUTPUT_ID}.vcf.gz
            rm -f ${INPUT_BCF}*
        }




        # ---------------------------- Main program ----------------------------

        INFINITY="3000000000"
        MIN_SV_LENGTH_MAIN="1000"  # Arbitrary
        MAIN_CHR_LIST="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY"

        GetIntrachromosomalBnds ~{bnd_bcf} bnd
        N_BNDS_BEFORE=$(bcftools index --nrecords bnd.vcf.gz)
        if [ ${N_BNDS_BEFORE} -eq 0 ]; then
            echo "No BNDs found in input" 1>&2
            exit 0
        fi
        PrepareUltralong ~{ultralong_lenient_bcf} ultralong_lenient
        PrepareUltralong ~{ultralong_stringent_bcf} ultralong_stringent
        PrepareMain ~{main_bcf} ${MIN_SV_LENGTH_MAIN} main
        ${TIME_COMMAND} bcftools concat --threads ${N_THREADS} --allow-overlaps --output-type z --write-index ultralong_lenient.vcf.gz ultralong_stringent.vcf.gz main.vcf.gz --output sv.vcf.gz
        ${TIME_COMMAND} truvari bench --pick multi --refdist ~{max_distance_bp} --bnddist ~{max_distance_bp} --sizemax ${INFINITY} --comp bnd.vcf.gz --base sv.vcf.gz --output ./truvari/
        mv ./truvari/fp.vcf.gz ./fp_truvari.vcf.gz ; tabix -f ./fp_truvari.vcf.gz ; rm -rf ./truvari/
        N_BNDS_AFTER_TRUVARI=$(bcftools index --nrecords fp_truvari.vcf.gz)
        PERCENT=$( bc <<< "scale=2; (${N_BNDS_AFTER_TRUVARI}*100)/${N_BNDS_BEFORE}" )
        echo "Percent of BNDs after truvari matching: ${PERCENT}" 1>&2
        if [ ~{strict_comparison} -eq 1 ]; then
            ${TIME_COMMAND} java -cp ~{docker_dir} CleanIntrachromosomalBnds bnd.vcf.gz sv.vcf.gz ~{max_distance_bp} | bgzip -c > fp_strict.vcf.gz
            tabix -f fp_strict.vcf.gz
            N_BNDS_AFTER_STRICT=$(bcftools index --nrecords fp_strict.vcf.gz)
            PERCENT=$( bc <<< "scale=2; (${N_BNDS_AFTER_STRICT}*100)/${N_BNDS_BEFORE}" )
            echo "Percent of BNDs after strict matching: ${PERCENT}" 1>&2
        fi
    >>>

    output {
        File? fp_truvari_vcf = "fp_truvari.vcf.gz"
        File? fp_truvari_tbi = "fp_truvari.vcf.gz.tbi"
        File? fp_strict_vcf = "fp_strict.vcf.gz"
        File? fp_strict_tbi = "fp_strict.vcf.gz.tbi"
    }
    runtime {
        docker: docker_image
        cpu: n_cpu
        memory: ram_size_gb + "GB"
        disks: "local-disk " + disk_size_gb + " HDD"
        preemptible: 0
    }
}
