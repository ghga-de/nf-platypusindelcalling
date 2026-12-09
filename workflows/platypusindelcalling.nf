/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VALIDATE INPUTS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def summary_params = NfcoreSchema.paramsSummaryMap(workflow, params)

// Validate input parameters
WorkflowPlatypusindelcalling.initialise(params, log)

// Check input path parameters to see if they exist
def checkPathParamList = [ params.input,
                            params.fasta,
                            params.multiqc_config]

def checkPathParamList_annotation = [params.local_control_wgs,
                                    params.local_control_wes,
                                    params.k_genome,
                                    params.dbsnp_indel,
                                    params.mapability_file,
                                    params.repeat_masker,
                                    params.simple_tandemrepeats]

def checkParamList_runtinda=[params.genemodel_bed,
                            params.local_control_tinda_wgs,
                            params.local_control_tinda_wes,
                            params.gnomad_genomes_tinda,
                            params.gnomad_exomes_tinda]

for (param in checkPathParamList) { if (param) { file(param, checkIfExists: true) } }

// To runIndelAnnotation Annovar must be locally installed with its table folder. Other annotation files are required 
// for annotate_vcf.pl 
if (params.runIndelAnnotation){
    for (param in checkPathParamList_annotation) { if (param) { file(param, checkIfExists: true) } }
}

// To runTinda Genemodel bed file, Local control platypus WGS and WES must be provided
if (params.runTinda){
    for (param in checkParamList_runtinda) { if (param) { file(param, checkIfExists: true) } }  
}

// If runIndelDeepAnnotation is true; at least one of the annotation files must be provided
if (
    params.runIndelDeepAnnotation && 
    !params.enchancer_file && 
    !params.cpgislands_file && 
    !params.tfbscons_file && 
    !params.encode_dnase_file && 
    !params.mirnas_snornas_file && 
    !params.mirna_sncrnas_file && 
    !params.mirbase_file && 
    !params.cosmic_file && 
    !params.mir_targets_file && 
    !params.cgi_mountains_file && 
    !params.phastconselem_file && 
    !params.encode_tfbs_file
) { 
    log.error "Please specify at least one annotation file to perform INDEL Deep Annotation"
    exit 1
}

if (params.annotation_tool.contains("annovar")){
    file(params.annovar_path, checkIfExists: true)
}

//// Check mandatory parameters

// Reference genome
ref            = Channel.fromPath([params.fasta,params.fasta_fai], checkIfExists: true).collect()
chr_prefix     = Channel.value(params.chr_prefix)
chrlength      = params.chrom_sizes ? Channel.fromPath(params.chrom_sizes, checkIfExists: true).collect() : Channel.empty()   
config         = Channel.fromPath("${projectDir}/assets/config/convertToStdVCF.json", checkIfExists: true).collect()

// Input samplesheet
if (params.input)                { ch_input  = file(params.input) } else { exit 1, 'Input samplesheet not specified!' }

// Annotation databases
kgenome             =  params.k_genome            ? Channel.fromPath([params.k_genome,params.k_genome +'.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
dbsnpindel          =  params.dbsnp_indel         ? Channel.fromPath([params.dbsnp_indel, params.dbsnp_indel + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
exac                = params.exac_file            ? Channel.fromPath([params.exac_file, params.exac_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
evs                 = params.evs_file             ? Channel.fromPath([params.evs_file, params.evs_file + '.tbi'], checkIfExists: true).collect() 
                                                  : Channel.value([[],[]])
localcontrolwgs     = params.local_control_wgs    ? Channel.fromPath([params.local_control_wgs,params.local_control_wgs + '.tbi' ], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
localcontrolwes     = params.local_control_wes    ? Channel.fromPath([params.local_control_wes,params.local_control_wes + '.tbi' ], checkIfExists: true).collect()    
                                                  : Channel.value([[],[]])
gnomadgenomes       = params.gnomad_genomes       ? Channel.fromPath([params.gnomad_genomes, params.gnomad_genomes + '.tbi'], checkIfExists: true).collect() 
                                                  : Channel.value([[],[]])
gnomadexomes        = params.gnomad_exomes        ? Channel.fromPath([params.gnomad_exomes, params.gnomad_exomes + '.tbi'], checkIfExists: true).collect()    
                                                  : Channel.value([[],[]])
                                                  
// Annovar table folder
annodb              = params.annovar_path         ? Channel.fromPath(params.annovar_path + '/humandb/').collect() 
                                                  : Channel.empty()
// VEP cache
vep_cache_db        = params.vep_cache            ? Channel.fromPath(params.vep_cache, checkIfExists: true).collect()         : []
// VEP plugin score files (optional); the plugin modules are in the VEP container (/plugins)
['vep_spliceai_snv', 'vep_spliceai_indel', 'vep_cadd_indel'].each { p ->
    if (params[p] == true) {
        error("--${p} needs a file path; to switch it off use --${p} false")
    }
}
if (params.runIndelAnnotation && !(params.annotation_tool ==~ /^(annovar|vep)(,(annovar|vep))?$/)) {
    error("--annotation_tool must be vep, annovar or annovar,vep (given: ${params.annotation_tool})")
}
if ((params.vep_spliceai_snv && !params.vep_spliceai_indel) || (!params.vep_spliceai_snv && params.vep_spliceai_indel)) {
    error("SpliceAI needs both --vep_spliceai_snv and --vep_spliceai_indel")
}
vep_spliceai_snv    = params.vep_spliceai_snv     ? Channel.fromPath([params.vep_spliceai_snv, params.vep_spliceai_snv + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
vep_spliceai_indel  = params.vep_spliceai_indel   ? Channel.fromPath([params.vep_spliceai_indel, params.vep_spliceai_indel + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
vep_cadd_indel      = params.vep_cadd_indel       ? Channel.fromPath([params.vep_cadd_indel, params.vep_cadd_indel + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])

// Realiability files
repeatmasker        = params.repeat_masker        ? Channel.fromPath([params.repeat_masker, params.repeat_masker + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
dacblacklist        = params.dac_blacklist        ? Channel.fromPath([params.dac_blacklist, params.dac_blacklist + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
dukeexcluded        = params.duke_excluded        ? Channel.fromPath([params.duke_excluded, params.duke_excluded + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
hiseqdepth          = params.hiseq_depth          ? Channel.fromPath([params.hiseq_depth, params.hiseq_depth + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
selfchain           = params.self_chain           ? Channel.fromPath([params.self_chain, params.self_chain + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
mapability          = params.mapability_file      ? Channel.fromPath([params.mapability_file, params.mapability_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
simpletandemrepeats = params.simple_tandemrepeats ? Channel.fromPath([params.simple_tandemrepeats, params.simple_tandemrepeats + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])   
                                                                       
// Indel Deep Annotation files
enchangers          = params.enchancer_file       ? Channel.fromPath([params.enchancer_file, params.enchancer_file + '.tbi'], checkIfExists: true).collect() 
                                                  : Channel.value([[],[]])
cpgislands          = params.cpgislands_file      ? Channel.fromPath([params.cpgislands_file, params.cpgislands_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
tfbscons            = params.tfbscons_file        ? Channel.fromPath([params.tfbscons_file, params.tfbscons_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
encode_dnase        = params.encode_dnase_file    ? Channel.fromPath([params.encode_dnase_file, params.encode_dnase_file + '.tbi'], checkIfExists: true).collect() 
                                                  : Channel.value([[],[]])
mirnas_snornas      = params.mirnas_snornas_file  ? Channel.fromPath([params.mirnas_snornas_file, params.mirnas_snornas_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
mirnas_sncrnas      = params.mirna_sncrnas_file   ? Channel.fromPath([params.mirna_sncrnas_file, params.mirna_sncrnas_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
cosmic              = params.cosmic_file          ? Channel.fromPath([params.cosmic_file, params.cosmic_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
mirbase             = params.mirbase_file         ? Channel.fromPath([params.mirbase_file, params.mirbase_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
mir_targets         = params.mir_targets_file     ? Channel.fromPath([params.mir_targets_file, params.mir_targets_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
cgi_mountains       = params.cgi_mountains_file   ? Channel.fromPath([params.cgi_mountains_file, params.cgi_mountains_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
phastconselem       = params.phastconselem_file   ? Channel.fromPath([params.phastconselem_file, params.phastconselem_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
encode_tfbs         = params.encode_tfbs_file     ? Channel.fromPath([params.encode_tfbs_file, params.encode_tfbs_file + '.tbi'], checkIfExists: true).collect()
                                                  : Channel.value([[],[]])
                                                 
// Tinda files
genemodel            = params.genemodel_bed           ? Channel.fromPath(params.genemodel_bed, checkIfExists: true).collect() 
                                                      : Channel.empty()
localcontroltindawgs = params.local_control_tinda_wgs ? Channel.fromPath([params.local_control_tinda_wgs,params.local_control_tinda_wgs + '.tbi' ], checkIfExists: true).collect()
                                                      : Channel.value([[],[]])
localcontroltindawes = params.local_control_tinda_wes ? Channel.fromPath([params.local_control_tinda_wes, params.local_control_tinda_wes + '.tbi'], checkIfExists: true).collect()
                                                      : Channel.value([[],[]])
gnomadgenomes_tinda  = params.gnomad_genomes_tinda    ? Channel.fromPath([params.gnomad_genomes_tinda, params.gnomad_genomes_tinda + '.tbi'], checkIfExists: true).collect() 
                                                      : Channel.value([[],[]])
gnomadexomes_tinda   = params.gnomad_exomes_tinda     ? Channel.fromPath([params.gnomad_exomes_tinda, params.gnomad_exomes_tinda + '.tbi'], checkIfExists: true).collect()
                                                      : Channel.value([[],[]])

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CONFIG FILES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

ch_multiqc_config        = file("$projectDir/assets/multiqc_config.yml", checkIfExists: true)
ch_multiqc_custom_config = params.multiqc_config ? Channel.fromPath(params.multiqc_config) : Channel.empty()

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// SUBWORKFLOW: Consisting of a mix of local and nf-core/modules
//
include { paramsSummaryMap      } from 'plugin/nf-schema'
include { samplesheetToList     } from 'plugin/nf-schema'
include {INDEL_CALLING          } from '../subworkflows/local/indel_calling'
include {INDEL_ANNOTATION       } from '../subworkflows/local/indel_annotation'
include {FILTER_VCF             } from '../subworkflows/local/filter_vcf'
include {OUTPUT_STANDARD_VCF    } from '../subworkflows/local/output_standard_vcf'

//
// MODULE: Local Modules
//

include { GREP_SAMPLENAME       } from '../modules/local/grep_samplename.nf'
include { SAMPLE_SWAP           } from '../modules/local/sample_swap.nf'
include { GETCHROMSIZES         } from '../modules/local/getchromsizes.nf'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Installed directly from nf-core/modules
//
include { MULTIQC                     } from '../modules/nf-core/modules/multiqc/main'
include { CUSTOM_DUMPSOFTWAREVERSIONS } from '../modules/nf-core/modules/custom/dumpsoftwareversions/main'
include { BCFTOOLS_STATS              } from '../modules/nf-core/modules/bcftools/stats/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//  RUN main workflow
workflow PLATYPUSINDELCALLING {

    // To gather all versions.yml for MultiQC
    ch_versions = Channel.empty()
    //To gather all logs for MultiQC
    ch_logs = Channel.empty()
    // For the MultiQC report: bcftools stats and indel QC values
    ch_stats     = Channel.empty()
    ch_qc_json   = Channel.empty()
    ch_final_vcf = Channel.empty()
    // To gather vcfs to be converted standard VCF 4.2 format
    ch_stdvcf = Channel.empty()

    // Check mandatory parameters
    if (params.input) { ch_input = file(params.input) } else { exit 1, 'Input samplesheet not specified!' }

    // Validate and convert to channel
    Channel
        .fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .map { meta, tumor, tumor_index, control, control_index ->    
            def is_control_present = control ? 1 : 0
            def new_meta = meta + [ iscontrol: is_control_present ]
            return [ new_meta, tumor, tumor_index, control, control_index]
        }
        .set { sample_ch }

    //
    // MODULE: Extract sample name from BAM
    //
    GREP_SAMPLENAME(
        sample_ch
        )
    ch_versions = ch_versions.mix(GREP_SAMPLENAME.out.versions)

    if ( !params.chrom_sizes) {
        //
        // MODULE: Prepare chromosome size file if not provided
        //
        GETCHROMSIZES(
            ref
            )
        ch_versions = ch_versions.mix(GETCHROMSIZES.out.versions)
        chrlength   = GETCHROMSIZES.out.sizes
    }

    //
    // SUBWORKFLOW:indelCalling.sh
    //   
    INDEL_CALLING(
        sample_ch, 
        ref
    )
    ch_logs         = ch_logs.mix(INDEL_CALLING.out.log_ch)
    ch_stats        = ch_stats.mix(INDEL_CALLING.out.stats)
    ch_versions     = ch_versions.mix(INDEL_CALLING.out.versions)

    // Prepare an input channel of vcf with sample names 
    INDEL_CALLING.out.vcf_ch
        .join(GREP_SAMPLENAME.out.samplenames)
        .set{ch_vcf}


    //
    //SUBWORKFLOW: platypusindelAnnotation.sh
    //
    // annotation has two part, first annotation for annovar, second is deep annotation includes for various genomic regions 
    if (params.runIndelAnnotation) {
        INDEL_ANNOTATION(
            ch_vcf, 
            kgenome,dbsnpindel,exac,evs,localcontrolwgs,
            localcontrolwes,gnomadgenomes,gnomadexomes, 
            repeatmasker,dacblacklist,dukeexcluded,hiseqdepth,
            selfchain,mapability,simpletandemrepeats, 
            enchangers, cpgislands,tfbscons,encode_dnase,
            mirnas_snornas,cosmic,mirbase,mir_targets,cgi_mountains,
            phastconselem,encode_tfbs,mirnas_sncrnas, 
            chr_prefix,
            ref,
            annodb,
            vep_cache_db,
            vep_spliceai_snv,
            vep_spliceai_indel,
            vep_cadd_indel
        )
        ch_versions = ch_versions.mix(INDEL_ANNOTATION.out.versions)

        ch_stdvcf = ch_stdvcf.mix(INDEL_ANNOTATION.out.ann_vcf_ch.map{it -> tuple( it[0], it[1])})
        
        //
        //SUBWORKFLOW: FILTER VCF: filter_vcf.sh
        //
        // filtering is only apply into the samples without control, 
        // indel extraction and visualization will apply both cases.
        // runIndelVCFFilter is only applicable if basic annotation done.  
        
        if (params.runIndelVCFFilter) {
            FILTER_VCF(
                sample_ch,
                INDEL_ANNOTATION.out.ann_vcf_ch, 
                ref, 
                repeatmasker
            )
            ch_versions = ch_versions.mix(FILTER_VCF.out.versions)
            ch_stdvcf = ch_stdvcf.mix(FILTER_VCF.out.convert_snvs)
            ch_qc_json = FILTER_VCF.out.qc_json
        }
        else{
            println "Skipping indel vcf filtering"
        }
    }
    else{
        println "Skipping indel annotation"
    }
    //
    // MODULE: RUNTINDA
    //
    // Checks sample swap in platypus output vcf
    // checkSampleSawpTiN.sh
    if (params.runTinda) {
        SAMPLE_SWAP(
            ch_vcf, 
            ref, 
            chrlength, 
            genemodel, 
            localcontroltindawgs,
            localcontroltindawes,
            gnomadgenomes_tinda,
            gnomadexomes_tinda, 
            chr_prefix
            )
        ch_versions = ch_versions.mix(SAMPLE_SWAP.out.versions)    
        ch_logs     = ch_logs.mix(SAMPLE_SWAP.out.log.map{ log -> [[:], log] })
        ch_stdvcf   = ch_stdvcf.mix(SAMPLE_SWAP.out.vcf) 
    }
    else{
        println "Skipping sample swap check"
    }

    if (params.standard_vcf){
        println "VCF output is standardizing.."
    //
    // SUBWORKFLOW: OUTPUT_STANDARD_VCF
    //
    // Runs convertToStdVCF.py, sorts resulting vcf.
        OUTPUT_STANDARD_VCF(
            ch_stdvcf,
            config,
            sample_ch,
            ref
        )
        ch_versions = ch_versions.mix(OUTPUT_STANDARD_VCF.out.versions)

        // final output: the standardised VCF of the somatic indels
        // (OUTPUT_STANDARD_VCF converts all of ch_stdvcf: filtered, somatic, functional, ncRNA, germline, TiNDA)
        ch_final_vcf = OUTPUT_STANDARD_VCF.out.vcf
            .filter{ meta, vcf -> vcf.name.contains('_somatic_indels_conf_') }
    }

    if (!params.skip_multiqc){
        //
        // MODULE: BCFTOOLS_STATS (nf-core), for the MultiQC report
        //
        // final somatic indels (standardised VCF); the raw Platypus VCF is done in INDEL_CALLING
        BCFTOOLS_STATS(
            ch_final_vcf,
            [],
            [],
            []
        )
        ch_versions = ch_versions.mix(BCFTOOLS_STATS.out.versions)
        ch_stats    = ch_stats.mix(BCFTOOLS_STATS.out.stats)
    }


    // Info required for completion summary
    def multiqc_report = []
    if (!params.skip_multiqc){
        //
        // MODULE: Pipeline reporting
        //
        ch_version_yaml = Channel.empty() 
        CUSTOM_DUMPSOFTWAREVERSIONS (
        ch_versions.unique().collectFile(name: 'collated_versions.yml'))

        //
        // MODULE: MultiQC
        //
        workflow_summary    = WorkflowPlatypusindelcalling.paramsSummaryMultiqc(workflow, summary_params)
        ch_workflow_summary = Channel.value(workflow_summary)

        ch_multiqc_files = Channel.empty()
        ch_multiqc_files = ch_multiqc_files.mix(Channel.from(ch_multiqc_config))
        ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_custom_config.collect().ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
        ch_multiqc_files = ch_multiqc_files.mix(CUSTOM_DUMPSOFTWAREVERSIONS.out.mqc_yml.collect())
        ch_multiqc_files = ch_multiqc_files.mix(ch_logs.collect{it[1]}.ifEmpty({[]}))
        ch_multiqc_files = ch_multiqc_files.mix(ch_stats.map{ meta, stats -> stats })

        // indel QC values (<sample>.indel.json from INDEL_JSON) as one table, one row per sample
        ch_multiqc_files = ch_multiqc_files.mix(
            ch_qc_json
                .map{ meta, json -> WorkflowPlatypusindelcalling.qcValuesRow(meta.id, json) }
                .collectFile(name: 'indel_qc_mqc.tsv', seed: WorkflowPlatypusindelcalling.qcValuesHeader(), newLine: true, sort: true)
        )

        MULTIQC (
            ch_multiqc_files.collect()
            )
        
        multiqc_report = MULTIQC.out.report.toList()
        ch_versions    = ch_versions.mix(MULTIQC.out.versions)
    }
    else{
        println "Skipping MultiQC"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    COMPLETION EMAIL AND SUMMARY
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow.onComplete {
    NfcoreTemplate.summary(workflow, params, log)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
