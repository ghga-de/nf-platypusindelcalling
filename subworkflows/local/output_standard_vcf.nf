//
// OUTPUT_STANDARD_VCF: OUTPUT_STANDARD_VCF
//

params.options = [:]

include { CONVERT_TO_VCF        } from '../../modules/local/convert_to_vcf.nf'                 addParams( options: params.options )   
include { BCFTOOLS_SORT         } from '../../modules/nf-core/modules/bcftools/sort/main'      addParams( options: params.options )          
include { TABIX_BGZIPTABIX      } from '../../modules/nf-core/modules/tabix/bgziptabix/main'   addParams( options: params.options )             
include { CREATE_CONTIGHEADER   } from '../../modules/local/create_contigheader.nf'            addParams( options: params.options )             

workflow OUTPUT_STANDARD_VCF {
    take:
    vcf_ch    // channel: [val(meta), vcf]
    config    // channel: [config.json]
    sample_ch // channel: [val(meta), tumor, tumor_bai, control, control_bai]
    fasta_ch  // channel: [fasta, fasta_fai]
    
    main:

    versions=Channel.empty()
    vcf_std=Channel.empty()

    if (params.header){
        header = Channel.fromPath(params.header, checkIfExists: true).collect()
        vcf_std=vcf_ch.combine(header)
    }else{
        //
        // CREATE_CONTIGHEADER
        //
        CREATE_CONTIGHEADER(
            sample_ch,
            fasta_ch
        )
        vcf_ch.combine(CREATE_CONTIGHEADER.out.header, by:0)
                .set{vcf_std}

    }

    //
    // MODULE: CONVERT_TO_VCF
    //
    CONVERT_TO_VCF(
        vcf_std,
        config
    )
    versions = versions.mix(CONVERT_TO_VCF.out.versions)
    //
    // MODULE: TABIX_BGZIPTABIX
    //
    TABIX_BGZIPTABIX(
        CONVERT_TO_VCF.out.std_vcf
    )
    versions = versions.mix(TABIX_BGZIPTABIX.out.versions)
    //
    // MODULE: BCFTOOLS_SORT
    //
    BCFTOOLS_SORT(
        TABIX_BGZIPTABIX.out.gz_tbi
    )
    versions = versions.mix(BCFTOOLS_SORT.out.versions)

    emit:
    vcf = BCFTOOLS_SORT.out.vcf   // channel: [val(meta), std.sorted.vcf.gz]
    versions
}
