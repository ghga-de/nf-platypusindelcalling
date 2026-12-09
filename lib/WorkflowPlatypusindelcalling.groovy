//
// This file holds several functions specific to the workflow/platypusindelcalling.nf in the nf-core/platypusindelcalling pipeline
//

class WorkflowPlatypusindelcalling {

    //
    // Check and validate parameters
    //
    public static void initialise(params, log) {
        genomeExistsError(params, log)

        if (!params.fasta) {
            log.error "Genome fasta file not specified with e.g. '--fasta genome.fa' or via a detectable config file."
            System.exit(1)
        }
    }

    //
    // Get workflow summary for MultiQC
    //
    public static String paramsSummaryMultiqc(workflow, summary) {
        String summary_section = ''
        for (group in summary.keySet()) {
            def group_params = summary.get(group)  // This gets the parameters of that particular group
            if (group_params) {
                summary_section += "    <p style=\"font-size:110%\"><b>$group</b></p>\n"
                summary_section += "    <dl class=\"dl-horizontal\">\n"
                for (param in group_params.keySet()) {
                    summary_section += "        <dt>$param</dt><dd><samp>${group_params.get(param) ?: '<span style=\"color:#999999;\">N/A</a>'}</samp></dd>\n"
                }
                summary_section += "    </dl>\n"
            }
        }

        String yaml_file_text  = "id: '${workflow.manifest.name.replace('/','-')}-summary'\n"
        yaml_file_text        += "description: ' - this information is collected when the pipeline is started.'\n"
        yaml_file_text        += "section_name: '${workflow.manifest.name} Workflow Summary'\n"
        yaml_file_text        += "section_href: 'https://github.com/${workflow.manifest.name}'\n"
        yaml_file_text        += "plot_type: 'html'\n"
        yaml_file_text        += "data: |\n"
        yaml_file_text        += "${summary_section}"
        return yaml_file_text
    }

    //
    // Indel QC values (<sample>.indel.json from INDEL_JSON) as a MultiQC custom content table (indel_qc_mqc.tsv)
    //
    private static final List QC_KEYS = ['numIndels', 'numIns', 'numDels', 'numSize1_3', 'numSize4_10', 'numSize11plus', 'percentIns']

    public static String qcValuesHeader() {
        return "# id: 'indel_qc'\n" +
            "# section_name: 'Indel QC values'\n" +
            "# description: 'Somatic high-confidence indels per sample, as in the indel.json files (NA: not available)'\n" +
            "# plot_type: 'table'\n" +
            "Sample\tIndels\tInsertions\tDeletions\tSize 1-3\tSize 4-10\tSize 11+\tInsertions (%)"
    }

    public static String qcValuesRow(String sample, json) {
        def values = new groovy.json.JsonSlurper().parse(json.toFile())?.all ?: [:]
        return ([sample] + QC_KEYS.collect { key -> values[key] == null ? 'NA' : values[key].toString() }).join('\t')
    }

    //
    // Exit pipeline if incorrect --genome key provided
    //
    private static void genomeExistsError(params, log) {
        if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
            log.error "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
                "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" +
                "  Currently, the available genome keys are:\n" +
                "  ${params.genomes.keySet().join(", ")}\n" +
                "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
            System.exit(1)
        }
    }
}
