import java.util.zip.GZIPInputStream

/**
 * Helpers for tests/main.nf.test (loaded via libDir in nf-test.config).
 */
class TestOutputs {

    static final List<String> SAMPLES = ['test', 'test2']

    /**
     * Published files whose presence depends on the annotation (ANNOVAR on the cluster, VEP on
     * GitHub Actions): they are only written when there are functional/somatic variants.
     * They are left out of the snapshot; the ones that must always exist are checked in checkOutputs().
     */
    static final List<String> ANNOTATION_DEPENDENT_DIRS = ['standard_vcf/', 'screenshots/', 'bcftools_stats/']

    /** Outputs of the annotation tool itself: VEP (GitHub Actions) publishes these, ANNOVAR (cluster) does not. */
    static final String ANNOTATION_TOOL_FILES = /.*\.vep\.vcf\.gz(\.tbi)?|.*\.summary\.html/

    /**
     * Samplesheet for the test BAMs, with absolute paths (nf-test runs from its own directory).
     * Same samples as tests/testdata/samplesheet_test.csv: test (tumor + control), test2 (tumor only).
     */
    static String samplesheet(String outputDir, String baseDir) {
        def sheet = new File("${outputDir}/samplesheet.csv")
        sheet.parentFile.mkdirs()
        def bam = { String s -> "${baseDir}/tests/testdata/WES_LL_${s}_1_test.bam" }
        sheet.text = "sample,tumorsample,controlsample,tumor,tumor_index,control,control_index\n" +
                     "test,tumor,blood,${bam('T')},${bam('T')}.bai,${bam('N')},${bam('N')}.bai\n" +
                     "test2,metastasis,,${bam('T')},${bam('T')}.bai,,\n"
        return sheet.absolutePath
    }

    /** Lines of a text file, gzipped or not. */
    static List<String> lines(File f) {
        def stream = f.name.endsWith('.gz') ? new GZIPInputStream(new FileInputStream(f)) : new FileInputStream(f)
        return stream.withReader { it.readLines() }
    }

    /** All published files of a sample, relative to its results directory. */
    static List<String> publishedFiles(File res) {
        def files = []
        res.eachFileRecurse(groovy.io.FileType.FILES) { files << res.toPath().relativize(it.toPath()).toString() }
        return files.sort()
    }

    /** Checks that run in both environments (regression checks for #56, #57, #58). */
    static void checkOutputs(String outputDir) {
        SAMPLES.each { id ->
            def res = "${outputDir}/results/${id}"
            assert new File(res).isDirectory() : "no results for sample ${id}"

            // files that must exist whatever the annotation
            ["indel_${id}.raw.vcf.gz",
             "indel_${id}.confidence.vcf.gz",
             "indel_${id}_somatic_indels_conf_8_to_10.vcf",
             "indel_${id}_somatic_indels_pass.vcf",
             "standard_vcf/indel_${id}.std.sorted.vcf.gz",
             "standard_vcf/indel_${id}_noFiltered.std.sorted.vcf.gz",
             "bcftools_stats/indel_${id}.bcftools_stats.txt"].each { f ->
                assert new File("${res}/${f}").exists() : "missing ${res}/${f}"
            }

            // standardised VCF
            def std_vcfs = new File("${res}/standard_vcf").listFiles()?.findAll { it.name.endsWith('.vcf.gz') } ?: []
            def headers = [] as Set
            std_vcfs.each { f ->
                def std_lines = lines(f)
                // #56: no whitespace in INFO values (VCF 4.2)
                def bad_info = std_lines.findAll { !it.startsWith('#') && it.split('\t')[7] =~ /\s/ }
                assert bad_info.isEmpty() : "whitespace in INFO of ${f.name}: ${bad_info.take(3)}"
                headers.addAll(std_lines.findAll { it.startsWith('##INFO=<ID=') }.collect { it.replaceAll(/^##INFO=<ID=([^,]+),.*/, '$1') })
            }
            // #58: mappability and RepeatMasker are kept in INFO
            ['MAP', 'RMSK'].each { tag ->
                assert tag in headers : "no ${tag} INFO header in the standardised VCFs of ${id}"
            }

            // #57: the screenshots file, if written, is not empty
            new File("${res}/screenshots").listFiles()?.findAll { it.name.endsWith('.pdf') }?.each { f ->
                assert f.length() > 0 : "empty screenshots file ${f.name}"
            }
        }
    }

    /**
     * Snapshot content, per sample, independent of the annotation tool:
     *  - names of the published files (without ANNOTATION_DEPENDENT_DIRS)
     *  - raw Platypus calls (indel_<sample>.raw.vcf.gz) as CHROM:POS:REF>ALT, sorted
     */
    static Map stableOutputs(String outputDir) {
        SAMPLES.collectEntries { id ->
            def res = new File("${outputDir}/results/${id}")
            def files = publishedFiles(res).findAll { f -> !ANNOTATION_DEPENDENT_DIRS.any { f.startsWith(it) } && !(f ==~ ANNOTATION_TOOL_FILES) }
            def raw = new File(res, "indel_${id}.raw.vcf.gz")
            assert raw.exists() : "no raw calls ${raw}"
            def calls = lines(raw).findAll { !it.startsWith('#') }.collect { l ->
                def f = l.split('\t')
                "${f[0]}:${f[1]}:${f[3]}>${f[4]}".toString()
            }.sort()
            [ (id): [ files: files, raw_calls: [ count: calls.size(), calls: calls ] ] ]
        }
    }
}
