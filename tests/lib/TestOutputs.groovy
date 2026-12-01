import java.security.MessageDigest
import java.util.zip.GZIPInputStream

/**
 * Helpers for tests/main.nf.test (loaded via libDir in nf-test.config).
 */
class TestOutputs {

    static final List<String> SAMPLES = ['test', 'test2']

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

    /**
     * md5 of the data lines only: VCF headers contain dates, versions and paths
     * that change between runs and machines, the variants do not.
     */
    static String bodyMd5(File f) {
        def md = MessageDigest.getInstance('MD5')
        lines(f).findAll { !it.startsWith('#') }.each { md.update((it + '\n').getBytes('UTF-8')) }
        return md.digest().encodeHex().toString()
    }

    /** Checks that do not depend on the annotation tool (regression checks for #56, #57, #58). */
    static void checkOutputs(String outputDir) {
        SAMPLES.each { id ->
            def res = "${outputDir}/results/${id}"
            assert new File(res).isDirectory() : "no results for sample ${id}"

            // somatic indels are extracted
            def somatic = new File(res).listFiles()?.findAll { it.name ==~ /indel_${id}_somatic_indels_conf_\d+_to_10\.vcf/ } ?: []
            assert somatic.size() == 1 : "no somatic indel file for ${id} in ${res}"

            // standardised VCF
            def std_vcfs = new File("${res}/standard_vcf").listFiles()?.findAll { it.name.endsWith('.vcf.gz') } ?: []
            assert std_vcfs.size() > 0 : "no standardised VCF in ${res}/standard_vcf"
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
     * Stable outputs for the snapshot, per sample:
     *  - names of all published files (plots, logs and tables are only listed: they contain dates/random layout)
     *  - md5 of the variant lines of every published VCF
     */
    static Map stableOutputs(String outputDir) {
        SAMPLES.collectEntries { id ->
            def res = new File("${outputDir}/results/${id}")
            def files = []
            res.eachFileRecurse(groovy.io.FileType.FILES) { files << res.toPath().relativize(it.toPath()).toString() }
            def vcf_md5 = [:]
            files.findAll { it.endsWith('.vcf') || it.endsWith('.vcf.gz') }.sort().each { vcf_md5[it] = bodyMd5(new File(res, it)) }
            [ (id): [ files: files.sort(), vcf_variant_md5: vcf_md5 ] ]
        }
    }
}
