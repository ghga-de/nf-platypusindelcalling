# nf-core/platypusindelcalling: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v2.0.6dev

### `Added`

- nf-test pipeline test (`tests/main.nf.test`) on the test BAMs (`test`: tumor + control, `test2`: tumor only) with output checks and a snapshot of the raw Platypus calls, created on the DKFZ cluster (ANNOVAR) and compared on GitHub Actions (VEP, `--ci`); CI runs it instead of a plain `nextflow run` [#62](https://github.com/ghga-de/nf-platypusindelcalling/issues/62)
- MultiQC report shows the indel QC values (`<sample>.indel.json`) as a table and bcftools stats per sample of the raw Platypus calls and of the final somatic indels (standardised VCF); the bcftools stats files are named after the VCF files and are now in `<sample>/bcftools_stats/` (was `<sample>/<sample>.bcftools_stats.txt`) [#63](https://github.com/ghga-de/nf-platypusindelcalling/issues/63)

- VEP annotation as in the Roddy IndelCallingWorkflow: VEP 110.1 (official Ensembl image `ensemblorg/ensembl-vep:release_110.1`, which has the plugins) annotates the raw VCF before the other annotations, `--annotation_tool annovar,vep` runs both, the confidence annotation adds the `VEP_TRANSCRIPTS` column (`parse_VEP_annotations.py`) and the functional indels also use VEP `HIGH`/`MODERATE` impact; SpliceAI and CADD plugins are optional (`--vep_spliceai_snv`, `--vep_spliceai_indel`, `--vep_cadd_indel`); DKFZ profiles: VEP cache `/omics/odcf/reference_data/by-tool/vep`, hg37 runs ANNOVAR and VEP with the Roddy SpliceAI/CADD files (hg38: VEP without plugins); the standardised VCF has `VEPTR` and keeps `CSQ` with the Format of the VEP run (values with `=` were dropped, `=` is now written as `%3D`) [#69](https://github.com/ghga-de/nf-platypusindelcalling/issues/69)

### `Fixed`

- Whitespace in INFO values of the standardised VCF is replaced with `_` (e.g. `EXONICCL=frameshift_deletion`, `nonsynonymous_SNV`), so GATK/htsjdk can read it [#56](https://github.com/ghga-de/nf-platypusindelcalling/issues/56)
- Region annotations are kept in the standardised VCF: `MAPABILITY` (`MAP`), `REPEAT_MASKER` (`RMSK`), `DAC_BLACKLIST` (`DACBL`), `DUKE_EXCLUDED` (`DUKE`), `HISEQDEPTH` (`HSDEPTH`), `REGION_CONFIDENCE` (`REGCONF`) [#58](https://github.com/ghga-de/nf-platypusindelcalling/issues/58)
- `check_variants_size.sh` (VISUALIZE): the temp directory is created in the task work directory (the container's `TMPDIR` can be read-only on the cluster), and the "No functional variants" warning is written to the output file instead of stdout [#57](https://github.com/ghga-de/nf-platypusindelcalling/issues/57)
- MultiQC input: the TiNDA (`SAMPLE_SWAP`) log replaced the collected logs with the software versions (`ch_logs = ch_versions.mix(...)`) [#63](https://github.com/ghga-de/nf-platypusindelcalling/issues/63)

### `Changed`

- CI: editorconfig-checker v3.0.3 is installed from its release page instead of npm, which downloaded it through the GitHub API and failed when the rate limit was reached
- Test inputs moved from `testdata/` to `tests/testdata/`; the default input of `dkfz_cluster_hg38`, `test_igenomes_38` and `test_refgenie_38` no longer has the file name twice (`samplesheet_test_38.csv/samplesheet_test_38.csv`) [#63](https://github.com/ghga-de/nf-platypusindelcalling/issues/63)

## v2.0.5

### `Fixed`

- Platypus cannot use a gzipped fasta file [#50](https://github.com/ghga-de/nf-platypusindelcalling/issues/50): `--fasta` accepts `.fa`, `.fna` and `.fasta` (no `.gz`)
- Error detection in Perl scripts [#53](https://github.com/ghga-de/nf-platypusindelcalling/pull/53) (same fix as [nf-snvcalling#43](https://github.com/ghga-de/nf-snvcalling/issues/43)): read errors are checked after each read loop, failed `zcat`/`tabix` pipes are detected on close and write errors on STDOUT are reported, so a truncated or unreadable input stops the script instead of producing partial output

### `Removed`

- Email options and templates from the nf-core template (including `max_multiqc_email_size` and `assets/sendmail_template.txt`)
- `ref_type` parameter from the schema
- Unused Perl script `bin/createpipes.pl` (not called by any module or script)

### `Changed`

- CI: workflows run on `main` (was `master`), Java 17 and Prettier 3.1.0 are pinned, linting fixes; branch protection check uses the correct repository name

## v2.0.4

- add nf-schema and fix fasta.contain logic [#44](https://github.com/ghga-de/nf-platypusindelcalling/pull/47)
  - fix reference path for htsseq-lib cash to run cram files
  - fix SM tag extraction to make it wider for Ultima genomics samples

## v2.0.3 - 31.10.2025

### `Fixed`

- Fixing [issue 45](https://github.com/ghga-de/nf-platypusindelcalling/issues/45), extracting header from BAM doesnt function properly if unusual characters in extra contigs exist (which is the case for hg38 reference with phix). We now expose config header to be given through params.

## v2.0.0 - 28.05.2024

### `Added`

- assets/config/convertToStdVCF.json and bin/convertToStdVCF.py

  - Option to output VCF files (all) in standard format (4.2) is added. Also, TSV formatted confidence annotated/filtrated files are being converted into standard vcf.

- minor changes:
  - output names

### `Fixed`

- Contig processing is only available for hg38 reference. ALT and/or HLA contigs can be given external in a file.

  - Automatic generation of HLA/ALT contigs is now possible through tumor BAM instead of fasta.

- conda links in nf-core modules is fixed.

  - NOTE: Conda enviroments are not available for the pipeline. Holding conda environment.yml links the same in default creates error even when enable_conda is false.

- bin/confidenceAnnotation_Indels.py

  - flag parsing is generic now.
  - updated to latest version in https://github.com/DKFZ-ODCF/IndelCallingWorkflow/tree/hg38

- conf/modules.config platypus arguments is fixed (now it is same as dkfz)

### `Dependencies`

### `Deprecated`

- FREQ based filtering is removed from bin/confidenceAnnotation_Indels.py.

## v1.0dev

Initial release of nf-core/platypusindelcalling, created with the [nf-core](https://nf-co.re/) template.

### `Added`

### `Fixed`

### `Dependencies`

### `Deprecated`

## v2.0.0 - [09.10.2024]

### `Added`

- assets/config/convertToStdVCF.json and bin/convertToStdVCF.py

  - Option to output VCF files (all) in standard format (4.2) is added. Also, TSV formatted confidence annotated/filtrated files are being converted into standard VCF.

- MAFCommon tag is added to the INFO column to mark the common/recurrent artefacts.

- Minor changes:
  - output names of the VCF files.

### `Fixed`

- Contig processing is only available for hg38 reference. ALT and/or HLA contigs can be given external in a file.

  - Automatic generation of HLA/ALT contigs is now possible through tumor BAM instead of fasta.

- Conda links in nf-core modules are fixed.

  - NOTE: Conda environments are not available for the pipeline. Holding conda environment.yml links the same in default creates an error even when enable_conda is false.

- bin/confidenceAnnotation_Indels.py

  - Flag parsing is generic now.
  - Updated to the latest version in https://github.com/DKFZ-ODCF/IndelCallingWorkflow/tree/hg38

- conf/modules.config platypus arguments are fixed (now it is the same as DKFZ/ODCF)

### `Dependencies`

### `Deprecated`

- FREQ-based filtering is removed from bin/confidenceAnnotation_Indels.py.

## v2.0.1 - [09.10.2024]

### `Added`

- nf-prov plugin added

### `Fixed`

- versioning of the pipeline is fixed

## v2.0.2 - [12.11.2024]

### `Fixed`

- add cram/crai files to input list (assets/schema_input.json)
- add only a warn about the indices does not exists in converttovcf.json (bin/convertToStdVCF.py)
- change default arg for ENSEMBL VEP (conf/modules.config)
- set TMPDIR to working dir (modules/local/check_if_corrupted.nf)
- edit nextflow version to latest (nextflow.config)
