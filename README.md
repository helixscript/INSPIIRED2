# INSPIIRED2

INSPIIRED2 identifies vector integration sites in reference genomes from paired-end Illumina short-read data. It is designed for linker-mediated libraries created using the original [INSPIIRED protocol](https://pubmed.ncbi.nlm.nih.gov/28344990). The structure of generated genomic fragments is shown below. The software labels reads originating from the LTR/ITR side of fragments **anchor reads** because they are anchored to sites of vector integration.  Reads originating from the linker side of fragments are labeled **adrift reads** because they their genomic align positions drift due random sonic sheering along the genome. 

## Table of contents

| Topic | Sections |
| --- | --- |
| Getting started | [System requirements](#system-requirements) · [Installation](#installation) · [Required inputs](#required-inputs) · [Quick start and validation](#quick-start-and-validation) · [Run with Docker](#starting-analyses-using-the-docker-image) |
| Inputs and workflow | [Resource files](#resource-data-files) · [Sample data file](#sample-data-file) · [Standard workflow](#standard-workflow) · [Module inputs and outputs](#core-analysis-modules) |
| Module reference | [demultiplex](#demultiplex-assign-read-pairs-to-sample-replicates) · [prepReads](#prepreads-trim-sequencing-reads-and-recognize-the-vector-sequences) · [alignReads](#alignreads-align-both-mates-to-reference-genomes) · [buildFragments](#buildfragments-reconstruct-candidate-genomic-fragments) |
| Module reference (continued) | [buildStdFragments](#buildstdfragments-standardize-boundaries-and-filter-fragment-evidence) · [buildSites](#buildsites-assemble-integration-sites-and-calculate-abundance) · [nearestGenes](#nearestgenes-annotate-gene-exon-and-nearest-gene-context) · [annotateRepeats](#annotaterepeats-annotate-overlapping-repetitive-elements) |
| Tutorials and worked examples | [HMM calibration](#working-with-hmms) · [CD-HIT-EST parameters](#working-with-cd-hit-est-parameter-strings) · [Position standardization](#working-with-position-standardization-in-buildstdfragments) · [Multi-hit clusters](#working-with-multi-hit-clusters-in-buildstdfragments) |
| Additional reference | [Database and data lake](#database-and-data-lake) · [Clonal abundance](#estimating-clonal-abundances) · [General command behavior](#general-command-behavior) · [Shared options and outputs](#command-conventions-and-shared-behavior) · [Calling module scripts directly](#calling-module-scripts-directly) |

<p align="center">
  <img src="figures/fragmentStructure.png" alt="INSPIIRED fragment and read structure" />
</p>

- **anchor reads** crosses the vector-genome junction. These reads begin with recognizable vector sequences and then transition into genomic sequences.

- **adrift reads** begin at ligated linkers and read into genomic sequences from the sonic-shearing boundary. Variation in this boundary provides the primary estimate of clonal abundance.

INSPIIRED2 demultiplexes and trims reads, recognizes vector-terminal sequence with a profile HMM, aligns both read mates to a reference genome, constructs genomic fragments, standardizes fragment boundaries, filters likely PCR rearrangements, assembles fragments into sample-level integration sites, and adds gene and repeat annotations.

<br>

### System requirements

The [provided Docker image](https://bushmanlab.org/export/inspiired2_latest.tar.gz) is the recommended execution environment because INSPIIRED2 depends on multiple R/Bioconductor packages and command-line tools including HMMER, BLAT, BLAST+, CD-HIT-EST, and UCSC sequence utilities. The versions of these packages and tools can affect results and using the provided Docker image ensures reproducibiltiy.

INSPIIRED2 uses multicore processing. CPU, memory, disk, and shared-memory requirements depend on library size, read complexity, and the reference genomes used. A server with approximately 30 cores and 100 GB RAM is a reasonable starting point for substantial datasets, but these are not hard minimums. On smaller systems, reduce `--threads` values; memory use generally increases with the number of concurrent workers.

Temporary files are written below `--ramDiskPath`, which defaults to the server's RAM disk `/dev/shm`. If that location is not writable, INSPIIRED2 defaults the output directory. The Docker `--shm-size` setting controls the space available in `/dev/shm`.

<br>

### Installation

The documentation below focuses on using INSPIIRED2 within the provied Docker image. Alternatively, the software can be installed directly on your system by cloning this repository and calling inspiired2.R. The software requires a number of R libraries to be preinstalled as well as third party software packages (blastn, nhmmer, cd-hit-est). 

<br>

### Required inputs

INSPIIRED2 requires three inputs:
  - Paired end sequencing (R1, R2, I1) with readIDs in the same order between files.
  - A [sample data](sampleData.tsv) file matching sample replicates to I1 barcode sequecnes and linker sequences.
  - A [bash script](https://github.com/helixscript/INSPIIRED2/blob/main/run.sh) calling one or more INSPIIRED2 modules.  

<br>

### Quick start and validation
Download and load the distributed Docker image:

```
wget https://bushmanlab.org/export/inspiired2_latest.tar.gz
```
```bash
docker load -i inspiired2_latest.tar.gz
```
Run the bundled synthetic test:

```
docker run --rm -it --shm-size=5g inspiired2 bash
```

```
cd /opt/INSPIIRED2/tests/synTests/U5_50sites_seed1
```
```bash
./run.sh
```

The test takes about 5 minutes to complete and report PASS at the end will if the MD5sum of the output matches the expected value. 

<br>

### Starting analyses using the Docker image

The basic INSPIIRED2 invocation command has this structure:
```
docker run --rm     \
  --shm-size=20g    \
  -v ./:/workspace  \
  -w /workspace     \
  inspiired2 bash run.sh
```
The`--shm-size` flag defines the max. amount of memory allowed to be used as scratch space during analysis. 20GB is a reasonable value for most moderate size Illumina paired-end data sets. This value should be increased for large data sets and should not reach an appreciable percentage of your total RAM. 

` -v ./:/workspace` mounts your analysis directory to `/workspace` inside of the Docker container. Here we are mounting the current directory `./` to `/workspace` within the Docker container. The analysis directory is expected to contain your sequencing data, sample data file, and processing script (described next).

`-w /workspace` instructs Docker to make all paths relative to `/workspace` within the Docker image.

`inspiired2 bash run.sh` instructs docker to run the processing script [run.sh](https://github.com/helixscript/INSPIIRED2/blob/main/run.sh), located in your analysis directory, in a Docker container created with the `inspiired2` Docker image.

By default, all output files will be owned by root. To change ownership to the user initiating the analysis, add this argument:  `--user "$(id -u):$(id -g)"`

<br>

## Resource data files

INSPIIRED2 is provided with a number of annotated reference genomes (hg38, hs1, sacCer3, mm10, canFam4, and macFas5) as well as U3 and U5 LTR HMMs created with data from Los Alamos National laboratories. The `showResources` command can be used to list available resources provided with the Docker image. All genomes and genome annotations were created with the included script `tools/buildRefGenomeObjects.R`. This script accepts UCSC genome IDs and pulls data from UCSC data portals to build required data objects. A local install of RepeatMasker is required to create *.repeatTable.gz files required by the `annotateRepeats` module.  

```
docker run --rm inspiired2 bash -c 'inspiired2 showResources' 
```
```
+-- data 
+-- genomeAnnotations 
|   +-- hg38.TUs.rds 
|   +-- hg38.exons.rds 
|   +-- hg38.repeatTable.gz 
    ...
|   +-- sacCer3.TUs.rds 
|   +-- sacCer3.exons.rds 
|   \-- sacCer3.repeatTable.gz 
+-- hmms 
|   +-- HIV1_LTR_U3_v1.0.cfg 
|   +-- HIV1_LTR_U3_v1.0.hmm 
|   +-- HIV1_LTR_U5_v1.0.cfg 
|   +-- HIV1_LTR_U5_v1.0.hmm 
    ...
|   +-- validation.cfg 
|   \-- validation.hmm 
+-- referenceGenomes 
|   +-- canFam4.2bit 
|   +-- hg38.2bit 
|   +-- hs1.2bit 
|   +-- macFas5.2bit 
|   +-- mm10.2bit 
|   \-- sacCer3.2bit 
\-- vectors 
 +-- CART19.fasta 
 +-- HXB2.fasta 
 \-- synDataTest.fasta
 ```

In this data tree, reference genomes are stored in the `referenceGenomes` directory using the 2bit data format and are named with an identifier followed by '.2bit'. Genome annotations are stored in the `genomeAnnotations` directory. For each genome identifier, *.TUs.rds files stores gene transcription unit coordinates and *.exons.rds files store gene exon coordinates. Coordinates are stored as GenomicRange R data objects. Repeat annotations, created by RepeatMasker, are stored in *.repeatTable.gz files. These files contain the compressed tabular output created by RepeatMasker. Vector FASTA file are stored in the `vectors` directory and HMMs are stored in the `hmms` directory. Vector FASTA files are used to filter out anchor reads which read into the vector bodies rather than into flanking genomic DNA. Each HMM has a corresponding configuration file where the .hmm suffix of the HMM has been replaced with .cfg (discussed in the HMM section below).


Custom reference genomes, gene annotations, vector sequences, and HMMs can be shared with the Docker image at run time by using an additional mount flag: `-v  ~/data:/resources:ro` to overlay custom files onto INSPIIRED2's data file tree. In this example, we are mounting a local file tree  `~/data` to `/resources` within the Docker container. Custom data must be organized in the same way that data is organized within INSPIIRED's data folder. 
```
%> tree ~/data 
  ~/data  
    └── hmms  
        └── myCustomProfile.hmm
 ```

When data matching INSPIIRED2's data tree is mounted to `/resources` in the Docker container, the data is superimposed onto the INSPIIRED2's data file tree and overwrites existing entries if the same names are used, eg.

```
docker run --rm -v  ~/data:/resources:ro inspiired2 bash -c 'inspiired2 showResources'
```
```
(...)
|   +-- sacCer3.exons.rds 
|   \-- sacCer3.repeatTable.gz 
+-- hmms 
|   +-- HIV1_LTR_U3_v1.0.cfg 
|   +-- HIV1_LTR_U3_v1.0.hmm 
|   +-- HIV1_LTR_U5_v1.0.cfg 
|   +-- HIV1_LTR_U5_v1.0.hmm 
|   +-- generic_CART19_v1.0.cfg 
|   +-- generic_CART19_v1.0.hmm 
|   +-- myCustomProfile.hmm   <===== overlayed data file 
|   +-- validation.cfg 
|   \-- validation.hmm 
+-- referenceGenomes 
|   +-- canFam4.2bit 
|   +-- hg38.2bit
(...)
```

<br>

## Sample data file

A tab delimited file defining sample replicate barcode and linker sequences is required to demultiplex sequencing runs. This file is a required parameter for the demultiplex module. An example file is provided with the software [`sampleData.tsv`](sampleData.tsv).

| Column | Description |
|---|---|
| `trial` | Study, experiment, or analysis-group identifier. |
| `subject` | Biological subject identifier. Integration positions are standardized across samples and replicates within each `trial`/`subject`. |
| `sample` | Sample identifier. Final site records are assembled at this level. |
| `replicate` | Technical-replicate identifier. Values must be integers. |
| `index1Seq` | Expected Index 1 barcode sequence. |
| `adriftReadLinkerSeq` | Complete linker sequence at the beginning of the adrift read, with the UMI represented by `N` characters. |
| `refGenome` | Reference identifier matching an installed `<refGenome>.2bit` file. |
| `leaderSeqHMM` | HMM filename, including `.hmm`, used to recognize the vector-terminal sequence in anchor reads. |
| `vectorFastaFile` | Vector FASTA filename used by the internal-vector read filter. |
| `mode` | Vector-end detection mode(`U3` or `U5`). |

Example:

```text
trial	subject	sample	replicate	index1Seq	adriftReadLinkerSeq	refGenome	leaderSeqHMM	vectorFastaFile	mode
trial1	subject01	day0	1	CAGTGGGTCTAA	GAACGAGCACTAGTAAGCCCNNNNNNNNNNNNCTCCGCTTAAGGGACT	hg38	HIV1_1-100_U5.hmm	HXB2.fasta	U5
```

Every `adriftReadLinkerSeq` must contain one contiguous UMI region (Ns) and match, case-insensitively:

Additional requirements:

- Resource names are case-sensitive and must match installed reference genome identifiers, HMM, vector, and reference files.
- Barcodes and linkers pairings should remain distinguishable after the configured mismatch allowances are applied.  

It is strongly recommended that the optional `validateSampleData` module is ran near the start of pipelines, eg.

```inspiired2 validateSampleData --outputDir out --sampleData sampleData.tsv```

This tool confirms that sampleData files have the expected format, column names, data formats and that barcodes and linkers pairings are unique for each sample replicate. If database credentials are provided, the module will confirm that sample replicates have not already been processed and archived:

```inspiired2 validateSampleData --outputDir out --sampleData sampleData.tsv --dbConfigFile my.cnf --dbConfigID inspiiried_admin```

The database system and associated data lake is dicussed later. If the `validateSampleData` module detects an error, it will stop processing scripts, eg.

```
#!/usr/bin/env bash
set -euo pipefail

inspiired2 testDBconn         --dbConfigFile my.cnf --dbConfigID inspiiried2_admin --readData --writeData
inspiired2 validateSampleData --outputDir out --sampleData sampleData.tsv --dbConfigFile my.cnf --dbConfigID inspiiried2_admin

# demultiplex and following modules will NOT run if validateSampleData fails.

inspiired2 demultiplex        --outputDir out --sampleData sampleData.tsv  \
                              --indexReads  I1.fastq.gz --adriftReads R1.fastq.gz --anchorReads R2.fastq.gz
```

<br>

## Standard workflow

The pipeline is a daisy chain: the primary RDS file output of one module becomes the input to the next. Modules are chained together in a [shell script](run.sh) which is passed to the Docker image:

```bash
#!/usr/bin/env bash
set -euo pipefail

inspiired2 demultiplex                  \
  --outputDir  out                      \
  --sampleData  sampleData.tsv          \
  --indexReads  I1.fastq.gz             \
  --adriftReads R1.fastq.gz             \
  --anchorReads R2.fastq.gz

inspiired2 prepReads         --outputDir out --inputData out/demultiplex.rds
inspiired2 alignReads        --outputDir out --inputData out/prepReads.rds
inspiired2 buildFragments    --outputDir out --inputData out/alignReads.rds
inspiired2 buildStdFragments --outputDir out --inputData out/buildFragments.rds
inspiired2 buildSites        --outputDir out --inputData out/buildStdFragments.rds
inspiired2 nearestGenes      --outputDir out --inputData out/buildSites.rds
inspiired2 annotateRepeats   --outputDir out --inputData out/nearestGenes.rds
```

Setting `set -euo pipefail` at the top of processing script instructs the script to stop at the first failed module.

| Module | Main role | Primary output |
|---|---|---|
| `demultiplex` | Quality-trim and assign reads using Index 1 and linker sequences | `demultiplex.rds` |
| `prepReads` | Recognize vector-terminal sequence and prepare genomic read segments | `prepReads.rds` |
| `alignReads` | Align anchor and adrift genomic sequences to reference genomes | `alignReads.rds` |
| `buildFragments` | Pair compatible mate alignments into candidate physical fragments | `buildFragments.rds` |
| `buildStdFragments` | Standardize boundaries, handle multi-hits, filter PCR artifacts, and collapse fragments | `buildStdFragments.rds` |
| `buildSites` | Assemble sample-level integration sites and calculate abundance | `buildSites.rds` |
| `nearestGenes` | Add gene, exon, and nearest-gene annotations | `nearestGenes.rds` |
| `annotateRepeats` | Add overlapping repeat names and classes | `annotateRepeats.rds` |

`showResources`, `validateSampleData`, `testHMMs`, `buildSeqDataMap`, `testDBconn`, and `pullDBrecords` are supporting commands rather than required stages of the standard chain.

<br>

## Working with HMMs
Anchor reads containing the ends of vector LTR sequences are recognized using vector specific HMMs. An installed HMM identifier must be associated with each sample replicate in sampleData files. HMMs are used because themy are particularly adept at recognizing mismatches and minor indels that can occur due to natural variation and sequencing error.  Vector HMMs are created with the HMMER software package for each vector used in your analysis. To create a vector specific HMM, first create a FASTA file with the expected vector sequence you expect to observe in anchor read sequences. This will be the expected sequence observed before transitioning into genomic DNA, eg.

```
docker run -it --rm  inspiired2 bash
```

```
echo -e ">seq\nGAAAATCTCTAGCA" > test.ff
```

Next, use HMMER to create a HMM with this FASTA file.
```
hmmbuild myVector.hmm test.fasta
```

Now that we created an HMM, we need to determine how to score it. Next create a FASTA file containing minor variations in your sequence to see how it affects the HMM score. For example, here we create a file named `test2.ff` and make minor changes which we would still consider valid hits.

``` 
echo ">seq
GAAAATCTCTAGCA
>seq_1SNP
GAAGATCTCTAGCA
>seq_2SNPs
GAAGATCTCAAGCA
>seq_1del
GAAAATTCTAGCA
>seq_1del_1ins
GAAATCTCTGAGCA" > test2.ff
```
Once we create a couple of minor variations in our target sequence, we evaluate the variations with our HMM.  
First run this command to evaluate the test sequences:

```
nhmmer --F1 1 --F2 1 --F3 1 -T -5 --incT -5 --nobias --popen 0.15 --pextend 0.05 --tblout out.tbl myVector.hmm test2.ff
```

Next, review the output (out.tbl) to determine a minimum acceptable score:
  
```
# target name        accession  query name           accession  hmmfrom hmm to alifrom  ali to envfrom  env to  sq len strand   E-value  score  bias  description of target
#------------------- ---------- -------------------- ---------- ------- ------- ------- ------- ------- ------- ------- ------ --------- ------ ----- ---------------------
seq                  -          test                 -                1      14       1      14       1      14      14    +      0.0063    3.7   1.1  -
seq_1SNP             -          test                 -                1      14       1      14       1      14      14    +       0.016    2.8   0.3  -
seq_2SNPs            -          test                 -                1      13       1      13       1      14      14    +        0.15    0.5   0.9  -
seq_1del_1ins        -          test                 -                3      10       2       9       1      14      14    +        0.29   -0.1   0.2  -
seq_1del             -          test                 -                4      13       3      12       1      13      13    +        0.38   -0.4   1.2  -
```
  
Examine the HMM scores in column 14 (score) and make a decision about the lowest score that provides an acceptable match. In this example, we will go with 0.5. Next, we will create an *tab delimtied* settings file for the new HMM. This file needs to have the same name as the HMM file except we replace ".hmm" with ".cfg". The settings file provides default scoring parameters for the HMM. Here is an example:
  
```
HMMminStartPos  1
HMMmaxStartPos  5
HMMminFullBitScore      10
HMMmaxFullBitScore      30
HMMmatchEnd     TRUE
HMMmatchTerminalSeq     CA
HMMmatchEndRadius       2
```

### Field definitions

| Field | Example value | Definition |
|---|---|---|
| `HMMminStartPos` | 1 | Earliest allowed start of the HMM alignment on the anchor read. Positions are 1-based, measured from the beginning of the read. Must be an integer of at least `1`. |
| `HMMmaxStartPos` | 5 | Latest allowed start of the HMM alignment on the anchor read. Must be an integer greater than or equal to `HMMminStartPos`. The start-position bounds are inclusive. |
| `HMMminFullBitScore` | 10 | Minimum accepted `nhmmer` bit score, inclusive. Hits below this value are rejected. Must be a finite number; decimal and negative values are permitted. |
| `HMMmaxFullBitScore` | 30 | Maximum accepted `nhmmer` bit score, inclusive. Hits above this value are rejected, even if they are stronger matches. Must be finite and greater than or equal to `HMMminFullBitScore`. |
| `HMMmatchEnd` | TRUE | Whether to require the alignment to reach the end of the HMM within the tolerance set by `HMMmatchEndRadius`. Accepts TRUE or FALSE, case-insensitively. This checks the model-end position; it does not require alignment from the first position of the model. |
| `HMMmatchTerminalSeq` | CA | Exact nucleotide sequence required near the alignment endpoint on the anchor read. Its final base becomes the leader endpoint used for trimming. Set to `none` to disable this check. Sequences are converted to uppercase and may contain `A`, `C`, `G`, `T`, or `N`; matching is literal, so `N` is not a wildcard. |
| `HMMmatchEndRadius` | 2 | Non-negative integer tolerance used for both the HMM-end check and the terminal-sequence search. For the model-end check, it is the allowed difference between the model length and the last aligned model position. For terminal matching, it is the allowed shift of the motif's final base from the alignment endpoint on the read. |

Start positions refer to the **anchor read**, while `HMMmatchEnd` evaluates positions within the **HMM model**. The model length is read from the `LENG` entry in the `.hmm` file.


Once an HMM is created, default scoring parameters should be refined with real data. The `testHMMs` module reads in the output of the demultiplex module and runs demultiplexed reads through their associated HMMs. HMM scores and HMM alignment start positions are plotted on a grid. HMM hits that would be included in an analysis are inscribed with a blue box drawn atop of the grid. The position of the blue box is determined by the HMM default scoring parameters (`data/hmms/*.cfg`). Alternatively, in order to focus processing parameters, scoring parameters can be passed to the module using the `--HMMparams` flag. This flag accepts a comma delimited string of the processing parameters shown above. Adjust parameters until the blue box is gating scores in an manner appropriate for your work. These settings should be recorded inHMM cfg files to be used in the future. If you are working with wild infections or anchor reads starting from multiple locations within LTRs, this configuration should be done for each sequencing run and specific HMM parameters should be passed to the `prepReads` module using the same `--HMMparams` flag rather than relying on the HMMs default scoring parameters stored .cfg files.

```
inspiired2 testHMMs --outputDir out --outputDir INSPIIRED2   \
--inputData INSPIIRED2/demultiplex.rds                       \
--HMMparams 'HIV1_LTR_U5_v1.0.hmm,1,6,6,26,TRUE,CA,2'        \
--scoreBinWidth 2 --startPosBinWidth 2 --minScoreBinPct 1
```

<p align="center">
  <img src="figures/testHMMs.png" alt="INSPIIRED HMM test" />
</p>

<br>

## Database and data lake

INSPIIRED2 suports an optional database and data lake systems to facilitate longitudinal analyses. The database requires a SQL server not provided with the software. 

__This section can be skipped for users not using the provided database / data lake systems.__

The required database and database users can be created with the [provided SQL file](https://github.com/helixscript/INSPIIRED2/blob/main/inspiired2_dbSetup.sql). The password for the two database users and server details should be updated in the provided SQL before running the commands.

```
mysql -u myUser -p < inspiired2_dbSetup.sql
```

This SQL file creates the inspiired2 database which contains two tables:

```SQL
MariaDB [inspiired2]> desc fragments;
+-----------------+--------------+------+-----+---------------------+-------+
| Field           | Type         | Null | Key | Default             | Extra |
+-----------------+--------------+------+-----+---------------------+-------+
| trial           | varchar(100) | NO   | PRI | NULL                |       |
| subject         | varchar(100) | NO   | PRI | NULL                |       |
| sample          | varchar(100) | NO   | PRI | NULL                |       |
| replicate       | int(11)      | NO   | PRI | NULL                |       |
| ref_genome      | varchar(10)  | NO   | PRI | NULL                |       |
| mode            | varchar(20)  | NO   | PRI | NULL                |       |
| total_fragments | int(11)      | YES  |     | NULL                |       |
| processed_date  | timestamp    | YES  |     | current_timestamp() |       |
| data_file_name  | varchar(50)  | YES  |     | NULL                |       |
+-----------------+--------------+------+-----+---------------------+-------+

MariaDB [inspiired2]> desc sites;
+----------------+--------------+------+-----+---------------------+-------+
| Field          | Type         | Null | Key | Default             | Extra |
+----------------+--------------+------+-----+---------------------+-------+
| trial          | varchar(100) | NO   | PRI | NULL                |       |
| subject        | varchar(100) | NO   | PRI | NULL                |       |
| sample         | varchar(100) | NO   | PRI | NULL                |       |
| ref_genome     | varchar(10)  | NO   | PRI | NULL                |       |
| mode           | varchar(20)  | NO   | PRI | NULL                |       |
| total_sites    | int(11)      | YES  |     | NULL                |       |
| processed_date | timestamp    | YES  |     | current_timestamp() |       |
| data_file_name | varchar(50)  | YES  |     | NULL                |       |
+----------------+--------------+------+-----+---------------------+-------+

```

The fragments table records sample and processing details and points to files containing fragment details. `data_file_name` stores the name of files in the associated data lake which stores the outputs of the `buildFragments` module using the Parquet data format rather than the default RDS format. Data files are named using their MD5 sum values, eg. 7c4b317642bbc9573f3c5850b7e104ab.parquet. Database functionality can be turned on by providing the `buildFragments` module both the `--dbConfigFile` and `--dbConfigID` flags. These flags store the path to an [SQL credential file](https://github.com/helixscript/INSPIIRED2/blob/main/inspiired2.cnf) and the credential block id within that file, eg.
```
inspiired2 buildFragments --outputDir out --inputData out/alignReads.rds --dbConfigFile my.cnf --dbConfigID inspiired2_admin
```

Database functionality also requires the mounting of a file system to store the data lake. This file system needs to be mounted with the Docker call and mounted to /data within container, eg.
```
docker run --rm                  \
  --shm-size=20g                 \
  --user "$(id -u):$(id -g)"     \
  -v /opt/INSPIIRED2_data:/data  \
  -v ./:/workspace               \
  -w /workspace                  \
  inspiired2 bash run.sh
```

Importantly, the mounted data lake directory must contain an empty file name `.inspiired`. This requirement is a safeguard against mounting a directory not intended to serve as your data lake. The `buildFragments` module will throw an error if you try to store a fragment record that has been stored earlier. The `validateSampleData` module, ran with database credential flags, will check to see if sample replicates have existing records in the database.

The buildStdFragments module has an option, `--pullSubjectFragments`, to automatically pull all archived fragments associated with incoming trial / subject pairings. This feature allows all fragments associated with a subject to be standardized together and continue through the pipeline to update archived sites. This co-standardization ensures that integration site positions are consistent across samples. These additional database fragments will continue to the `buildSites` module and update previous sites records in the database.

The `buildSites`, `nearestGenes`, and `annotateRepeats` modules support optional writes to the `sites` database table and its Parquet data lake. Supply both `--dbConfigFile` and `--dbConfigID` to enable writes.

Database writes from all three modules require successful archived-fragment retrieval by `buildStdFragments --pullSubjectFragments`. Every input row must have `pullSubjectFragments = TRUE`, and the RDS must retain its valid rebuild manifest. Missing, false, mixed, or missing-value flags and invalid manifests stop a database-enabled run before it connects. A successful archive query with no matching historical fragments still qualifies: it establishes that there is no prior archived evidence to combine.

For each processed `trial / subject / sample / refGenome` group, each of these modules replaces the complete site collection across all modes. Earlier U5-only records are removed when their evidence becomes `dual detect`, while surviving U5-only and U3-only sites are repopulated from the combined fragment evidence. Other samples and reference genomes are outside that replacement scope. The SQL primary key still includes `mode`, and each resulting mode group retains its own Parquet file. New files are prepared before the transaction; the committed result, including absence of obsolete modes, is verified before old unreferenced files are removed.

`buildSites` validates the fragment manifest and records the original processed-group list in its site output, even when it runs without database credentials. `nearestGenes` and `annotateRepeats` preserve that list and the retrieval flag through their RDS outputs. This includes processed groups with no surviving sites while other groups remain, so their obsolete records can also be removed. The first site-database upload can therefore occur at any of the three stages. Globally empty inputs remain errors and do not authorize deletion.

Pass complete, current RDS outputs along this chain. Do not subset rows or manufacture provenance: the flag records retrieval history, and the manifest's row-count check detects a changed number of rows, but these checks do not establish that an old RDS is current after a newer independent run. Older RDS files remain usable for annotation without database options; missing or invalid provenance is not promoted into upload eligibility. To upgrade an existing sites RDS, rerun the updated `buildSites` on complete standardized fragments carrying valid retrieval provenance, then rerun the annotations. Rerun `buildStdFragments --pullSubjectFragments` as well if its output lacks that provenance.

Example with the first site-database upload at the final annotation stage:

```bash
inspiired2 buildStdFragments --outputDir out --inputData out/buildFragments.rds --pullSubjectFragments --dbConfigFile my.cnf --dbConfigID inspiired2_admin
inspiired2 buildSites --outputDir out --inputData out/buildStdFragments.rds
inspiired2 nearestGenes --outputDir out --inputData out/buildSites.rds
inspiired2 annotateRepeats --outputDir out --inputData out/nearestGenes.rds --dbConfigFile my.cnf --dbConfigID inspiired2_admin
```

The same credential pair can also be supplied to `buildSites` or `nearestGenes` when an earlier database update is wanted.

<br>

## Estimating clonal abundances

Clonal abundance is estimated primarily using the [sonic abundance method](https://pubmed.ncbi.nlm.nih.gov/22238265), in which the number of distinct sheared fragments associated with an integration site serves as a proxy for abundance. INSPIIRED2 can also report UMI counts as a supplementary abundance measure. UMIs are extracted from the N-defined region of each adrift-read linker during demultiplex. To preserve the recovered sequences for downstream reporting, supply -`-captureUMIs`. Otherwise, after duplicate-sequence collapsing, UMI sequences are replaced internally with the placeholder AAAAAAAAAAAA, and buildSites reports UMI counts as NA.
Because the common linker can promote PCR-mediated exchange of UMIs among fragments, counting every observed UMI may overestimate molecular abundance. buildStdFragments therefore consolidates UMI labels separately within each standardized fragment in each sample replicate. `--UMIprocessingMinSortReads` (default 10) specifies the minimum total number of distinct read IDs that a standardized fragment must contain before more than one UMI may be retained; it is not a per-UMI support threshold. For fragments meeting this requirement, `--UMIprocessingMinPercentTotal` (default 20) specifies the minimum percentage of read-level records that must carry a UMI for that UMI to be considered dominant. If the fragment contains fewer than the required number of read IDs, or no more than one UMI passes the percentage threshold, all records are assigned the most frequently observed UMI. If multiple UMIs qualify, low-frequency UMI observations are redistributed among the retained dominant UMIs. This procedure changes UMI assignments but removes no reads or fragments. buildSites subsequently reports the number of distinct processed UMI labels across the fragments supporting each integration site. Supplying --disableDominantUMIs bypasses this consolidation and retains the observed UMI labels.

<br>

## General command behavior

Core modules accept the following options:

| Flag | Default | Meaning |
|---|---:|---|
| `--outputDir` | Required | Output directory. It is normally created during module setup. |
| `--inputData` | Required | RDS output from the preceding module. `demultiplex` uses raw input flags instead. |
| `--threads` | `50` | Maximum worker or library thread count.  |
| `--fileTag` | Module name | Base name for output files. Allows modules to be run more than once by changing their output file base names.  |
| `--ramDiskPath` | `/dev/shm` | Scratch filesystem; falls back to `outputDir` when not writable. |

<br>


## Core analysis modules

The standard workflow contains eight core modules.  
Each saves an RDS result which serves as the input for the next module.  


| Module | Main input | Default main output | Purpose |
|---|---|---|---|
| `demultiplex` | Sample table and synchronized I1/R1/R2 FASTQ files | `demultiplex.rds` | Assign read pairs to sample replicates and trim their linker/low-quality sequence. |
| `prepReads` | `demultiplex.rds` | `prepReads.rds` | Recognize the vector leader, recover genomic sequence, and filter internal-vector reads. |
| `alignReads` | `prepReads.rds` | `alignReads.rds` | Align both mates to their assigned reference genomes. |
| `buildFragments` | `alignReads.rds` | `buildFragments.rds` | Combine mate alignments into candidate genomic fragments. |
| `buildStdFragments` | `buildFragments.rds` | `buildStdFragments.rds` | Standardize boundaries, resolve supported multi-mapping reads, and filter competing fragment evidence. |
| `buildSites` | `buildStdFragments.rds` | `buildSites.rds` | Assemble sample-level integration sites and calculate abundance measures. |
| `nearestGenes` | `buildSites.rds` | `nearestGenes.rds` | Add gene, exon, and nearest-gene annotations. |
| `annotateRepeats` | `nearestGenes.rds` | `annotateRepeats.rds` | Add overlapping repeat annotations. |

<br>

## Command conventions and shared behavior

Use `inspiired2 <module> [options]`.

Options marked **Required** have no default. Boolean flags default to `FALSE`: supply the flag by itself to set it to `TRUE`, and omit it to keep `FALSE`. Do not append `TRUE` or `FALSE` to a flag. String values containing spaces, regular expressions, or a pipe must be quoted. The value `none` is a literal sentinel string where shown.

The default `--fileTag` is the module name. Each core module writes `<fileTag>.rds`, a `<fileTag>.log` execution log, a `<fileTag>.yml` parameter record, and a `<fileTag>.done` marker after successful completion. Additional outputs are listed under the relevant module. Existing RDS files are not an automatic skip/resume mechanism: an invoked module overwrites previous results.

Temporary working files use `--ramDiskPath`, normally `/dev/shm`; an unwritable path falls back to the output directory. Some intermediate files also use a `<fileTag>_tmp` directory under the output directory. Temporary working directories are cleaned up when a module exits. 

<br>

## Module overviews
### demultiplex: assign read pairs to sample replicates

`demultiplex` assigns synchronized read pairs to the libraries defined in a sample table. Assignment normally requires a matching Index 1 barcode and matching linker segments before and after the UMI on the adrift read.

**Inputs:** a tab-delimited sample table with a header, plus synchronized Index 1, adrift, and anchor FASTQ files. Plain and gzip-compressed FASTQ input can be used. In the standard library layout, adrift reads are R1 and anchor reads are R2.

**Outputs:** `demultiplex.rds`, containing assigned read pairs, sequences, metadata, UMIs or placeholders, and `nReads`; and `demultiplex.tbl`, the sample table with `demultiplexedReads` totals added. Sample rows with no assigned reads receive a count of zero.

```bash
inspiired2 demultiplex --outputDir out \
  --sampleData sampleData.tsv          \
  --indexReads I1.fastq.gz             \
  --adriftReads R1.fastq.gz            \
  --anchorReads R2.fastq.gz
```

The module checks that all three FASTQ streams contain matching read IDs in the same order. It optionally reverse-complements Index 1 reads based on barcode matches, optionally applies Golay correction, and quality-trims both mates. Reads must remain long enough to accommodate the longest configured linker plus at least one additional base before assignment. After matching, the module extracts the UMI, removes the entire configured linker from the adrift read, trims matching poly-G tails, and removes pairs with empty sequences.

All occurrences of a read ID assigned more than once are discarded. By default, identical UMI/anchor/adrift sequence combinations are then collapsed within each trial, subject, sample, and replicate, with the original read-pair count stored in `nReads`.

| Option | Value type | Default | Explanation |
|---|---|---|---|
| `--outputDir` | path | **Required** | Directory for this module's result files, log, parameter record, and completion marker. Create it before starting the workflow. |
| `--sampleData` | path | **Required** | Tab-delimited sample definition file, with a header and one row per library/sample replicate. Required columns are defined below. |
| `--indexReads` | path | **Required** | Index 1 FASTQ file, optionally gzip-compressed. Records must be synchronized with both mate files. |
| `--adriftReads` | path | **Required** | FASTQ file for the linker-side mate, normally R1. This read begins with the linker/UMI structure and continues into genomic DNA. |
| `--anchorReads` | path | **Required** | FASTQ file for the vector-side mate, normally R2. This read contains the vector-terminal leader followed by genomic DNA. |
| `--threads` | integer | `50` | Number of parallel demultiplexing workers. FASTQ input is streamed in batches of up to one million read pairs; this option also sets the data.table thread count. |
| `--fileTag` | string | `demultiplex` | Output filename prefix. For example, run1 produces run1.rds, run1.log, run1.yml, and run1.done, plus any module-specific audit files. |
| `--index1ReadMaxMismatch` | integer | `1` | Maximum number of nucleotide mismatches allowed when matching the sample Index 1 barcode. Use a non-negative integer; 0 requires an exact match. |
| `--autoBarcodeOrt` | flag | `FALSE` | Enable automatic Index 1 barcode-orientation detection using the first batch of up to one million I1 reads. Reverse-complement all I1 reads only when that orientation produces more exact matches to the sample-table barcodes. Without this flag, retain the supplied I1 orientation. |
| `--disablePostUmiLinker` | flag | `FALSE` | Skip sequence matching of the linker segment after the UMI. The configured linker coordinates are still used to extract the UMI and trim the linker. |
| `--postUmiLinkerMaxMismatch` | integer | `1` | Maximum mismatches in the linker segment after the UMI. Has no effect when post-UMI linker matching is disabled. |
| `--qualTrimHalfWidth` | integer | `3` | Half-width, in nucleotides, of the sliding window passed to ShortRead trimTailw for quality-based tail trimming of both mates. |
| `--qualTrimEvents` | integer | `2` | Number of failing quality events in the trimming window used by trimTailw to trigger tail trimming. |
| `--qualTrimScore` | integer | `10` | Phred quality threshold for tail trimming. The code converts this score to its Phred+33 quality character before calling trimTailw. |
| `--polyGfilterPattern` | string | `G{5,}[ATCN]?G{5,}.*$` | Regular expression used to remove a matching tail from each mate. The default finds at least five Gs, optionally one A/T/C/N, at least five more Gs, and everything following that run. Quote a custom expression. |
| `--disablePolyGfilter` | flag | `FALSE` | Skip regular-expression poly-G tail removal from both mates. Quality trimming and adrift linker removal still occur. |
| `--correctGolayIndexReads` | flag | `FALSE` | Attempt correction of 12-nucleotide Golay Index 1 barcodes before barcode matching. Index reads that cannot be corrected retain their original sequence and still undergo ordinary barcode matching. |
| `--disableAdriftReadLinkers` | flag | `FALSE` | Skip matching the linker segment before the UMI. Post-UMI matching is controlled independently, and linker/UMI extraction and linker trimming still occur. |
| `--adriftReadLinkerMaxMismatch` | integer | `1` | Maximum mismatches in the linker segment before the UMI. Has no effect when that linker-matching step is disabled. |
| `--ramDiskPath` | path | `/dev/shm` | Parent directory for a unique temporary working directory. If this path is not writable, shared initialization uses the output directory. Selecting a path does not allocate RAM or change its capacity. |
| `--disableSequenceCollapse` | flag | `FALSE` | Retain one record per assigned read pair instead of collapsing records with identical UMI, anchor sequence, and adrift sequence within each trial/subject/sample/replicate. |
| `--captureUMIs` | flag | `FALSE` | Preserve extracted UMI sequences in the output for downstream processing. By default, UMIs are replaced by the common placeholder AAAAAAAAAAAA after duplicate collapsing. |
| `--help` | flag | — | Print this module's command-line help and exit. |
| `-h` | flag | — | Short form of the module help option. |

**Automatic Index 1 barcode orientation**

Automatic orientation detection is **off by default**. Supply `--autoBarcodeOrt` to enable it; the flag takes no value. For example:

```bash
inspiired2 demultiplex --outputDir out \
  --sampleData sampleData.tsv          \
  --indexReads I1.fastq.gz             \
  --adriftReads R1.fastq.gz            \
  --anchorReads R2.fastq.gz            \
  --autoBarcodeOrt
```

The module examines the first batch of up to 1,000,000 I1 records and counts how many complete I1 sequences exactly match any `index1Seq` value in the sample table. It makes a second count after reverse-complementing those same I1 sequences. Each record contributes at most once to each count, even if its barcode appears in several sample-table rows.

| Result of the comparison | I1 orientation used for processing |
|---|---|
| More exact matches after reverse complementation | Reverse-complement every I1 read. |
| More exact matches in the supplied orientation | Keep the supplied orientation. |
| Equal counts, including zero matches in both orientations | Keep the supplied orientation. |

One decision applies to every I1 batch and all samples in the run. The module reopens the I1 stream after this check, so the records examined for orientation are included in normal processing. The test does not change the sample table's `index1Seq` values or the orientation of the adrift and anchor reads. There is no minimum match-count or confidence threshold beyond the strict comparison above.

The orientation check uses exact, full-sequence equality. `--index1ReadMaxMismatch` controls subsequent barcode matching during sample assignment and does not relax this orientation test. Likewise, `--correctGolayIndexReads` is applied after the orientation decision; its corrections do not contribute to the orientation counts. The log records when orientation detection starts and adds a reverse-complement message when that orientation is selected.

**Required sample-table fields**

| Field | Meaning |
|---|---|
| `trial` | Trial or study identifier. |
| `subject` | Subject identifier within the trial. |
| `sample` | Sample identifier within the subject. |
| `replicate` | Technical-replicate identifier; downstream modules convert it to an integer. |
| `index1Seq` | Expected Index 1 barcode sequence. |
| `adriftReadLinkerSeq` | Full adrift linker sequence, with the UMI represented by a contiguous run of `N` bases. The current validator requires at least three A/C/G/T bases, at least five Ns, and at least three A/C/G/T bases, in that order. |
| `refGenome` | Reference-genome identifier matching a `.2bit` filename without its extension in `data/referenceGenomes`. |
| `vectorFastaFile` | Vector FASTA filename present in `data/vectors`. |
| `leaderSeqHMM` | HMM filename present in `data/hmms`. |
| `mode` | Detection mode. The validator accepts `U3`, `U5`, or the literal string `NA`; see the mode-handling notes below. |

The two linker-matching switches are independent. Disabling the pre-UMI linker test does not disable the post-UMI test. Disabling either or both tests also does not remove the requirement for a valid linker definition, or change the coordinates used for UMI extraction and linker removal.

**UMI handling:** duplicate collapsing uses the extracted UMI even when `--captureUMIs` is absent, because replacement with `AAAAAAAAAAAA` occurs afterward. Enable `--captureUMIs` at this stage if downstream UMI analysis is required. Later flags cannot recover discarded sequences. Site abundance remains based on fragment-length diversity; capturing UMIs supplies an additional output measure.

Sources: [modules/demultiplex.R](modules/demultiplex.R), [lib/demultiplex.R](lib/demultiplex.R).

<br>

### prepReads: trim sequencing reads and recognize the vector sequences

`prepReads` locates the vector-terminal at the beginning of each anchor read, saves it separately, and removes it to expose the genomic sequence for alignment. It also trims reads that extend through short inserts and filters likely internal-vector reads.

**Input:** `demultiplex.rds`, which includes each sample replicate's HMM, HMM configuration, and vector FASTA resources.

**Outputs:** `prepReads.rds`, containing genomic read pairs and the recovered vector sequence; and `prepReads_vectorHitReads.tsv.gz`, containing pairs rejected by the vector screen when that screen is enabled.

```bash
inspiired2 prepReads --outputDir out --inputData out/demultiplex.rds
```

The module runs `nhmmer`, chooses the highest-scoring forward-strand hit per anchor read, and then applies the configured start-position, score, model-end, and terminal-sequence requirements. A read whose selected hit fails these requirements is rejected. The sequence from the first read base through the accepted leader endpoint is stored as `leaderSeq`; the next base begins the genomic anchor sequence.

For over-read trimming, the module searches anchor reads for a reverse-complemented linker segment and adrift reads for a reverse-complemented leader segment. When several pattern matches occur, it uses the last match and trims immediately before it, provided the match begins after the first base. Both resulting mates must satisfy the minimum length. The final BLAST screen removes pairs whose anchor-read tail matches the assigned vector at the required identity and coverage.

| Option | Value type | Default | Explanation |
|---|---|---|---|
| `--outputDir` | path | **Required** | Directory for this module's result files, log, parameter record, and completion marker. Create it before starting the workflow. |
| `--inputData` | path | **Required** | Path to the demultiplex RDS output, normally out/demultiplex.rds. |
| `--threads` | integer | `50` | Number of parallel HMM-processing workers and requested threads for the parallel BLAST vector screen; also sets data.table threads. |
| `--fileTag` | string | `prepReads` | Output filename prefix. For example, run1 produces run1.rds, run1.log, run1.yml, and run1.done, plus any module-specific audit files. |
| `--ramDiskPath` | path | `/dev/shm` | Parent directory for a unique temporary working directory. If this path is not writable, shared initialization uses the output directory. Selecting a path does not allocate RAM or change its capacity. |
| `--disableOverReadTrimming` | flag | `FALSE` | Skip trimming reads that extend through the genomic insert into the opposite linker or leader. In this implementation, this also skips the minimum-read-length filter inside that step; empty reads are still removed after leader extraction. |
| `--disableVectorFilter` | flag | `FALSE` | Skip the BLAST screen for vector sequence at the genomic anchor-read tail. The vector-hit audit file is not produced when this screen is disabled. |
| `--ORtrimPatternWidth` | integer | `8` | Positive number of bases taken from reverse-complemented linker2 and recovered leader sequences to recognize over-reading. Both source sequences must be at least this long. |
| `--ORseqMaxMismatch` | number | `0.10` | Allowed mismatch fraction, expressed from 0 to 1, for an over-read pattern. The integer allowance is ceiling(pattern width × fraction); the defaults therefore allow one mismatch in an eight-base pattern. |
| `--minReadLength` | integer | `30` | Minimum number of bases required in each genomic mate after over-read trimming. Both mates must pass. This filter is active only when over-read trimming is enabled. |
| `--vectorTestWidth` | integer | `25` | Number of bases taken from the end of the genomic anchor read for the vector BLAST screen. This configured width is also the denominator used for hit coverage. |
| `--vectorTestMinPercentID` | number | `90` | Minimum BLAST nucleotide identity, expressed as a percentage from 0 to 100, for a vector hit. A qualifying hit must also pass the coverage threshold. |
| `--vectorTestMinCoverage` | number | `90` | Minimum percentage of the configured vector-test width covered by a BLAST alignment. Coverage is 100 × alignment length / vector-test width. |
| `--HMMparams` | string | `none` | Quoted override string defining the seven processing parameters for each HMM. The default reads matching .cfg files. If overrides are supplied, include every HMM used by the input; syntax and fields are defined below. |
| `--help` | flag | — | Print this module's command-line help and exit. |
| `-h` | flag | — | Short form of the module help option. |

**HMM configuration and override fields**

By default, `data/hmms/<name>.hmm` uses the matching `data/hmms/<name>.cfg`. A configuration contains exactly seven records in two tab-separated columns, with no header: field name, then value. Each field must occur once. Field order in the file is flexible because the parser matches names.

| Field | Value type | Meaning |
|---|---|---|
| `HMMminStartPos` | integer ≥ 1 | Earliest accepted alignment start on the anchor read, using 1-based coordinates. |
| `HMMmaxStartPos` | integer | Latest accepted alignment start on the anchor read, inclusive; must be at least the minimum start. |
| `HMMminFullBitScore` | finite number | Minimum accepted `nhmmer` bit score, inclusive. |
| `HMMmaxFullBitScore` | finite number | Maximum accepted bit score, inclusive; must be at least the minimum score. Hits above this maximum are rejected. |
| `HMMmatchEnd` | `TRUE` or `FALSE` | Whether to require the last aligned model position to lie within the configured end radius of the HMM's full length. |
| `HMMmatchTerminalSeq` | sequence or `none` | Exact terminal sequence required near the alignment endpoint on the read. Its final base sets the leader endpoint. `none` disables this check. Matching is literal; `N` is not a wildcard. |
| `HMMmatchEndRadius` | integer ≥ 0 | Tolerance in bases for the model-end check and for shifting the terminal motif's final base relative to the read alignment endpoint. |

For `--HMMparams`, an entry contains the HMM filename followed by the seven values in the table order:

```text
HMM_filename,min_start,max_start,min_score,max_score,match_end,terminal_sequence,end_radius
```

For example:

```bash
inspiired2 prepReads --outputDir out --inputData out/demultiplex.rds --HMMparams 'HIV1_LTR_U5_v1.0.hmm,1,5,10,30,TRUE,CA,2'
```

Parameter sets for more than one HMM can be provided separated with a `|` inside the quoted argument. When using .cfg file overrides, provide an entry for every HMM represented in the input. 

Terminal matching uses the first exact motif match from left to right within its search window. For example, an alignment endpoint of 50, motif `CA`, and radius 2 searches read bases 47–52, allowing the motif's final base at positions 48–52. Model-end matching and terminal-sequence matching can be disabled independently through their respective configuration fields.

The supporting `testHMMs` command can inspect score/start-position distributions before choosing settings.

Sources: [modules/prepReads.R](modules/prepReads.R), [supplied U5 configuration](data/hmms/HIV1_LTR_U5_v1.0.cfg).

<br>

### alignReads: align both mates to reference genomes

`alignReads` aligns genomic anchor and adrift sequences to a reference genome with BLAT. It retains every alignment passing the alignment filters so later stages can evaluate multiple alignments using paired-read and site-support evidence.

**Inputs:** `prepReads.rds` and `data/referenceGenomes/<refGenome>.2bit` for each reference genome represented in the input.

**Output:** `alignReads.rds`, an R list containing separate `anchorReads` and `adriftReads` alignment tables, joined to their read sequences and metadata.

```bash
inspiired2 alignReads --outputDir out --inputData out/prepReads.rds
```

Identical sequences are aligned once per reference genome, then their alignments are joined back to all corresponding read records. Anchor reads are aligned first. Only adrift reads whose anchor mate has an accepted alignment are processed. Stored query and genomic alignment coordinates use 1-based, inclusive intervals.

BLAT runs with permissive built-in score and identity settings (-minScore=0 and -minIdentity=0); INSPIIRED2 then applies its own identity, query-span coverage, and insertion filters. All of these filters must pass.

To enable BLAT's optional `-fine` refinement for both anchor and adrift reads, add `--blatFine`. This can change alignment endpoints and may increase runtime. It is disabled by default. The setting is recorded in the module's YAML parameters and output provenance, and the BLAT command is logged for each alignment chunk.

```bash
inspiired2 alignReads --outputDir out --inputData out/prepReads.rds --blatFine
```

**All command-line options**

| Option | Value type | Default | Explanation |
|---|---|---|---|
| `--outputDir` | path | **Required** | Directory for this module's result files, log, parameter record, and completion marker. Create it before starting the workflow. |
| `--inputData` | path | **Required** | Path to the prepReads RDS output, normally out/prepReads.rds. |
| `--threads` | integer | `50` | Maximum number of concurrent BLAT alignment workers. The module starts no more workers than available chunks, and also sets data.table threads. |
| `--fileTag` | string | `alignReads` | Output filename prefix. For example, run1 produces run1.rds, run1.log, run1.yml, and run1.done, plus any module-specific audit files. |
| `--ramDiskPath` | path | `/dev/shm` | Parent directory for a unique temporary working directory. If this path is not writable, shared initialization uses the output directory. Selecting a path does not allocate RAM or change its capacity. |
| `--minPercentID` | number | `95` | Minimum accepted alignment identity percentage, from 0 to 100, as calculated by the bundled pslScore.pl. Applied after BLAT returns alignments. |
| `--minAlignmentCoverage` | number | `95` | Minimum percentage of query length spanned by the alignment, from 0 to 100. Calculated as 100 × (query end − query start + 1) / query length after conversion to 1-based coordinates; it is a span measure, not the percentage of identical bases. |
| `--blatStepSize` | integer | `5` | Spacing, in bases, between BLAT seed tiles; passed as BLAT stepSize. A smaller spacing uses more seeds. Must be at least 1. |
| `--blatTileSize` | integer | `11` | Length, in bases, of BLAT seed tiles; passed as BLAT tileSize. Controls the exact-match seed length used to initiate alignments. Must be at least 1. |
| `--blatRepMatch` | integer | `3000` | Repeat-frequency threshold passed as BLAT repMatch, controlling suppression of overly frequent seed tiles. Must be at least 1. |
| `--blatFine` | flag | `FALSE` | Pass BLAT's `-fine` option for both anchor and adrift alignments. May improve alignment-end placement and increase runtime; evaluate the effect on the intended data. |
| `--blatMaxtNumInsert` | integer | `1` | Maximum accepted PSL tNumInsert: the number of target-side insertion/gap events. A non-negative post-alignment filter. |
| `--blatMaxqNumInsert` | integer | `1` | Maximum accepted PSL qNumInsert: the number of query-side insertion/gap events. A non-negative post-alignment filter. |
| `--blatMaxtBaseInsert` | integer | `1` | Maximum accepted PSL tBaseInsert: the total number of target-side bases in insertion/gap events. A non-negative post-alignment filter. |
| `--blatMaxqBaseInsert` | integer | `1` | Maximum accepted PSL qBaseInsert: the total number of query-side bases in insertion/gap events. A non-negative post-alignment filter. |
| `--dataRowChunkSize` | integer | `2500` | Maximum number of unique sequences per reference genome submitted to one alignment worker. Must be at least 1. Larger batches change work granularity and temporary-file size. |
| `--help` | flag | — | Print this module's command-line help and exit. |
| `-h` | flag | — | Short form of the module help option. |

Insertion **event counts** and inserted **base totals** are separate filters. For example, an alignment with one two-base target insertion passes a target-event limit of 1 but fails a target-base limit of 1. Increasing only the event limit does not relax the base-total limit.

Sources: [modules/alignReads.R](modules/alignReads.R), [BLAT parsing in lib/common.R](lib/common.R), [bin/pslScore.pl](bin/pslScore.pl).

<br>

### buildFragments: reconstruct candidate genomic fragments

`buildFragments` combines anchor and adrift alignments from the same read pair into rationale fragments spanning the vector–genome junction and a shearing boundary.

**Input:** `alignReads.rds`.

**Output:** `buildFragments.rds`, containing candidate fragment coordinates, strand, read sequences, recovered vector sequences, and sample metadata. Optional database export also saves fragment tables as Parquet files and records their metadata and filenames in SQL.

```bash
inspiired2 buildFragments --outputDir out --inputData out/alignReads.rds
```

Within each read-ID batch, the module evaluates combinations of mate alignments. Candidates must map to the same chromosome, have opposite alignment strands, and define a fragment length within the inclusive limits. The anchor alignment supplies the fragment strand. For a positive-strand anchor, the integration boundary is `fragStart`; for a negative-strand anchor, it is `fragEnd`. A read pair can produce several candidates when its alignments are ambiguous.

**All command-line options**

| Option | Value type | Default | Explanation |
|---|---|---|---|
| `--outputDir` | path | **Required** | Directory for this module's result files, log, parameter record, and completion marker. Create it before starting the workflow. |
| `--inputData` | path | **Required** | Path to the alignReads RDS output, containing anchorReads and adriftReads alignment tables. |
| `--threads` | integer | `50` | Sets the data.table thread count. The current outer loop over read-ID batches is sequential; this value does not create that many fragment-building workers. |
| `--fileTag` | string | `buildFragments` | Output filename prefix. For example, run1 produces run1.rds, run1.log, run1.yml, and run1.done, plus any module-specific audit files. |
| `--ramDiskPath` | path | `/dev/shm` | Parent directory for a unique temporary working directory. If this path is not writable, shared initialization uses the output directory. Selecting a path does not allocate RAM or change its capacity. |
| `--dataRowChunkSize` | integer | `5000` | Number of distinct read IDs processed in one fragment-building batch. Each batch can contain many more alignment combinations when reads map to multiple locations. |
| `--minFragmentLength` | integer | `40` | Minimum accepted fragment length in bases, inclusive. Length is fragEnd − fragStart + 1. |
| `--maxFragmentLength` | integer | `100000` | Maximum accepted fragment length in bases, inclusive. |
| `--dbConfigFile` | path | `none` | Path to a MariaDB/MySQL-format credential configuration file. Database/Parquet export is enabled only when this and the configuration-group identifier are both different from none. |
| `--dbConfigID` | string | `none` | Credential group name in the database configuration file, passed to RMariaDB as group. Both database configuration arguments are needed to enable export. |
| `--overwriteDBrecords` | flag | `FALSE` | Permit replacement of an existing database row with the same trial, subject, sample, replicate, reference genome, and mode. Without this flag, an existing row stops the export. Previous Parquet files are retained after replacement. |
| `--help` | flag | — | Print this module's command-line help and exit. |
| `-h` | flag | — | Short form of the module help option. |

**Database and Parquet export**

Supplying both database configuration values (--dbConfigFile and --dbConfigID) enables this optional export. The credential file is read by RMariaDB using the requested group. An external file system directory containing a marker file named `.inspiired` must be mounted to /data in the container. The main RDS result is written independently of this export.

Candidate fragments are grouped by trial, subject, sample, replicate, reference genome, and mode. Each group is written to an MD5-named Parquet file under `/data`. The SQL row stores these identifiers, the number of distinct fragment-coordinate records, and the Parquet filename. 

The supporting `pullDBrecords` command can select stored fragment groups and rebuild an RDS input for `buildStdFragments`.

Sources: [modules/buildFragments.R](modules/buildFragments.R), [database initialization in lib/common.R](lib/common.R).

<br>

### buildStdFragments: standardize boundaries and filter fragment evidence

`buildStdFragments` reduces small coordinate differences, resolves multi-mapping reads with unambiguous external support, filters competing anchor-sequence evidence, and consolidates records into standardized fragments.

**Input:** `buildFragments.rds`, or a compatible candidate-fragment table reconstructed with `pullDBrecords`.

**Main output:** `buildStdFragments.rds`, containing standardized coordinates, `posid`, total `reads`, contributing `readIDs`, UMI lists, representative leaders, preparation/sample metadata, and the factor column `pullSubjectFragments`.

`pullSubjectFragments` has levels `"FALSE"` and `"TRUE"`; all rows describe the same module run. It is `"TRUE"` only after the requested database retrieval succeeds, including when that query returns zero historical records. It is `"FALSE"` when retrieval was not requested. A failed retrieval aborts processing. The flag is newly assigned on every run.

The RDS also carries an `inspiired2.siteRebuild` attribute containing a version, the retrieval status, the final fragment-row count, and the processed sample/genome groups captured before filtering. This keeps groups with zero surviving fragments identifiable when other groups remain. Pass the complete RDS directly to `buildSites`; do not manufacture the flag or subset the result before a database rebuild. Existing globally empty-result errors remain failures and do not trigger a sites-table replacement.

```bash
inspiired2 buildStdFragments --outputDir out --inputData out/buildFragments.rds
```

Processing follows this order:

1. **Standardize integration coordinates.** Combine support across samples and replicates within each trial/subject/reference-genome/mode/chromosome/strand group, then map nearby coordinates to supported local maxima.
2. **Standardize shearing breakpoints.** Process each standardized integration site within its sample replicate. Sites with only one distinct read ID or one distinct breakpoint retain their breakpoint coordinates.
3. **Resolve candidate placements.** If all candidates for a read share one integration position, keep the shortest fragment. Otherwise, rescue the read only when exactly one of its candidate positions has uniquely mapped support within the same trial, subject, reference genome, and mode. The shortest fragment is chosen if several candidates remain at that one supported position.
4. **Summarize unresolved multi-hits.** Build connected networks of ambiguous reads and candidate sites. For each network, summarize distinct read IDs, UMI labels, standardized fragment lengths, and CD-HIT-EST adrift-sequence families. Also report read, fragment-length, and sequence-family counts for each candidate position. These records are saved separately and excluded from the main fragment output. Optionally examine weak connections with `--multiHitMinConnectionReads`; subgroup results are written to a supplementary report while original parent summaries are retained.
5. **Filter competing anchor clusters.** Cluster genomic anchor prefixes, compare fragment and read-record support for competing positions, and keep a position only when a dominance criterion succeeds. Otherwise, remove all competing records in that sequence cluster.
6. **Consolidate UMIs and fragments.** Optionally reassign UMI labels to dominant labels within each standardized fragment, combine records with the same fragment identity, sum `nReads`, choose a representative leader, and apply the minimum-read filter.

The main fragment analysis requires at least one uniquely mapped integration position. With the updated multi-hit reporting code, an all-multi-hit input reaches the report-writing stage before the existing no-unique-position error; it does not produce the main standardized-fragment result or a completion marker. Reference chromosome names must not contain `+` or `-`, because those characters delimit the strand in `posid`.

**All command-line options**

| Option | Value type | Default | Explanation |
|---|---|---|---|
| `--outputDir` | path | **Required** | Directory for this module's result files, log, parameter record, and completion marker. Create it before starting the workflow. |
| `--inputData` | path | **Required** | Path to a candidate-fragment RDS table from buildFragments or a compatible table retrieved with pullDBrecords. |
| `--threads` | integer | `30` | Thread count passed to CD-HIT-EST for multi-hit and anchor-read clustering, and to data.table. The launcher default is 30; direct execution of the module script defaults to 50. Coordinate-standardization loops are sequential. |
| `--fileTag` | string | `buildStdFragments` | Output filename prefix. For example, run1 produces run1.rds, run1.log, run1.yml, and run1.done, plus any module-specific audit files. |
| `--ramDiskPath` | path | `/dev/shm` | Parent directory for a unique temporary working directory. If this path is not writable, shared initialization uses the output directory. Selecting a path does not allocate RAM or change its capacity. |
| `--disableBreakPointPosStd` | flag | `FALSE` | Keep the original shearing-side coordinates instead of standardizing nearby breakpoints. Integration-side standardization is controlled separately. |
| `--disableIntSitePosStd` | flag | `FALSE` | Keep the original integration-side coordinates instead of standardizing nearby integration positions. Breakpoint standardization is controlled separately. |
| `--disableAnchorReadClusteringFilter` | flag | `FALSE` | Skip the anchor-sequence clustering filter that removes competing positions without clear support. The anchor-cluster decision file is not produced, and anchorReadCluster is set to NA. |
| `--anchorReadClusterLen` | integer | `30` | Number of bases from the beginning of each genomic anchor sequence used for CD-HIT-EST clustering. These sequences have already had their vector leaders removed. |
| `--anchorReadClusterGrouping` | string | `sample` | Scope for clustering anchor sequences: sample, subject, or trial. Sample groups use trial/subject/sample; subject groups use trial/subject; trial groups use trial. Reference genome and detection mode remain separate in all cases. |
| `--anchorReadClusterMinAbundDiff` | integer | `5` | Minimum difference in distinct fragment-coordinate pairs between the two highest-ranked support rows to select a position in a competing anchor cluster. The default requires an advantage of at least five fragments. |
| `--anchorReadClusterMinReadMult` | integer | `5` | Alternative read-record dominance ratio used if the fragment-count rule fails. The top record count must be at least this multiple of the runner-up. Counts are input records, not summed nReads. |
| `--minReadsPerFrag` | integer | `1` | Minimum total read support for a final standardized fragment, inclusive. Unlike the dominance tests, this threshold uses the sum of nReads across retained records for the fragment. |
| `--intSite_sp_window` | integer | `8` | Maximum distance, in bases on either side of an observed integration coordinate, searched for candidate local maxima. Candidates at the boundary are included. Also sets the numerator of the Gaussian width calculation. |
| `--intSite_sp_local_radius` | integer | `4` | Radius, in bases, for deciding whether an integration coordinate is a local maximum of aggregated read support. A coordinate qualifies when its count is at least every count within this inclusive radius; tied maxima qualify. |
| `--intSite_sp_sd_shrink` | number | `4` | Positive divisor used to set the integration-position Gaussian width: sigma = intSite_sp_window / intSite_sp_sd_shrink. The defaults give sigma = 2 bases. Larger values penalize distance more strongly; smaller values let more distant high-support candidates compete more strongly. |
| `--breakPoint_sp_window` | integer | `5` | Maximum distance, in bases on either side of an observed shearing breakpoint, searched for candidate local maxima. Candidates at the boundary are included. Also sets the numerator of the breakpoint Gaussian width. |
| `--breakPoint_sp_local_radius` | integer | `2` | Radius, in bases, used to identify local maxima of read support among shearing breakpoints at the same standardized integration site and sample replicate. Tied maxima qualify. |
| `--breakPoint_sp_sd_shrink` | number | `4` | Positive divisor used to set the breakpoint Gaussian width: sigma = breakPoint_sp_window / breakPoint_sp_sd_shrink. The defaults give sigma = 1.25 bases. Larger values favor nearer candidates more strongly. |
| `--multiHitclusteringParams` | string | `-c 0.87 -d 0 -M 0 -g 0 -r 0 -n 5 -G 1 -gap -5 -gap-ext -1 -aS 0.93` | Quoted CD-HIT-EST arguments used to cluster linker-adjacent adrift segments separately within each unresolved multi-hit network. Changes the sequence-based shearing-diversity summaries, not the unique-position rescue rule. The complete default is shown here. |
| `--multiHitclusteringNTlen` | integer | `30` | Positive number of bases taken from the beginning of each genomic adrift sequence for multi-hit clustering. The module stops if an unresolved multi-hit read is missing its adrift sequence or is shorter than this length. |
| `--multiHitMinConnectionReads` | integer | `1` | Positive integer controlling optional network splitting. When greater than one, identify supported groups connected by fewer than this many distinct retained read IDs and write a supplementary split report. Each accepted cut must leave at least two components with at least two positions and two remaining read IDs each. Default 1 disables splitting; original parent reports are always retained. |
| `--multiHitMaxSplitCandidates` | integer | `100000` | Positive limit on candidate read-cut sets evaluated per original parent, including recursive splits. Higher connection thresholds can require expensive searches. Exceeding the limit stops with an error instead of returning an incomplete split report or a completion marker. |
| `--anchorReadClusterParams` | string | `-c 0.87 -d 0 -M 0 -g 0 -r 0 -n 5 -G 1 -gap -5 -gap-ext -2 -aS 0.93 -aL 0.93` | Quoted CD-HIT-EST arguments used to cluster genomic anchor-read prefixes for the competing-position filter. Changes which sequences are compared together before the fragment-count and read-record dominance rules are applied. |
| `--saveMultiHitClusteringDetails` | flag | `FALSE` | Write a gzipped TSV containing per-read CD-HIT assignments for each original multi-hit parent, including the tested segment, sequence-cluster ID, representative flag, and cluster size. Independent of optional splitting; not required to produce the split report. |
| `--disableDominantUMIs` | flag | `FALSE` | Retain the original captured UMI labels through fragment summarization instead of consolidating them to dominant labels. This does not restore UMIs discarded during demultiplexing and does not disable fragment collapsing. |
| `--UMIprocessingMinSortReads` | integer | `10` | Minimum number of distinct input read IDs within a standardized fragment needed to consider retaining several dominant UMIs. Below this threshold, all records receive the most frequent UMI. Uses retained read IDs, not summed nReads. |
| `--UMIprocessingMinPercentTotal` | number | `20` | Minimum percentage of input records within a standardized fragment carrying a UMI for it to qualify as dominant. Uses record frequency, not summed nReads. Multiple qualifying UMIs can be retained only when the minimum-read-ID threshold is also met. |
| `--help` | flag | — | Print this module's command-line help and exit. |
| `-h` | flag | — | Short form of the module help option. |


**Anchor-cluster decisions**

Clustering scope can be expanded from sample to subject or trial, but the support table inside each competing sequence cluster is still summarized by trial, subject, sample, reference genome, mode, and position. The module first compares the two strongest support rows by distinct fragment-coordinate count. If the configured difference is not reached, it compares the two strongest rows by input-record count. When a position wins, records at that position are retained across the cluster; records at the other positions are removed. With a broader scope, the competing support rows can therefore come from different samples.

The read-record comparison uses `n()`, so a collapsed input record counts once even when its `nReads` value is large. The final minimum-read filter instead sums `nReads`. These settings control different kinds of evidence.

**Dominant-UMI processing**

UMI labels are temporarily excluded from the coordinate-standardization and fragment-identity keys, while their original values are retained separately. Dominance is evaluated within each resulting standardized fragment in a sample replicate. If only one UMI is present, it is retained. If the distinct-read-ID count is below the sorting threshold, every record is assigned the most frequent UMI. At or above the threshold, labels meeting the configured record-frequency percentage can remain; if none or only one qualifies, the most frequent label is used for all records. When several labels qualify, the code redistributes record assignments among those labels after spreading the excluded percentage equally across them.

This step changes UMI labels; it does not discard the fragment's read records. The final fragment retains its unique processed UMI labels as a list. With the default demultiplexing settings, every record has the same placeholder and these controls cannot recover biological UMI diversity.

**Additional outputs**

| Default filename | Contents and condition |
|---|---|
| `buildStdFragments_multiHitFrags.rds` | Candidate fragment records for reads still mapping to multiple positions after rescue. Written even when no unresolved records remain. |
| `buildStdFragments_multiHitClusters.rds` | Core 16-column parent summary, grouped by trial, subject, sample, mode, and reference genome. Includes candidate positions, distinct read-ID and UMI-label counts, separate adrift-sequence-family and standardized-fragment-length totals, and per-position count vectors. Splitting does not change its rows, counts, or schema. |
| `buildStdFragments_multiHitSplits.rds` | Supplementary R list containing settings, subgroup summaries, read and position assignments, cut history, and per-parent statistics. Written only when `--multiHitMinConnectionReads > 1`, including when no eligible cuts are found. If there are no parent clusters, its tables are empty with their types preserved. |
| `buildStdFragments_anchorReadClusters.rds` | Support and selection decisions for anchor-sequence clusters with competing positions. Written when the anchor filter is enabled. |
| `buildStdFragments_multiHitClusterAssignments.tsv.gz` | Per-read adrift-sequence cluster assignments. Written only when detailed multi-hit output is enabled. |

In the updated multi-hit summaries, `totalReads` counts distinct retained read IDs, `totalAdriftReadClusters` counts parent CD-HIT-EST families, and `totalFragments` counts distinct standardized fragment lengths. The list-columns `reads`, `adriftReadClusters`, and `fragments` contain per-position counts in the same order as `posids`. These are separate from the main site table's `sonicLengths` and summed read-pair totals. Placeholder UMIs can appear as a count of one in these diagnostic summaries; that is not evidence for a biological UMI.

Both new split options are accepted by the updated launcher and direct module script. For example, add `--multiHitMinConnectionReads 2` to examine one-read connections. The core parent report and parent database summaries remain unchanged; proposed subgroup results appear only in the supplementary RDS file. For network construction, splitting behavior, and complete object schemas, see [Working with multi-hit clusters in `buildStdFragments`](#working-with-multi-hit-clusters-in-buildstdfragments).

Sources: [modules/buildStdFragments.R](modules/buildStdFragments.R), [lib/buildStdFragments.R](lib/buildStdFragments.R).

<br>

### buildSites: assemble integration sites and calculate abundance

`buildSites` combines standardized fragments into sample-level integration-site records, summarizes replicate support, and calculates abundance using distinct fragment lengths. It can combine complementary U3/U5 evidence and convert detected junction coordinates to the pipeline's integration-site coordinate/orientation convention.

**Input:** `buildStdFragments.rds`. Without database options, older files lacking pull provenance remain supported. With database options, the input must carry successful archived-fragment retrieval provenance and its complete processed-group manifest.

**Output:** `buildSites.rds`, containing site identifiers, detection modes, sample and replicate abundance measures, representative leaders, and preparation metadata. When fragment provenance validates, the output also retains `pullSubjectFragments` and a version-2 `inspiired2.siteRebuild` attribute containing the site-row count and complete processed-group list. This metadata is emitted even without database options so a later annotation module can perform the full database replacement.

```bash
inspiired2 buildSites --outputDir out --inputData out/buildStdFragments.rds
```

For dual detection, U3 and U5 sites must be on opposite strands of the same chromosome and within the search radius, in the same trial, subject, sample, and reference genome. A pair is merged only if each site has exactly one candidate partner. Ambiguous pairings remain separate. Accepted pairs receive mode `dual detect`, both U3/U5 leaders separated by `/`, and a shared corrected position.

For the usual unmerged U3/U5 detections, coordinate correction adds the configured distance on the positive fragment strand and subtracts it on the negative fragment strand. U3 signs in `posid` are then reversed to represent vector orientation; U5 signs are retained. Accepted dual detections perform their own correction during merging. Fragment lengths are calculated from the standardized genomic fragment coordinates before this reporting correction.

**All command-line options**

| Option | Value type | Default | Explanation |
|---|---|---|---|
| `--outputDir` | path | **Required** | Directory for this module's result files, log, parameter record, and completion marker. Create it before starting the workflow. |
| `--inputData` | path | **Required** | Path to the standardized-fragment RDS output from buildStdFragments. |
| `--threads` | integer | `50` | Sets the data.table thread count through shared initialization. Site-assembly loops are currently sequential, and leader clustering explicitly runs CD-HIT-EST with one thread. |
| `--fileTag` | string | `buildSites` | Output filename prefix. For example, run1 produces run1.rds, run1.log, run1.yml, and run1.done, plus any module-specific audit files. |
| `--ramDiskPath` | path | `/dev/shm` | Parent directory for a unique temporary working directory. If this path is not writable, shared initialization uses the output directory. Selecting a path does not allocate RAM or change its capacity. |
| `--disableDualDetect` | flag | `FALSE` | Keep U3 and U5 detections separate instead of combining reciprocal, unambiguous pairs. This does not by itself disable coordinate or orientation correction of the separate detections. |
| `--disableOrientationCorrection` | flag | `FALSE` | Skip the later coordinate-shift and vector-orientation correction for unmerged detections. Accepted dual detections still undergo the correction performed inside their own merging step. |
| `--dualDetectWidth` | integer | `6` | Non-negative search radius, in bases, around each U3 position for opposite-strand U5 positions on the same chromosome. Both endpoints of the search interval are included. Used only when dual detection is enabled and both modes are present. |
| `--integraseCorrectionDist` | integer | `2` | Coordinate shift, in bases, used to account for genomic target-site duplication: add it to positive-fragment positions and subtract it from negative-fragment positions before assigning vector orientation. Also applies inside accepted dual-detection pairs. Set 0 to omit the coordinate shift while keeping orientation handling. |
| `--sumSonicBreaksWithin` | string | `replicates` | Choose replicates or samples. With replicates, count distinct fragment lengths in each replicate and sum those counts. With samples, count each distinct length once across the whole sample for that site. |
| `--leadSeqClusteringParms` | string | `-c 0.90 -n 5 -G 0 -aS 0.95 -gap -2 -gap-ext -1 -d 0 -M 0` | Quoted CD-HIT-EST arguments used to count clusters among unique fragment-level representative leader sequences in repLeaderSeqClusters. In this implementation, these arguments do not choose repLeaderSeq; that sequence is selected separately by distinct-length support, then read support. The spelling Parms is required. |
| `--dbConfigFile` | path | `none` | Database credential file; supply with --dbConfigID to enable complete sample/genome replacement after provenance validation. |
| `--dbConfigID` | string | `none` | Credential block in --dbConfigFile. Omit both database options for file-only annotation or site assembly. |
| `--help` | flag | — | Print this module's command-line help and exit. |
| `-h` | flag | — | Short form of the module help option. |

<br>

**Abundance and leader summaries**

For each site, `repLeaderSeq` is the fragment-level leader supported by the most distinct fragment lengths; total reads break a tie. `repLeaderSeqClusters` is calculated separately by clustering the unique fragment-level leader sequences. Changing leader-clustering settings therefore changes the cluster-count diagnostic, not the rule for choosing the representative leader.

| Output field | Meaning |
|---|---|
| `posid` | Chromosome, orientation sign, and integration coordinate, such as `chr1+123456`. Interpret together with `refGenome`. |
| `mode` | Detection mode, including `dual detect` for accepted combined U3/U5 detections. |
| `pullSubjectFragments` | When present on the input, the producer's uniform factor flag is retained in the site output and subsequent annotation chain. Database writes require TRUE for every row together with valid rebuild metadata. |
| `sonicLengths` | Distinct standardized fragment lengths counted under the selected replicate-level or sample-level rule. |
| `reads` | Sum of fragment `reads`, preserving the original read-pair counts carried through duplicate collapsing. |
| `UMIs` | Number of distinct processed UMI labels across the site's fragments. Set to `NA` when all input UMI labels are the default placeholder. |
| `nRepsObs` | Number of replicates with supporting reads; explicitly reported as `NA` for dual detections in this version. |
| `percentSampleRelAbund` | Site `sonicLengths` divided by the sum across its trial/subject/sample/reference-genome group, multiplied by 100 and rounded to two decimal places. The denominator includes all detection modes present in that group. |
| `repLeaderSeq` | Representative leader sequence; accepted dual detections carry both selected U3/U5 leaders separated by `/`. |
| `repLeaderSeqClusters` | Number of CD-HIT-EST clusters among unique fragment-level representative leaders. |
| `leaderSeqHMM` | Distinct contributing HMM names, joined with semicolons when several are present. |
| `vectorFastaFile` | Distinct contributing vector FASTA names, joined with semicolons when several are present. |
| `rep<N>-sonicLengths` | Distinct fragment lengths in replicate N. These per-replicate fields remain available with either sample-summary counting rule. |
| `rep<N>-reads` | Total supporting read pairs in replicate N. |
| `rep<N>-UMIs` | Distinct processed UMI labels in replicate N, or `NA` when UMIs were not captured. |
| `rep<N>-repLeaderSeq` | Representative leader for replicate N, chosen by distinct-length support and then read support. |

For example, lengths `{100, 120}` in replicate 1 and `{100, 140, 160}` in replicate 2 produce `sonicLengths = 5` with the default `replicates` rule, and `sonicLengths = 4` with the `samples` rule. These counts measure recovered shearing diversity. Relative abundance is a proportion of recovered site evidence, not a direct cell-fraction measurement.

To keep both raw junction positions and their original strand signs, disable both dual detection and orientation correction. Disabling orientation correction alone does not suppress the corrections inside an accepted dual-detection pair. Set the correction distance to suit the integration system being studied.

Source: [modules/buildSites.R](modules/buildSites.R).

<br>

### nearestGenes: annotate gene, exon, and nearest-gene context

`nearestGenes` identifies gene and exon overlap at each integration coordinate and finds the nearest annotated gene interval. It preserves the input site records and adds annotations matched by reference genome and `posid`.

**Inputs:** a site table, normally `buildSites.rds`, plus `data/genomeAnnotations/<refGenome>.TUs.rds` and `<refGenome>.exons.rds` for each reference genome.

**Output:** `nearestGenes.rds`.

```bash
inspiired2 nearestGenes --outputDir out --inputData out/buildSites.rds
```

The module processes each reference genome independently and ignores strand for overlap and nearest-neighbor searches. Tied nearest genes are retained as comma-separated annotations. There are no distance-threshold or strand-filter switches in this module.

| Option | Value type | Default | Explanation |
|---|---|---|---|
| `--outputDir` | path | **Required** | Directory for this module's result files, log, parameter record, and completion marker. Create it before starting the workflow. |
| `--inputData` | path | **Required** | Path to an integration-site RDS table, normally the output of buildSites. |
| `--threads` | integer | `50` | Sets the data.table thread count through shared initialization. The current reference-genome and site-annotation loops are sequential. |
| `--fileTag` | string | `nearestGenes` | Output filename prefix. For example, run1 produces run1.rds, run1.log, run1.yml, and run1.done, plus any module-specific audit files. |
| `--ramDiskPath` | path | `/dev/shm` | Parent directory for a unique temporary working directory. If this path is not writable, shared initialization uses the output directory. Selecting a path does not allocate RAM or change its capacity. |
| `--dbConfigFile` | path | `none` | Database credential file; supply with --dbConfigID to enable complete sample/genome replacement after provenance validation. |
| `--dbConfigID` | string | `none` | Credential block in --dbConfigFile. Omit both database options for file-only annotation or site assembly. |
| `--help` | flag | — | Print this module's command-line help and exit. |
| `-h` | flag | — | Short form of the module help option. |

| Added field | Meaning |
|---|---|
| `inGene` | Whether the integration coordinate overlaps a transcription-unit interval. |
| `inExon` | Whether it overlaps an exon interval. |
| `nearestGene` | Name or names of the nearest annotated genes. |
| `nearestGeneDist` | Distance in bases to the nearest transcription-unit interval: 0 within a gene and 1 immediately outside its boundary. The code adds one to the GenomicRanges interval-gap distance for non-overlapping sites. |
| `nearestGeneStrand` | Strand or strands of the nearest gene annotations. |
| `beforeNearestGene` | Whether the integration coordinate is lower than the smallest start coordinate among the tied nearest gene intervals. |

Distance is measured to the gene interval, not specifically to the transcription start site. `beforeNearestGene` describes genomic coordinate order; it does not by itself mean transcriptionally upstream. If there is no nearest annotation on the site's reference sequence, nearest-gene fields remain missing. The module verifies that the annotation join preserves the input row count.

**Database output:** Supply both `--dbConfigFile` and `--dbConfigID` to replace all modes in each processed `trial / subject / sample / refGenome` group. The module requires every `pullSubjectFragments` value to be TRUE and a valid version-2 site rebuild manifest from the updated `buildSites` or a subsequent annotation module. Validation occurs before connecting. The full processed-group list and retrieval flag are retained in the output RDS, including when no database write is requested. Without database options, legacy site tables remain supported.

Source: [modules/nearestGenes.R](modules/nearestGenes.R).

<br>

### annotateRepeats: annotate overlapping repetitive elements

`annotateRepeats` adds repeat annotations at each integration coordinate using a precomputed RepeatMasker-derived table. Existing site and gene annotations are retained.

**Inputs:** normally `nearestGenes.rds`, plus `data/genomeAnnotations/<refGenome>.repeatTable.gz` for each reference genome. A site table directly from `buildSites` can also be used if gene annotations are not needed.

**Output:** `annotateRepeats.rds`, the final annotated site table in the standard workflow.

```bash
inspiired2 annotateRepeats --outputDir out --inputData out/nearestGenes.rds
```

The module reads the existing repeat intervals and tests overlap at the integration coordinate, ignoring strand. It does not run RepeatMasker. Repeat-table `C` strand values are converted to `-`; rows without a recognized `+` or `-` strand are excluded from the annotation resource before overlap testing.

**All command-line options**

| Option | Value type | Default | Explanation |
|---|---|---|---|
| `--outputDir` | path | **Required** | Directory for this module's result files, log, parameter record, and completion marker. Create it before starting the workflow. |
| `--inputData` | path | **Required** | Path to an integration-site RDS table, normally the output of nearestGenes. The buildSites output can also be used. |
| `--threads` | integer | `50` | Sets the data.table thread count through shared initialization. The current reference-genome and repeat-annotation loops are sequential. |
| `--fileTag` | string | `annotateRepeats` | Output filename prefix. For example, run1 produces run1.rds, run1.log, run1.yml, and run1.done, plus any module-specific audit files. |
| `--ramDiskPath` | path | `/dev/shm` | Parent directory for a unique temporary working directory. If this path is not writable, shared initialization uses the output directory. Selecting a path does not allocate RAM or change its capacity. |
| `--dbConfigFile` | path | `none` | Database credential file; supply with --dbConfigID to enable complete sample/genome replacement after provenance validation. |
| `--dbConfigID` | string | `none` | Credential block in --dbConfigFile. Omit both database options for file-only annotation or site assembly. |
| `--help` | flag | — | Print this module's command-line help and exit. |
| `-h` | flag | — | Short form of the module help option. |

| Added field | Meaning |
|---|---|
| `repeat_name` | Name or names of repetitive elements overlapping the integration coordinate. |
| `repeat_class` | Corresponding repeat class or classes from the annotation table. |

Multiple overlapping annotations are combined into comma-separated values after removing duplicate name/class pairs. Sites with no overlapping repeat receive `NA`. The module verifies that the annotation join preserves the input row count. There are no repeat-class selection or overlap-radius switches.

**Database output:** Supply both `--dbConfigFile` and `--dbConfigID` to replace all modes in each processed `trial / subject / sample / refGenome` group. The module requires every `pullSubjectFragments` value to be TRUE and a valid version-2 site rebuild manifest from the updated `buildSites` or a subsequent annotation module. Validation occurs before connecting. The full processed-group list and retrieval flag are retained in the output RDS, including when no database write is requested. Without database options, legacy site tables remain supported.

Source: [modules/annotateRepeats.R](modules/annotateRepeats.R).

<br>

## Working with CD-HIT-EST parameter strings

Three core modules pass a quoted parameter string to CD-HIT-EST. Their complete default strings appear in their module tables. Each supplied string replaces that option's entire default string; it is not a partial override. The key settings represented in those defaults are:

| CD-HIT option | Multi-hit default (prepReads) | Anchor-cluster default (prepReads) | Leader-cluster default (buildSites) | Meaning |
|---|---|---|---|---|
| `-c` | `0.87` | `0.87` | `0.90` | Sequence identity threshold, expressed as a fraction. |
| `-d` | `0` | `0` | `0` | Retain sequence identifiers rather than truncating them to a fixed description length in cluster output. |
| `-M` | `0` | `0` | `0` | CD-HIT memory limit in MB; 0 requests no limit from this setting. |
| `-g` | `0` | `0` | Not supplied | Greedy clustering mode; 0 assigns a sequence to the first acceptable cluster rather than searching for the best acceptable cluster. |
| `-r` | `0` | `0` | Not supplied | Reverse-complement comparison control; 0 restricts matching to the same sequence orientation. |
| `-n` | `5` | `5` | `5` | Word length used by the sequence-comparison filter. |
| `-G` | `1` | `1` | `0` | Identity definition: 1 uses global identity relative to the shorter sequence length; 0 uses identity over the alignment. |
| `-gap` | `-5` | `-5` | `-2` | Gap-opening score used in sequence alignment. |
| `-gap-ext` | `-1` | `-2` | `-1` | Gap-extension score used in sequence alignment. |
| `-aS` | `0.93` | `0.93` | `0.95` | Minimum fraction of the shorter sequence covered by the alignment. |
| `-aL` | Not supplied | `0.93` | Not supplied | Minimum fraction of the longer sequence covered by the alignment. |

“Not supplied” means the installed CD-HIT-EST default applies; INSPIIRED2 does not set that argument for that operation. The pipeline supplies the following execution arguments itself:

| CD-HIT option | Pipeline-controlled value | Meaning |
|---|---|---|
| `-T` | Module thread count in `buildStdFragments`; `1` in `buildSites` | Number of CD-HIT-EST threads. |
| `-i` | Temporary FASTA path | Input sequences prepared for this clustering operation. |
| `-o` | Temporary output prefix | CD-HIT sequence and cluster-assignment output location. |

Keep those pipeline-controlled arguments out of custom parameter strings. For example, changing anchor clustering to 90% identity while preserving the other explicitly configured settings requires a complete string:

```bash
inspiired2 buildStdFragments --outputDir out  --inputData out/buildFragments.rds \
  --anchorReadClusterParams '-c 0.90 -d 0 -M 0 -g 0 -r 0 -n 5 -G 1 -gap -5 -gap-ext -2 -aS 0.93 -aL 0.93'
```

The pass-through interface can accept other arguments supported by the installed CD-HIT-EST version. Those external-tool options are not separate INSPIIRED2 command-line flags.

<br>

## Calling module scripts directly

The standard launcher locates the installation and supplies its path to the selected R module automatically. Direct execution of any core script additionally requires this option:

| Option | Value type | Default | Explanation |
|---|---|---|---|
| `--softwareRoot` | path | **Required for direct script calls** | INSPIIRED2 installation directory containing `lib`, `data`, `modules`, and `VERSION`. Accepted by all eight module scripts. The `inspiired2 <module>` launcher supplies it internally and does not expose it as a public option. |

For example:

```bash
Rscript --vanilla /opt/INSPIIRED2/modules/buildStdFragments.R \
  --softwareRoot /opt/INSPIIRED2  \
  --outputDir out \
  --inputData out/buildFragments.rds 
```

<br>

## Working with position standardization in `buildStdFragments`

### Standardizing positions with `buildStdFragments`

Reads from the same DNA boundary can align a few bases apart. `buildStdFragments` can bring these nearby positions together, using read support and distance to decide where to place them. This helps avoid counting small alignment differences as separate integration sites or separate shearing events.

The module standardizes two kinds of positions:

- **Integration positions:** where vector DNA meets genomic DNA. Combining nearby positions can reduce the number of separately reported sites.
- **Shearing breakpoints:** where the genomic DNA fragment ends. Combining nearby breakpoints can reduce the number of distinct fragment lengths used to estimate a site's abundance.

Both steps are enabled by default. Each has three controls: how far a position can move, how broadly nearby read support is compared, and how strongly distance influences the choice. The goal is to combine small coordinate differences while preserving genuinely distinct nearby events.

#### Options and defaults

The `intSite` options control integration positions. The `breakPoint` options control shearing endpoints. Each option applies only to its corresponding step.

| Option | Default | What changing it does |
|---|---|---|
| `--intSite_sp_window` | `8` | Maximum integration-position shift, in bases. Increase it to allow more distant positions to be combined; decrease it to limit how far positions can move. |
| `--intSite_sp_local_radius` | `4` | Distance, in bases, over which integration positions are compared for local read support. Larger values favor fewer, stronger positions; smaller values can help preserve nearby positions as separate sites. |
| `--intSite_sp_sd_shrink` | `4` | Strength of the preference for nearby integration positions. Higher values give distance more importance; lower values give farther positions with strong read support more influence. |
| `--breakPoint_sp_window` | `5` | Maximum shearing-breakpoint shift, in bases. Increase it to allow more widely separated endpoints to be combined; decrease it to preserve finer differences in fragment length. |
| `--breakPoint_sp_local_radius` | `2` | Distance, in bases, over which shearing endpoints are compared for local read support. Larger values favor fewer, stronger endpoints; smaller values can help preserve nearby endpoints separately. |
| `--breakPoint_sp_sd_shrink` | `4` | Strength of the preference for nearby shearing endpoints. Higher values give distance more importance; lower values give farther endpoints with strong read support more influence. |

A window of `8` allows movement up to eight bases in either direction. Positions inside that distance are not automatically combined: their read support and the other settings also matter. Increasing a window also gives more influence to farther positions when the other settings are unchanged.

Integration-position standardization can use support across samples and replicates from the same subject. Breakpoint standardization is performed separately for each site within each sample replicate.

#### Examples of how settings affect results

These examples use small, hypothetical datasets. The same setting can have different effects when the spacing or read support differs.

**1. A smaller window limits coordinate changes.**

Suppose integration positions 1000, 1003, and 1006 have 100, 10, and 5 supporting reads, respectively. Leave the other integration-position options at their defaults.

| Setting | Result |
|---|---|
| `--intSite_sp_window 8` | All three positions are combined at 1000. |
| `--intSite_sp_window 4` | Position 1003 moves to 1000. Position 1006 remains separate because 1000 is too far away. |

Reducing the window can help protect nearby sites from being combined, but it can also leave small alignment differences unresolved.

**2. A smaller local radius can preserve two nearby supported positions.**

Suppose position 1000 has 100 reads and position 1003 has 60 reads. Leave the window and distance-preference options at their defaults.

| Setting | Result |
|---|---|
| `--intSite_sp_local_radius 4` | Both positions are combined at 1000. |
| `--intSite_sp_local_radius 2` | Positions 1000 and 1003 remain separate. |

With the larger radius, the stronger position takes precedence over its nearby neighbor. With the smaller radius, both positions can retain their own support. A smaller radius can also preserve unwanted coordinate variation, so retaining more positions is not necessarily more accurate.

**3. A larger `sd_shrink` value favors nearby positions more strongly.**

Use the same two positions from the previous example, with `--intSite_sp_window 8` and `--intSite_sp_local_radius 2`.

| Setting | Result |
|---|---|
| `--intSite_sp_sd_shrink 2` | The stronger position at 1000 attracts the reads at 1003, combining the positions. |
| `--intSite_sp_sd_shrink 4` | The positions remain separate. |
| `--intSite_sp_sd_shrink 8` | The positions remain separate, with an even stronger preference for nearby positions. |

Increasing this setting does not guarantee that positions will stay separate. For example, changing the local radius back to `4` combines these two positions even with `--intSite_sp_sd_shrink 8`. The three options work together.

**4. Breakpoint settings can change the abundance estimate.**

Suppose one site in one replicate is supported by fragment lengths of 101, 103, and 111 bases, with 100, 5, and 20 reads, respectively. Leave the other breakpoint options at their defaults.

| Setting | Result |
|---|---|
| `--breakPoint_sp_window 5` | The weakly supported 103-base fragment is standardized to 101 bases, leaving two distinct lengths. |
| `--breakPoint_sp_window 1` | All three lengths remain distinct. |

In this example, standardization preserves the 125 supporting reads but changes the number of distinct lengths from three to two. If the fragments pass the remaining filters, this changes the site's `sonicLengths` count and can affect its relative abundance. Combining genuine shearing endpoints would underestimate fragment diversity; leaving alignment variation unresolved could overestimate it.

#### Trying different settings

Start with the defaults and compare changes using the same `buildFragments` input. For example, this command limits integration-position shifts to four bases and gives more preference to retaining nearby supported positions separately:

```bash
inspiired2 buildStdFragments \
  --inputData out/buildFragments.rds \
  --outputDir out \
  --fileTag std_local \
  --intSite_sp_window 4 \
  --intSite_sp_local_radius 2 \
  --intSite_sp_sd_shrink 8
```

The breakpoint settings remain at their defaults. Use a different output prefix for each comparison, then inspect the resulting site positions and fragment-length counts. These example settings illustrate the controls; the most suitable values depend on the data.

#### Turning standardization off

| Option | Default | Effect when supplied |
|---|---|---|
| `--disableIntSitePosStd` | `FALSE` | Keep the input integration coordinates during this step. |
| `--disableBreakPointPosStd` | `FALSE` | Keep the input shearing-breakpoint coordinates during this step. |

Supply either flag by itself to skip that step. Use these flags to disable standardization instead of setting the window or `sd_shrink` values to zero. The module's other processing and filtering steps still run.

Source: [buildStdFragments module](modules/buildStdFragments.R) and [command-line options](inspiired2.R).

<br>

## Working with multi-hit clusters in `buildStdFragments`

Multi-hit clusters highlight potentially abundant clones whose integration positions cannot be resolved uniquely. Their candidate positions, read support, genomic fragment lengths, and adrift-sequence families provide complementary evidence for downstream investigation. A cluster is an unresolved signal, not a confirmed single integration or an exact cell count.

### How the networks are built

The module uses `igraph` to build an undirected bipartite network with read IDs and candidate position IDs as its two vertex types. Each unique read-to-position assignment forms an edge. Connected components define the original, or parent, clusters. Networks are constructed separately for each combination of `trial`, `subject`, `sample`, `mode`, and `refGenome`; technical replicates sharing these fields are pooled. Only unresolved reads with more than one distinct candidate position enter these networks after coordinate standardization and multi-hit rescue. Repeated alignment rows do not create additional edges. A shared read can connect candidate positions on distant parts of a chromosome or on different chromosomes. With splitting disabled, even one connecting read keeps the affected subnetworks in the same parent component.

CD-HIT-EST clusters the linker-adjacent genomic adrift segments within each parent network. The default segment length is 30 nucleotides, controlled by `--multiHitclusteringNTlen`. These sequence families describe shearing-end diversity independently of alignment-derived fragment lengths. Many candidate alignments can generate many fragment lengths while representing relatively few adrift-sequence families. Neither sequence clustering nor fragment-length similarity determines network connectivity. Per-position adrift counts use the parent CD-HIT family labels represented at that position; CD-HIT is not rerun separately for each position.

<br>

### Optional separation of loosely connected networks

**`--multiHitMinConnectionReads`** controls the optional split analysis. It accepts a positive integer and defaults to `1`, which disables splitting.

| Value | Eligible connection to separate |
| --- | --- |
| `1` (default) | Splitting disabled; retain the existing connected-component results. |
| `2` | A connection involving one distinct retained read ID. |
| `3` | A connection involving one or two distinct retained read IDs. |
| `n` | A connection involving fewer than `n` distinct retained read IDs. |

For example:

```bash
inspiired2 buildStdFragments \
  --inputData /path/to/buildFragments.rds \
  --outputDir /path/to/output \
  --multiHitMinConnectionReads 2
```

The algorithm identifies sets of reads whose removal disconnects the network. It counts distinct retained read IDs across the whole cut, not individual graph edges. One read mapping to many positions still counts once; duplicate alignment rows and the PCR multiplicity field `nReads` do not increase its weight. A cut involving exactly the threshold number of reads is not eligible.

Each accepted cut must leave at least two components with **at least two positions and two remaining read IDs each**. These support minimums are fixed in this update. Smaller additional components are retained as residuals. A dangling position alone does not trigger a split. Supported components are examined again for further eligible cuts. Cuts are considered in increasing read count, with deterministic ordering for ties. This yields candidate subdivisions under the selected rule, rather than an enumeration of every possible biological subdivision.

Connecting reads are retained as **bridge reads** in the supplementary report. They remain in the original parent cluster but are excluded from subgroup abundance counts. Positions supported only by those reads are retained as `bridge_only` positions.

**`--multiHitMaxSplitCandidates`** limits the number of candidate read-cut sets evaluated per original parent, including recursive splits. Its default is `100000`. Higher connection thresholds can require expensive searches; begin with `--multiHitMinConnectionReads 2`. Exhausting the search limit causes an error rather than an incomplete split report or a completion marker.

**Splitting adds a supplementary report. It does not replace parent rows or add columns to the saved core multi-hit cluster object.** Parent database summaries also remain unchanged; proposed subgroups are not uploaded as independent database clusters.

<br>

### Multi-hit output files

Files are written under `--outputDir`. The names below use the default `--fileTag buildStdFragments`; a custom file tag replaces that prefix.

| File | Contents |
| --- | --- |
| `buildStdFragments_multiHitFrags.rds` | Candidate fragment records remaining unresolved after rescue, including read IDs, candidate positions, coordinates, adrift sequences, and UMI labels. |
| `buildStdFragments_multiHitClusters.rds` | The core 16-column summary, with one row per original connected component. |
| `buildStdFragments_multiHitSplits.rds` | Supplementary R list of settings, subgroup summaries, assignments, cuts, and statistics. Written when `--multiHitMinConnectionReads > 1`. |
| `buildStdFragments_multiHitClusterAssignments.tsv.gz` | Per-read CD-HIT assignments within the original parents. Written when `--saveMultiHitClusteringDetails` is supplied. |

When split reporting is enabled, the supplementary file is written even if no eligible cuts are found. If there are no parent clusters, its tables are empty with their column types preserved. The module removes a stale split-report file when rerunning, including when splitting is disabled.

<br>

### Core multi-hit cluster data structure

`buildStdFragments_multiHitClusters.rds` contains a `data.table`/`data.frame` with these 16 columns, in order. A list-column contains one vector per cluster row.

| Column | Type | Description |
| --- | --- | --- |
| `trial` | Character | Trial ID. |
| `subject` | Character | Subject ID. |
| `sample` | Character | Sample ID. |
| `mode` | Character | Processing mode. |
| `refGenome` | Character | Reference genome. |
| `clusterID` | Character | Parent network ID, such as `MHC.1`. |
| `totalReads` | Integer | Number of distinct retained read IDs in the cluster. |
| `readIDs` | List of character vectors | Distinct read IDs included in the cluster. |
| `UMIs` | Integer | Number of distinct stored `real_UMI` labels among those reads. |
| `posids` | List of character vectors | Candidate position IDs, such as `chr6+33345271`. |
| `totalPosids` | Integer | Number of distinct candidate position IDs. |
| `totalAdriftReadClusters` | Integer | Number of CD-HIT-EST adrift-sequence families represented in the cluster. |
| `totalFragments` | Integer | Number of distinct standardized genomic fragment lengths across all candidate records in the cluster. |
| `adriftReadClusters` | List of integer vectors | Number of parent adrift-sequence families represented at each corresponding position. |
| `fragments` | List of integer vectors | Number of distinct standardized fragment lengths associated with each corresponding position. |
| `reads` | List of integer vectors | Number of distinct retained read IDs associated with each corresponding position. |

The vectors in `adriftReadClusters`, `fragments`, and `reads` match the length and order of the corresponding `posids` vector. The first count in each vector belongs to the first position ID, and so on. Counts can differ across positions. Reordering positions requires reordering all three count vectors together.

Fragment length is `fragEnd - fragStart + 1` after upstream coordinate standardization. `totalFragments` counts distinct length values, not unique coordinate pairs or independently observed molecules. It is calculated separately from `totalAdriftReadClusters`; matching values can occur but are not imposed by the code.

A read can support several candidate positions. Therefore, summing per-position `reads` can exceed `totalReads`; the same principle applies to fragment-length and adrift-family totals. Read counts use retained representative read IDs, not summed PCR duplicate multiplicities. UMI counts reflect stored labels, including any placeholders, and should not be treated as direct cell counts.

The updated schema uses `totalReads` for the former scalar read count and `reads` for the per-position count vector. `totalPosids` replaces `nodes`. Explicit adrift-family and fragment-length measures replace `clusterSonicLengths` and the nested `nodeSonicLengths` representation. Existing summaries must be regenerated from the underlying records to obtain the independent measurements.

<br>

### Supplementary split-report data structure

`buildStdFragments_multiHitSplits.rds` contains an R list with six named elements:

| Element | Structure | Description |
| --- | --- | --- |
| `settings` | Named list | Connection threshold, search limit, support minimums, and counting definitions. |
| `subclusters` | `data.table` | Final subgroup summaries and unsplit parent summaries. |
| `readAssignments` | `data.table` | Membership or bridge status for each retained parent read. |
| `positionAssignments` | `data.table` | Membership for every candidate parent position, including bridge-only positions. |
| `cuts` | `data.table` | Connecting reads and component relationships for each accepted cut. |
| `statistics` | `data.table` | Number of cuts, bridge reads, and candidate cuts evaluated for each parent. |

Every table includes `trial`, `subject`, `sample`, `mode`, `refGenome`, and `parentClusterID`. Use all six fields to identify a parent when joining tables. IDs such as `MHC.1` are local to their metadata group and are not permanent biological clone identifiers.

#### settings

The named settings are `minConnectionReads`, `maxCandidates`, `minPosids`, `minReads`, `readSupport`, and `adriftClusters`. The first two record the requested thresholds. `minPosids` and `minReads` are both `2L`. The last two are character descriptions recording distinct-read support without `nReads` weighting and the use of inherited parent CD-HIT assignments.

#### subclusters

This table contains the core summary fields above, plus `parentClusterID` and `status`. Unsplit parents retain their original `clusterID`. Split subgroup IDs have suffixes such as `MHC.1.S1` and `MHC.1.S2`.

| Status | Meaning |
| --- | --- |
| `unsplit` | No eligible cut was accepted for this parent. |
| `supported` | A resulting subgroup retains at least two positions and two nonbridging read IDs. |
| `residual` | A smaller component with retained reads was produced alongside supported subgroups. |

All subgroup counts use member reads only. CD-HIT is run once per original parent; subgroup adrift counts use the parent families represented by their members, without reclustering. A family can appear in more than one subgroup. Fragment-length, UMI-label, and adrift-family totals are therefore not additive across subgroups. For each parent, subgroup `totalReads` values plus its bridge-read count sum to the original `totalReads`.

Positions left without member reads appear in `positionAssignments` as `bridge_only`, rather than creating zero-read subgroup rows.

#### readAssignments

These fields accompany the shared metadata and `parentClusterID`:

| Field | Type | Description |
| --- | --- | --- |
| `readID` | Character | Retained read-pair identifier. |
| `subclusterID` | Character | Assigned subgroup; `NA` for bridge reads. |
| `role` | Character | `member` or `bridge`. |
| `cutID` | Character | Cut that removed a bridge read from connectivity; `NA` for member reads. |
| `cdhitClusterID` | Character | Original parent CD-HIT family label. |
| `posids` | List of character vectors | All original candidate positions for the read. |
| `candidateSubclusterIDs` | List of character vectors | Final subgroup IDs containing those positions; bridge-only positions have no subgroup ID. |

Every retained read appears exactly once within its parent. Bridge reads remain traceable even though they contribute to no subgroup abundance count.

#### positionAssignments

These fields accompany the shared metadata and `parentClusterID`:

| Field | Type | Description |
| --- | --- | --- |
| `posid` | Character | Original candidate position ID. |
| `subclusterID` | Character | Assigned subgroup; `NA` for bridge-only positions. |
| `role` | Character | `unsplit`, `supported`, `residual`, or `bridge_only`. |

Every parent position appears exactly once, including positions supported exclusively by bridge reads.

#### cuts

These fields accompany the shared metadata and `parentClusterID`:

| Field | Type | Description |
| --- | --- | --- |
| `cutID` | Character | Cut ID, such as `MHC.1.C1`. |
| `parentCutID` | Character | Earlier cut that produced this component; `NA` for the first cut. |
| `depth` | Integer | Recursive depth, starting at `0L`. |
| `connectingReads` | Integer | Number of distinct read IDs removed in this cut. |
| `readIDs` | List of character vectors | Connecting read IDs. |
| `supportedComponents` | Integer | Number of resulting components meeting both support minimums at this step. |
| `residualComponents` | Integer | Number of other resulting components, including any positions without member reads. |
| `positionGroups` | List of lists of character vectors | Positions in each component immediately after the cut; later cuts may subdivide them. |

Parents without accepted cuts have no rows in this table.

#### statistics

These fields accompany the shared metadata and `parentClusterID`:

| Field | Type | Description |
| --- | --- | --- |
| `splitCount` | Integer | Number of accepted cuts, which can differ from the number of final subgroups. |
| `bridgeReads` | Integer | Number of distinct reads assigned the bridge role. |
| `candidateCutsTested` | Integer | Number of candidate read-cut sets evaluated across recursive steps. |

An unsplit parent has zero accepted cuts and bridge reads. Its candidate count can also be zero when the algorithm establishes that no eligible cut is possible without enumerating cuts.

<br>

### Optional CD-HIT assignment details

With `--saveMultiHitClusteringDetails`, the assignment TSV contains `trial`, `subject`, `sample`, `refGenome`, `mode`, `clusterID`, `readID`, `adriftSeqSegment`, `cdhitClusterID`, `isRep`, and `clusterSize`. These record the tested sequence, parent family assignment, representative status, and number of retained read IDs in the family.

The TSV remains a parent-level report when splitting is enabled. To associate these records with subgroup membership, join to `readAssignments` using the five metadata fields, read ID, and TSV `clusterID` matched to split-report `parentClusterID`. Detailed CD-HIT output is optional and is not required to create the split report.

Neither the internal `cdhitAssignments` nor `splitReport` list-column is retained in the saved 16-column core cluster object.

Sources: [modules/buildStdFragments.R](modules/buildStdFragments.R), [lib/buildStdFragments.R](lib/buildStdFragments.R), and [launcher options](inspiired2.R).

<br>
