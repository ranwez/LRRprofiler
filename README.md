# LRRprofiler

LRRprofiler is an automated program to detect and annotate LRR (Leucine-Rich Repeat) containing plant receptors.

Please cite : 
 A New Comprehensive Annotation of Leucine-Rich Repeat-Containing Receptors in Rice. Gottin C., Diévart A., Summo M., Droc G., Périn C., Ranwez V. and Chantret N.
 preprint on bioRxiv. doi: https://doi.org/10.1101/2021.01.29.428842

The program was developed on Linux os.

The program uses several external tools and databases:
- iTAK (v1.7)
- HMMER (v3.1b2)
- MAFFT (v7.271)
- TMHMM (v2.0c) [academic use only]
- SMART database

## Using Singularity/Apptainer (.sif) containers

LRRprofiler Singularity/Apptainer containers are available on the [GitHub Container Registry (GHCR)](https://github.com/JohGi?tab=packages). They can be downloaded directly using Apptainer or Singularity with the `oras://` protocol.

**Latest version (0.26):**

```bash
apptainer pull LRRprofiler_0.26.sif oras://ghcr.io/johgi/lrrprofiler:0.26
```

### Usage

LRRprofiler can be run using Apptainer (or Singularity):

```bash
apptainer run LRRprofiler_0.26.sif \
    --in_proteome <fastafile> \
    --name <jobname> \
    [--dev] [--nobuild] [--max] \
    [--rlk_profile <hmmfile>] \
    [--nlr_profile <hmmfile>] \
    [--refine_only]
```

For example, using the provided Arabidopsis thaliana proteome:

```bash
apptainer run LRRprofiler_0.26.sif \
    --in_proteome /opt/LRRprofiler/example/Arabidopsis_Thaliana_reviewed_proteom_SwissProt_05-2020.fasta \
    --name ARATH
```

#### Pipeline options
--in_proteome: (mandatory) Path of the proteome fasta file. Currently, the program will work if all sequence headers are parsed without description (i.e. ">OS01g10200" and not ">OS01g10200 expressed protein")

--name: (mandatory) Character string used for output directory and file names. The output directory (`Res_<jobname>`) must not already exist.

--dev: (optional) If provided, the pipeline will retain the working directory containing temporary files.

--nobuild: (optional) Disable profile refinement. The pipeline uses precomputed profiles from the HMM_lib folder and any external LRR-RLK and/or LRR-NLR profiles provided by the user. This option can be useful to obtain more consistent and reproducible annotations when comparing several proteomes.

--rlk_profile: (optional) Path to an external LRR-RLK HMM profile. Providing this option disables RLK profile refinement.

--nlr_profile: (optional) Path to an external LRR-NLR HMM profile. Providing this option disables NLR profile refinement.

--max: (optional) Run all LRRprofiler HMMER searches in maximum sensitivity mode by disabling heuristic acceleration filters. This may improve the detection of divergent LRR motifs but may also increase the number of false positives and affect protein classification. Disabled by default.

--refine_only: (optional) Run only the profile refinement process (steps 0 and 1), without performing LRR detection and protein classification.

#### Reusing refined HMM profiles

Refined HMM profiles are automatically saved in the `Res_<jobname>/Res_step1/` directory and can be reused in subsequent runs. If no suitable candidates are identified or no improved profile is obtained, no refined HMM is generated.

External HMM profiles must:

- Be valid HMM files readable by HMMER.
- Contain a single protein HMM (`ALPH amino`).
- Have an internal `NAME` starting with `LRR_kinase_` for RLK profiles or `LRR_NLR_` for NLR profiles.
- Represent an individual LRR motif rather than an entire LRR domain.

Imported profiles are used in addition to the precomputed profiles.

Providing an external profile disables refinement only for the corresponding profile type. To disable refinement of both profiles, use `--nobuild`.

For example, to reuse profiles refined on a reference proteome:

``` bash
apptainer run LRRprofiler_0.26.sif \
    --in_proteome target.fasta \
    --name TARGET \
    --rlk_profile Res_REF/Res_step1/LRR_kinase_REF.hmm \
    --nlr_profile Res_REF/Res_step1/LRR_NLR_REF.hmm
```
