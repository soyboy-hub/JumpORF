# JumpORF: Identification and annotation of transposable elements and additional open reading frames in plant genomes
JumpORF is a Python-based command-line pipeline for the identification of the transposable elements (TEs): LTR retrotransposons, LINE elements, TIR DNA transposons and Helitrons, as well as the prediction of additional open reading frames (aORFs) within annotated TEs in plant genomes.

The pipeline combines protein domain-based TE identification, family-wise boundary detection algorithm (FWBDA) and structural feature detection to identify candidate TE insertions. Subsequently, gene prediction and protein-level clustering are used to identify and characterize additional protein-coding sequences within annotated elements.

## Workflow
![JumpORF workflow](jumporf_pipe_paper.png)

## Installation
Requirements:
- Linux environment (implemented under Ubuntu 20.04.6 LTS)
- Docker (implemented under v.28.0.1, build 068a01e)

```bash
git clone https://github.com/soyboy-hub/JumpORF.git
cd JumpORF
docker compose build
```

## Usage
```bash
cd JumpORF
docker run --rm --user "$(id -u):$(id -g)" \
-v "$(pwd):/home" \
jump_orf JumpORF \
--genome [path/to/genome] \
--outpath [path/to/putput] \
--prefix [file prefix] \
--processors [number of processors] \
--species [AUGUSTUS gene model] \
--min-identity-to-cluster [float] \
--min-size-cluster [int] \
--min-coverage [float] \
--fallback-mode [yes / no]
```

## Positional arguments
| Argument | Description |
|---|---|
| `--genome` | Input genome assembly in FASTA format (`.fasta`, `.fna`, or `.fa`). |
| `--outpath` | Path to the output directory. |
| `--prefix` | Prefix used for output files. |
| `--processors` | Number of processors available for parallel computations. |
| `--species` | AUGUSTUS species model used for gene prediction. |
| `--min_identity_to_cluster` | Minimum sequence identity threshold for aORF protein clustering. |
| `--min_size_cluster` | Minimum number of sequences required for an aORF cluster to be retained. |
| `--min_coverage` | Minimum sequence coverage threshold for aORF protein clustering. |
| `--fallback_mode` | Enables an alternative superfamily-level LTR-retrotransposon detection mode without lineage recovery. |

## Optional arguments
| Argument | Description |
|---|---|
| `--overwrite` | Overwrites an existing output directory. |
| `--debug` | Retains temporary files and directories for debugging purposes. |

Note: The available list of gene models for AUGUSTUS tool can be fetched using `docker run jump_orf augustus --species=help`. The AUGUSTUS gene model set is placed at `JumpORF/module/augustus_config` and can be updated using standard AUGUSTUS training procedure for the new species: https://bioinf.uni-greifswald.de/webaugustus/training/create. 

Note: If the specified output directory already exists, JumpORF terminates unless --overwrite is provided.

## Testing the installation
The following example demonstrates the analysis of a first chromosome of Arabidopsis thaliana L. genome assembly using `20` processors and the AUGUSTUS species model `arabidopsis`.

```bash
cd JumpORF
docker run --rm --user "$(id -u):$(id -g)" \
-v "$(pwd):/home" \
jump_orf JumpORF \
--genome test_data/TAIR10_1.Chr1.fna \
--outpath test_data/JumpORF_test_output \
--prefix AraThal \
--processors 20 \
--species arabidopsis \
--min-identity-to-cluster 0.8 \
--min-size-cluster 3 \
--min-coverage 0.5 \
--fallback-mode no
```

## Output

| Name | Description | File format |
|---|---|---|
| `prefix.ltr.gff3` | Predicted TE elements `transposable_element`, associated protein-domain annotations `protein_domain` and LTR annotations `long_terminal_repeat` | `gff3` |
| `prefix.dna.gff3` | Predicted TE elements `transposable_element` and associated protein-domain annotations `protein_domain` | `gff3` |
| `prefix.line.gff3` | Predicted TE elements `transposable_element` and associated protein-domain annotations `protein_domain` | `gff3` |
| `prefix.helitron.gff3` | Predicted TE elements `transposable_element` and associated protein-domain annotations `protein_domain` | `gff3` |
| `prefix.aORF.gff3` | Predicted TE-related ORFs before clustering | `gff3` |
| `prefix.aORF.clustered.gff3` | Predicted TE-related ORFs after clustering | `gff3` |
| `prefix.aORF.clusters` | Passed filtering criteria output cluster-aORF pairs | `tab-separated` |
| `prefix.aORF.clustered.faa` | Passed filtering criteria aORF protein sequences | `fasta` |

## Contact and support
Please, feel free to open an issue if you have any suggestions or having a problem during running/installation!
