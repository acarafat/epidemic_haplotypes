# Epidemic spread of *Bradyrhizobium* haplotypes

Data and code for:

**A long-established, recombining *Bradyrhizobium canariense* lineage expands across California via recurrent acquisition of host-specific symbiosis elements.** Arafat Rahman, Lorena Torres Martínez, Alexandra J. Weisberg, Jeff H. Chang, Joel L. Sachs. *Molecular Ecology*, in revision.

## Directory structure

```
src/01_data_preparation/   haplotype calling, core genes, GeneRax, GWAS and BEAST inputs
src/02_analysis/           statistics and population genetics (some scripts also draw figures)
src/03_figures/            scripts whose main job is to draw a manuscript figure
data/                      input files read by the scripts
archive/                   exploratory scripts that are not used in the final manuscript
Results/                   output folder (empty; not tracked by git)
```



## Data preparation scripts

**`haplotype_calling/`**
- `Dataset update in Epidemic Genotype Project.ipynb`: collect and clean the sequences of the eight loci
- `haplotype_meta_workflow.ipynb`: assign haplotype labels, merge metadata, and write the 1000 bootstrap subsamples (one nodule per plant)
- `evobR_concatenation.R`: concatenate the locus alignments

**`core_genes/`**
- `gbk2fasta.py`: convert GenBank to FASTA
- `filterOrthologs.py`: keep complete ORFs of the modal length

**`generax/`** (run from the folder holding the gene alignments and trees)
1. `update_fasta_id.sh` (`*.fna`, chromosome) or `update_fasta_id.sym.sh` (`*.fasta`, symICE); `remove_stop_codon.py` for the symICE genes
2. `update_nwk_tree.sh`, which calls `update_nwk_tipnames.py` and `make_link_file.py`
3. `make_family_file.sh`
4. `make_generax_cmd.chr.sh` or `make_generax_cmd.sym.sh`
5. `mine_generax.py`: collect transfer counts into `event_ratio_report.csv`

**`gwas/`**
- `input_prep.R`: make the Scoary gene and trait tables, then read the Scoary and PANTHER output. The Scoary log, contrasts and GO tables are in `data/gwas/scoary/` and `data/gwas/GO/`.

**`molecular_clock/`**
- `update_gubbins_header.py`: add sampling years to sequence names

## Running the scripts

The scripts were written for interactive use in RStudio. Open `epidemic_haplotypes.Rproj` so that the working directory is the repository root, and run them section by section. Statistical analyses used R 4.5.1.

**Order.** Some scripts use objects left in the session by another script:

1. `haplotype_vs_core_gene_MLSA.R` creates `chr.mlsa` and `meta_matrix.clade`.
2. `rhierBAPS.R` needs `meta_matrix.clade` and creates `hb.results`.
3. `ani2_clonal_analysis.R` needs `hb.results`.
4. `main_tree.R` needs `gheatmap2()` from `gheatmap2.r` (load `magrittr` and `tidyr` first) for Figs S7, S9 and S10, and `chr.mlsa` for Fig 2.





## Data

| Folder | Contents |
|---|---|
| `meta/` | Isolate metadata and haplotypes; `meta_ncbi_ani.csv` adds ANI species groups |
| `tree/`, `tanglegram/` | Four-locus alignments and trees; unique-haplotype trees |
| `core_genes/`, `core_gene_alignments/` | Concatenated core chromosomal and symICE alignments |
| `core_genes_MLSA/`, `taxonomy/` | Core-gene trees; tree with NCBI genomes; ANI table |
| `gubbins/`, `rhierbaps_df.csv`, `hierbaps/` | Core SNP alignment, Gubbins output, rhierBAPS clusters |
| `generax/` | Species tree and transfer counts |
| `beast/` | BEAST2 input and summary trees |
| `bootstrap/` | 1000 subsampled haplotype tables |
| `gwas/` | Scoary inputs, contrasts, PANTHER GO tables |
| `ani/`, `genome_stat/`, `Tajimas_D/`, `selection_analysis/` | Genome similarity, genome size, neutrality statistics, selection-analysis trees |

Larger files (raw GeneRax output, BEAST logs and posterior trees) are not included.



## Archive

Exploratory scripts kept for reference: DAPC and SNP clustering, PCA, STRUCTURE, split networks, Tajima's D, msprime simulation, earlier BEAST tree plots, HyPhy foreground labelling, extra recombination figures, and the four-locus version of the phylogenetic structure analysis. Their input files are not all included.
