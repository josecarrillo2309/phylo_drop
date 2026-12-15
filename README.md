# phylodrop

Pipeline en **Nextflow (DSL2)** para análisis de genética de poblaciones, filogenia, selección molecular y filogeografía de cualquier gen de interés en papa (*Solanum* sect. *Petota*).

## Qué hace
- **Extracción ortóloga (opcional):** recupera las CDS desde ensamblajes (`dc-megablast` / `miniprot`), CDS fásicos o WGS SRA (`bwa mem` + `bcftools`) vía `--extraction_samplesheet`.
- **Alineamiento y filogenia:** `MAFFT` guiado por codones + árbol ML en `IQ-TREE2` (`ModelFinder` + `UFBoot2`).
- **Presión selectiva:** $\omega$ ML (`GY+F3X4`), $dN/dS$ pareado (`NG86-JC`) y perfil por dominios.
- **Genética de poblaciones y red MSN:** haplotipos canónicos, ventanas deslizantes ($\pi$, $\theta_W$, $F_{ST}$, Tajima's $D$), $H_d$ y test de McDonald-Kreitman.
- **Locus extendido (opcional):** promotor 5' (`-2 kb`), exones, intrones y flanco 3' (`+1 kb`) vía `--analyze_locus true`.
- **Microsintenia y gráficos en R:** extracción automática desde GFF3 (`--auto_synteny`) y figuras `Fig1`–`Fig6` (paleta `viridis`).

## Inputs

| Parámetro | Requerido | Descripción |
| :--- | :---: | :--- |
| `--gene_name` | Sí | Nombre corto del gen (prefijo de salidas y títulos). |
| `--query_cds` | Sí | FASTA con la CDS de referencia en papa DM1-3 (`ATG...STOP`). |
| `--ref_id` | Sí | ID exacto en el header `>` de `--query_cds`. |
| `--cohort_combined_csv` | Sí | CSV de metadatos (`sample_id,species,cultivar_or_line,group,broad_class,assembly_accession,assembly_level,region,country,latitude,longitude`). |
| `--extraction_samplesheet` | Sí* | CSV (`sample_id,input_type,source_path,sra_url`) para extraer automáticamente desde `assembly`, `cds_phased`, `sra` o `preextracted_cds` (ver [`configs/example_extraction_samplesheet.csv`](configs/example_extraction_samplesheet.csv)). |
| `--preextracted_dir` | Sí* | Alternativa si ya extrajiste los `*_CDS.fasta` (y opcionalmente `*_metrics.tsv`). |
| `--outgroup_cds` / `--outgroup_id` | No | CDS *outgroup* (*S. lycopersicum*) y su ID FASTA (`null` si no aplica). |
| `--domains_tsv` | No | TSV con dominios/motivos del gen (ver [`configs/example_domains.tsv`](configs/example_domains.tsv)). |
| `--synteny_tsv` | No | TSV de microsintenia (`species,gene_id,start_kb,end_kb,forward,is_target`). |
| `--auto_synteny` | No | `true` extrae la microsintenia `±70 kb` automáticamente desde GFF3 (`configs/synteny_references.tsv`) cuando `--synteny_tsv` es `null`. |
| `--analyze_locus` | No | `true` activa el análisis del locus extendido (`--locus_upstream_bp 2000`, `--locus_downstream_bp 1000`) y genera `Fig6_Locus_Extendido_<GEN>`. |
| `--preextracted_locus_dir` | No | Carpeta alternativa con `*_locus.fasta` y `*_locus_regions.tsv` si ya se extrajeron previamente. |
| `--ref_cluster_fasta` / `--target_region` / `--exons_bed` | Solo `sra` | Referencia indexada con `bwa` y coordenadas del gen para consenso WGS. |

*\*Indica `--extraction_samplesheet` (desde genomas/WGS crudos) **o** `--preextracted_dir` (desde CDS ya extraídas).*

## Uso rápido

1. Copia y edita la plantilla de configuración para tu gen:
   ```bash
   cp configs/template_potato_gene.config configs/MI_GEN.config
   ```
2. Ejecuta el pipeline:
   ```bash
   nextflow run phylodrop.nf -c configs/MI_GEN.config -resume
   ```

*(Ejemplo preconfigurado con `GAME9` en [`configs/example_GAME9.config`](configs/example_GAME9.config); utilidades de descarga masiva en `bin/download_50_genomes.py` y `bin/download_species_references.py`).*

## Estructura
- `phylodrop.nf` / `nextflow.config` — Pipeline Nextflow DSL2 (extracción opcional + análisis completo).
- `configs/` — Plantilla de gen, ejemplos de `samplesheet`, `domains.tsv` y `GAME9`.
- `bin/` — Extractores ortólogos, análisis evolutivo/poblacional y gráficos R (`plot_phylodrop_graphics.R`).

## Dependencias
- **CLI:** `Nextflow >= 22.10`, `MAFFT`, `IQ-TREE2`, `BLAST+`, `BWA`, `samtools`, `bcftools`, `fasterq-dump` *(y `miniprot` opcional para ensamblajes multi-exón)*.
- **Python 3:** `biopython`, `numpy`, `scipy`, `matplotlib`, `plotly`.
- **R (`>= 4.2`):** `ggplot2`, `dplyr`, `tidyr`, `stringr`, `patchwork`, `gggenes`, `igraph`, `ggraph`, `ggrepel`, `ape`, `ggtree`, `maps`, `viridisLite`.
