# phylodrop

Pipeline en **Nextflow (DSL2)** para análisis de genética de poblaciones, filogenia, selección molecular y filogeografía de cualquier gen de interés en papa (*Solanum* sect. *Petota*).

## Obtención del gen

Según el tipo de dato disponible por accesión, `phylodrop` extrae el ortólogo evitando parálogos antes del análisis evolutivo:

1. **Ensamblajes genómicos (`assembly`):**
   - Genes de **1 exón:** `dc-megablast` contra el genoma (`pident ≥ 75%`, `qcov ≥ 80%`) + extracción del ORF intacto (`ATG...STOP`).
   - Genes **multi-exón:** alineamiento *spliced* proteína→genoma con `miniprot` (concatena exones en fase).
2. **CDS anotados o ensamblajes fásicos poliploides (`cds_phased`):** `dc-megablast` + colapso de isoformas del mismo locus, reteniendo hasta 4 alelos por muestra (`_H1.._H4`).
3. **Lecturas crudas WGS de SRA (`sra`):** *no* usa BLAST; hace **mapeo competitivo** (`fasterq-dump | bwa mem`) contra un FASTA del locus de referencia con parálogos vecinos como *decoys* (`MAPQ ≥ 20`), enmascara con `N` posiciones de baja cobertura y reconstruye el consenso con `bcftools` (1 exón o `--exons_bed`).

Una vez reunidas las CDS ortólogas, ejecuta: alineamiento por codones (`MAFFT` + retrotraducción), filogenia ML (`IQ-TREE2`), presión selectiva (`GY+F3X4`, `NG86-JC` por dominio), red MSN de haplotipos canónicos, genética de poblaciones ($\pi$, $\theta_W$, Tajima's $D$, $H_d$, $F_{ST}$, McDonald-Kreitman) y 6 figuras en R (`Fig1`–`Fig5`, paleta `viridis`).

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
