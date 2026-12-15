# phylodrop — Genómica Poblacional y Evolución Molecular de Genes en Papa (*Solanum* sect. *Petota*)

## Hipótesis y Objetivo

Los genes de papa (*Solanum* sect. *Petota*) presentan patrones diferenciados de diversidad nucleotídica, diferenciación poblacional ($F_{ST}$), neutralidad ($D$ de Tajima) y presión selectiva ($\omega = d_N/d_S$) entre especies silvestres, variedades nativas andinas y cultivares modernos globales. **`phylodrop`** integra en un flujo reproducible de Nextflow (DSL2) la extracción ortóloga, filogenia, selección molecular, redes de haplotipos, filogeografía y microsintenia para cualquier gen de interés en papa.

## Flujo de trabajo

```
Genomas / CDS multialélicas / WGS SRA (o CDS pre-extraídas)
  └─► Extracción ortóloga (miniprot / BLAST+ / BWA + bcftools)
        └─► Alineamiento por codones (MAFFT)
              ├─► Filogenia ML (IQ-TREE2 + UFBoot2)
              ├─► Presión selectiva (ω ML y NG86-JC)
              ├─► Red de haplotipos MSN y filogeografía
              ├─► Genética poblacional (π, θW, Tajima's D, FST, MK)
              └─► Microsintenia (GFF3) y figuras en R (Fig1–Fig5)
```

## Lenguajes y herramientas

- **Orquestación y análisis:** Nextflow (`>= 22.10`, DSL2), Python 3 (`biopython`, `numpy`, `scipy`), R (`>= 4.2`, `ggplot2`, `dplyr`, `tidyr`, `stringr`, `patchwork`, `gggenes`, `igraph`, `ggraph`, `ggrepel`, `ape`, `ggtree`, `maps`, `viridisLite`).
- **Bioinformática CLI:** `MAFFT`, `IQ-TREE2`, `miniprot`, `BLAST+`, `BWA`, `samtools`, `bcftools`, `fasterq-dump`.

## Cómo usar el pipeline

0. *(Opcional)* Crea el entorno reproducible y valida la instalación con el perfil de prueba:
   ```bash
   conda env create -f environment.yml && conda activate phylodrop
   nextflow run phylodrop.nf -profile test
   ```
1. Copia y edita la plantilla de configuración para tu gen:
   ```bash
   cp configs/template_potato_gene.config configs/MI_GEN.config
   ```
2. Ejecuta el pipeline:
   ```bash
   nextflow run phylodrop.nf -c configs/MI_GEN.config -resume
   ```

| Parámetro | Requerido | Descripción |
| :--- | :---: | :--- |
| `--gene_name` / `--query_cds` / `--ref_id` | Sí | Nombre del gen, FASTA CDS de referencia (DM1-3) e ID exacto. |
| `--cohort_combined_csv` | Sí | CSV de metadatos (`sample_id,species,cultivar_or_line,group,broad_class,...`). |
| `--extraction_samplesheet` / `--preextracted_dir` | Sí* | Hoja de muestras cruda (`assembly`, `cds_phased`, `sra`) o carpeta con `*_CDS.fasta`. |
| `--outgroup_cds` / `--outgroup_id` | No | CDS *outgroup* (*S. lycopersicum*) y su ID FASTA (`null` si no aplica). |
| `--domains_tsv` / `--synteny_tsv` / `--auto_synteny` | No | Anotación de dominios y microsintenia (manual o automática desde GFF3). |

*\*Ejemplo incluido en [`configs/example_GAME9.config`](configs/example_GAME9.config) y [`configs/example_extraction_samplesheet.csv`](configs/example_extraction_samplesheet.csv).*

## Scripts incluidos

| Script | Función |
| :--- | :--- |
| `phylodrop.nf` | Flujo de trabajo en Nextflow DSL2. |
| `bin/extract_ortholog.py` | Extracción de ortólogos CDS desde ensamblajes (`miniprot` / `dc-megablast`). |
| `bin/extract_ortholog_multi_allele.py` | Recuperación de alelos desde archivos CDS multihaplotipo. |
| `bin/extract_ortholog_sra.py` | Consenso CDS desde WGS SRA (`bwa mem` + `bcftools`). |
| `bin/extract_synteny.py` | Extracción automática de microsintenia (`±70 kb`) desde GFF3 + CDS. |
| `bin/codon_backtranslate.py` | Retro-traducción de alineamientos a codones. |
| `bin/selection_analysis.py` | Cálculo de $\omega$ ML (`GY+F3X4`), $d_N/d_S$ (`NG86-JC`) y por dominios. |
| `bin/haplotype_network.py` | Construcción de red de haplotipos MSN y comunidades. |
| `bin/phylogeo_analysis.py` | Resumen QC, coordenadas, variantes e IDs haplotípicos. |
| `bin/prepare_r_graphics_data.py` | Estadísticas poblacionales ($\pi$, $\theta_W$, $D$, $F_{ST}$, MK) y tablas para R. |
| `bin/plot_phylodrop_graphics.R` | Generación unificada de `Fig1`–`Fig5` (PDF y PNG). |
| `bin/download_50_genomes.py` / `download_species_references.py` | Utilidades para descarga de genomas, SRA y referencias GFF3/CDS. |

## Estado del proyecto

- [x] Extracción ortóloga desde ensamblajes, archivos CDS multihaplotipo y WGS SRA
- [x] Alineamiento por codones, filogenia ML, presión selectiva y red MSN
- [x] Genética de poblaciones, filogeografía por ploidía y microsintenia automática desde GFF3
- [x] Visualización unificada en R (`Fig1`–`Fig5`)
- [x] Validado en `GAME9`, `StSP6A` y `StCBF1`
