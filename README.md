# phylodrop — Genómica Poblacional y Evolución Molecular de Genes en Papa (*Solanum* sect. *Petota*)

> **⚠️ Nota importante**
>
> Este repositorio contiene únicamente el **código fuente y las plantillas de configuración** (`phylodrop.nf`, `bin/`, `configs/`). Los ensamblajes genómicos, tablas locales (`data/`) y resultados (`results*/`, imágenes y reportes HTML) se mantienen fuera de Git mediante `.gitignore`. La orquestación reproducible se realiza con **Nextflow (DSL2)** usando [`nextflow.config`](nextflow.config) y las configuraciones de [`configs/`](configs/).

---

## Hipótesis

Los genes de interés agronómico y evolutivo en papa (*Solanum* sect. *Petota*) presentan firmas contrastantes de diversidad nucleotídica ($\pi$, $\theta_W$), diferenciación poblacional ($F_{ST}$), neutralidad ($D$ de Tajima) y presión selectiva ($\omega = d_N/d_S$) entre accesiones silvestres, variedades nativas (*landraces* andinas) y cultivares modernos globales, tanto en su región codificante (CDS) como en sus regiones reguladoras y estructurales (`-2 kb` promotor 5', intrones y `+1 kb` flanco 3').

---

## Objetivo

Caracterizar la evolución molecular, filogenia, estructura haplotípica, presión selectiva y dinámica poblacional de cualquier gen de papa a lo largo de *Solanum* sect. *Petota*, integrando análisis de CDS, microsintenia genómica y locus extendido en un flujo automatizado y reproducible.

### Objetivos específicos

1. Extraer ortólogos codificantes (uni-exón o multi-exón) y regiones extendidas (`Promoter`, `Exons_CDS`, `Introns`, `Downstream_3p`) desde ensamblajes, CDS multialélicas o lecturas WGS SRA.
2. Reconstruir alineamientos guiados por codones (`MAFFT`) y árboles filogenéticos de máxima verosimilitud (`IQ-TREE2` + `UFBoot2`), con *outgroup* opcional (*Solanum lycopersicum*).
3. Evaluar presión selectiva ($\omega$ ML `GY+F3X4`, $d_N/d_S$ pareado `NG86-JC` y contraste por dominios funcionales) y pruebas de neutralidad/selección ($\pi$, $\theta_W$, $D$ de Tajima, $F_{ST}$ de Hudson y test de McDonald-Kreitman).
4. Construir redes de haplotipos (MSN), perfiles filogeográficos por ploidía (`2x`–`6x`) y bloques de microsintenia (`±70 kb` desde archivos GFF3).
5. Analizar el locus extendido (`-2 kb` respecto a `ATG` hasta `+1 kb` tras `STOP`) mediante ventanas deslizantes y generar automáticamente figuras `Fig1`–`Fig6` en R (paleta `viridis`).

---

## Flujo de trabajo

```
Genomas / CDS multialélicas / WGS SRA  (o CDS pre-extraídas)
        │
        ▼
[0] Extracción ortóloga (miniprot / dc-megablast / bwa + bcftools)
        │
        ├──► [1] Alineamiento por codones (MAFFT + back-translation)
        │          ├──► [2] Filogenia ML (IQ-TREE2 ModelFinder + UFBoot2)
        │          ├──► [3] Presión selectiva (ω ML, NG86-JC, dominios)
        │          ├──► [4] Red de haplotipos MSN + comunidades
        │          ├──► [5] Reporte filogeográfico y ploidías
        │          └──► [6] Estadísticas poblacionales (π, θW, Tajima's D, FST, MK)
        │
        ├──► [7] Microsintenia automática desde GFF3 + CDS
        ├──► [8] Locus extendido opcional (MAFFT + popgen por compartimento)
        │
        ▼
[9] Figuras de publicación en R (Fig1–Fig6, PDF + PNG, paleta viridis)
```

---

## Lenguajes y herramientas

### Lenguajes y orquestación
- **Nextflow (DSL2 `>= 22.10`)** — orquestación del pipeline (`phylodrop.nf`)
- **Python 3** — extracción genómica, genética de poblaciones y preparación de datos (`biopython`, `numpy`, `scipy`)
- **R (`>= 4.2`)** — visualización científica (`ggplot2`, `dplyr`, `tidyr`, `stringr`, `patchwork`, `gggenes`, `igraph`, `ggraph`, `ggrepel`, `ape`, `ggtree`, `maps`, `viridisLite`)

### Herramientas externas
- **miniprot** — mapeo empalmado proteína-genoma para genes multi-exón y clústeres parálogos
- **BLAST+ (`dc-megablast`)** — detección ortóloga uni-exón y búsqueda de sintenia
- **BWA + samtools + bcftools + fasterq-dump** — mapeo y consenso desde WGS SRA
- **MAFFT** — alineamiento múltiple (proteína y locus extendido)
- **IQ-TREE2** — inferencia filogenética ML con *ModelFinder* y *UFBoot2*

---

## Inputs principales

| Parámetro | Requerido | Descripción |
| :--- | :---: | :--- |
| `--gene_name` | Sí | Nombre corto del gen (prefijo de salidas y títulos de tablas). |
| `--query_cds` | Sí | FASTA con la CDS de referencia en papa DM1-3 (`ATG...STOP`). |
| `--ref_id` | Sí | ID exacto en el header `>` de `--query_cds`. |
| `--cohort_combined_csv` | Sí | CSV de metadatos (`sample_id,species,cultivar_or_line,group,broad_class,assembly_accession,assembly_level,region,country,latitude,longitude`). |
| `--extraction_samplesheet` | Sí* | CSV (`sample_id,input_type,source_path,sra_url`) para extraer desde `assembly`, `cds_phased`, `sra` o `preextracted_cds` (ver [`configs/example_extraction_samplesheet.csv`](configs/example_extraction_samplesheet.csv)). |
| `--preextracted_dir` | Sí* | Carpeta alternativa con `*_CDS.fasta` (y opcionalmente `*_metrics.tsv`) ya extraídos. |
| `--outgroup_cds` / `--outgroup_id` | No | CDS *outgroup* (*S. lycopersicum*) y su ID FASTA (`null` si no aplica). |
| `--domains_tsv` | No | TSV con dominios/motivos del gen (ver [`configs/example_domains.tsv`](configs/example_domains.tsv)). |
| `--synteny_tsv` | No | TSV curado de microsintenia (`species,gene_id,start_kb,end_kb,forward,is_target`). |
| `--auto_synteny` | No | `true` extrae microsintenia `±70 kb` desde GFF3 ([`configs/synteny_references.tsv`](configs/synteny_references.tsv)) cuando `--synteny_tsv` es `null`. |
| `--analyze_locus` | No | `true` activa el análisis del locus extendido (`--locus_upstream_bp 2000`, `--locus_downstream_bp 1000`) y genera `Fig6_Locus_Extendido_<GEN>`. |
| `--preextracted_locus_dir` | No | Carpeta alternativa con `*_locus.fasta` y `*_locus_regions.tsv` pre-extraídos. |
| `--ref_cluster_fasta` / `--target_region` / `--exons_bed` | Solo `sra` | Referencia indexada con `bwa` y coordenadas del gen para consenso WGS. |

*\*Indica `--extraction_samplesheet` (desde genomas/WGS crudos) **o** `--preextracted_dir` (desde CDS ya extraídas).*

---

## Cómo usar el pipeline

1. Copia y edita la plantilla de configuración para tu gen de interés:
   ```bash
   cp configs/template_potato_gene.config configs/MI_GEN.config
   ```
2. Ejecuta el pipeline completo (incluyendo locus extendido opcional):
   ```bash
   nextflow run phylodrop.nf -c configs/MI_GEN.config --analyze_locus true -resume
   ```
   *(Ejemplo preconfigurado con `GAME9` en [`configs/example_GAME9.config`](configs/example_GAME9.config).)*

---

## Scripts incluidos

| Script | Función |
| :--- | :--- |
| `phylodrop.nf` | Pipeline maestro en Nextflow DSL2 (extracción, alineamiento, filogenia, selección, redes, locus extendido y gráficos). |
| `bin/extract_ortholog.py` | Extrae ortólogos CDS (`miniprot` multi-exón / `dc-megablast` uni-exón), filtros anti-parálogo y locus extendido 5'→3'. |
| `bin/extract_ortholog_multi_allele.py` | Recupera alelos ortólogos desde ensamblajes o archivos CDS multihaplotipo. |
| `bin/extract_ortholog_sra.py` | Transmite `fasterq-dump → bwa mem → bcftools consensus` con enmascaramiento de baja cobertura (CDS y locus extendido). |
| `bin/extract_synteny.py` | Extrae bloques de microsintenia (`±70 kb`) desde GFF3 + CDS de referencia. |
| `bin/codon_backtranslate.py` | Retro-traduce alineamientos proteicos de `MAFFT` a alineamientos estrictos por codones. |
| `bin/selection_analysis.py` | Calcula $\omega$ por máxima verosimilitud (`GY+F3X4`), $d_N/d_S$ pareado (`NG86-JC`) y resumen por dominios. |
| `bin/haplotype_network.py` | Construye la red de haplotipos *Minimum Spanning Network* (MSN) y comunidades. |
| `bin/phylogeo_analysis.py` | Consolida métricas QC, coordenadas, variantes frente a referencia e IDs haplotípicos canónicos. |
| `bin/prepare_r_graphics_data.py` | Calcula $\pi$, $\theta_W$, $D$ de Tajima, $F_{ST}$ de Hudson, test MK, ploidías y tablas de entrada para R. |
| `bin/locus_popgen_analysis.py` | Analiza diversidad, indels, $F_{ST}$, $D$ de Tajima y ventanas deslizantes por compartimento (`Promoter`, `Exons_CDS`, `Introns`, `Downstream_3p`). |
| `bin/plot_phylodrop_graphics.R` | Genera `Fig1`–`Fig5` (ventanas CDS, microsintenia + red MSN, filogenia ML, mapas de ploidía y perfil lollipop) en paleta `viridis`. |
| `bin/plot_locus_graphics.R` | Genera `Fig6_Locus_Extendido_<GEN>` (arquitectura relativa a `ATG`, $\pi$, $F_{ST}$, $D$ de Tajima y barras por compartimento). |
| `bin/download_50_genomes.py` | Utilidad para descarga automatizada de ensamblajes NCBI y FASTQ paired-end desde SRA. |
| `bin/download_species_references.py` | Descarga automática de referencias GFF3 + CDS para extracción de sintenia. |

---

## Estado del proyecto

- [x] Extracción ortóloga desde ensamblajes genómicos (`blast` uni-exón y `miniprot` multi-exón) y archivos CDS multihaplotipo
- [x] Extracción de locus extendido (`-2 kb` promotor + exones/intrones + `+1 kb` flanco 3') en ensamblajes
- [x] Alineamiento por codones (`MAFFT`), filogenia ML (`IQ-TREE2`), presión selectiva ($\omega$, $d_N/d_S$) y red MSN
- [x] Genética de poblaciones en CDS y locus extendido ($\pi$, $\theta_W$, $D$ de Tajima, $F_{ST}$, MK e indels)
- [x] Microsintenia automática desde GFF3 + visualización unificada en R (`Fig1`–`Fig6`, paleta `viridis`, sin títulos externos)
- [x] Validación end-to-end en 3 genes contrastantes de papa: `GAME9` (uni-exón, factor de transcripción), `StSP6A` (multi-exón, señal tuberígena) y `StCBF1` (clúster en tándem, tolerancia a frío)
- [ ] Validación end-to-end de la extracción de locus extendido (`--save-locus`) directamente sobre corridas WGS SRA crudas *(implementada en CLI, pendiente de prueba con descarga SRA completa)*
