# Componente 2: microbiota intestinal de abejas sin aguijón de la Amazonía peruana (Nanopore)

Lecturas de Oxford Nanopore del gen 16S rRNA completo (cebadores 27F/1492R) y de la región ITS1-5.8S-ITS2
(ITS1F/ITS4) de 22 colonias de *Melipona eburnea*, *Melipona illota* y *Tetragonisca angustula*, clasificadas con EMU.

## Archivos

| Archivo | Qué hace | Dónde se corre |
|---|---|---|
| `00_config.sh` | Única configuración de bash: rutas, entornos conda, umbrales, cebadores y bases de EMU | — |
| `99_run_all.sh` | Procesamiento: filtrado (Chopper) → cebadores (Cutadapt) → EMU (base principal y bases de comparación) → tablas combinadas → conteo de lecturas | WSL/Linux |
| `scripts/` | Scripts de Python que llama `99_run_all.sh` | — |
| `analisis_componente2.R` | Análisis completo: composición, comparación de bases, diversidad alfa y beta, ANCOM-BC2 y figuras | R |
| `comprobaciones/` | Análisis puntuales que justifican decisiones del método (ver abajo) | WSL/Linux |

## Orden

1. **Bases de EMU** en `04_taxonomy/databases/` (las rutas están en `00_config.sh`):
   - base por defecto de EMU (rrnDB v5.6 + NCBI 16S RefSeq): `osf -p 56uf7 fetch osfstorage/emu-prebuilt/emu.tar`;
   - SILVA 138.1 y UNITE (hongos) preparadas para EMU por sus autores (repositorio de EMU).
2. **Procesamiento**, con las lecturas en `01_raw_data/16S/` y `01_raw_data/ITS/`:
   ```bash
   bash 99_run_all.sh                 # todo
   bash 99_run_all.sh trim            # un solo paso: qc | trim | emu | comparacion | tablas | conteo
   TESIS_PROJ=/ruta/al/proyecto bash 99_run_all.sh
   ```
3. **BEExact (opcional):** `bash comprobaciones/02_emu_beexact.sh` construye la base de EMU con BEExact v2023.01.30 y clasifica las lecturas de 16S.
4. **Análisis en R**, desde la carpeta del proyecto (que debe tener `metadata_muestras_ITS.csv`, con las columnas `sample_id`, `especie` y `departamento`):
   ```r
   setwd("<carpeta del proyecto>")
   source("<ruta del repositorio>/componente2_nanopore/analisis_componente2.R")
   ```
   Figuras en `08_resultados/figuras/` y tablas en `08_resultados/tablas/`.

## Parámetros

| Paso | Parámetros |
|---|---|
| Chopper | calidad media ≥ Q10; 1200–1800 pb (16S) y 400–1200 pb (ITS) |
| Cutadapt | cebador directo en 5′ (`-g`) y complemento reverso del reverso en 3′ (`-a`), `--revcomp`, `--times 2`, `--discard-untrimmed`; longitud mínima tras el recorte 1200 pb (16S) y 300 pb (ITS) |
| EMU 3.5.1 | `--type map-ont --keep-counts`; 16S con la base por defecto de EMU (comparación con SILVA 138.1 y BEExact), ITS con UNITE |
| Exclusión | muestras con < 1000 lecturas de 16S tras el recorte (J3ME1 y ZME1), en ambos marcadores |
| Filtro | especies con < 10 lecturas estimadas en una muestra; *Gibberella* se agrupa con *Fusarium* |
| Diversidad alfa | riqueza, Shannon y Simpson (1 − D), promedio de 100 rarefacciones a la menor profundidad; Kruskal-Wallis y Dunn (Benjamini-Hochberg) |
| Diversidad beta | Bray-Curtis (16S e ITS) y UniFrac ponderado (16S; árbol GTR+Γ con la primera secuencia de cada especie en la base de EMU); PERMANOVA con R² ajustado y betadisper, 9999 permutaciones; PERMANOVA del departamento solo con *M. eburnea* |
| ANCOM-BC2 | nivel de género; un factor (especie o departamento; referencias *M. eburnea* y Amazonas); `prv_cut = 0.20`, `struc_zero = TRUE`, `neg_lb = FALSE`, `pseudo_sens = TRUE`, Benjamini-Hochberg |
| Semilla | 2026 |

## Comprobaciones

| Script | Pregunta |
|---|---|
| `01_its_lecturas_cortas.sh` | ¿Las lecturas de ITS de 300 a 399 pb tras el recorte son hongos? (Sí, sobre todo *Metschnikowia*; por eso el mínimo de ITS es 300 pb.) |
| `02_emu_beexact.sh` | ¿Una base de bacterias de abejas (BEExact) separa *Acetilactobacillus* de *Lactobacillus*, como la base por defecto de EMU? |
| `03_pectinatus_blast.sh` | ¿Las lecturas asignadas a *Pectinatus* corresponden a ese género? (Extrae las lecturas con `--keep-read-assignments` y las compara con NCBI con BLAST.) |

En la corrida de la tesis, las carpetas de salida se llamaron `02_qc/trimmed_v2` y `03_emu_abundance_v2` (16S)
y `02_qc/trimmed_v3` y `03_emu_abundance_v3` (ITS); los parámetros son los de esta versión.
