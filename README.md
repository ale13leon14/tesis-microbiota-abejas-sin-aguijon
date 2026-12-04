# Caracterización de la diversidad taxonómica de la microbiota intestinal de abejas sin aguijón

Código de la tesis de licenciatura en Biología de Alejandra León-Donato (Laboratorio de Biomoléculas,
Universidad Peruana de Ciencias Aplicadas, 2026).

La tesis tiene dos componentes, y cada uno tiene su propia carpeta:

| Carpeta | Qué contiene |
|---|---|
| [`componente1_reanalisis_integrado/`](componente1_reanalisis_integrado) | Reanálisis integrado de 509 muestras públicas del gen 16S rRNA de 58 especies de abejas sin aguijón de cinco continentes: descarga, DADA2, taxonomía (SILVA 138.1 y BEExact), núcleo, PERMANOVA, filosimbiosis, reconstrucción ancestral y predicción funcional con Tax4Fun2. |
| [`componente2_nanopore/`](componente2_nanopore) | Microbiota bacteriana (16S rRNA completo) y fúngica (ITS1-5.8S-ITS2) de *Melipona eburnea*, *Melipona illota* y *Tetragonisca angustula* de la Amazonía peruana, secuenciada con Oxford Nanopore y clasificada con EMU. |

Cada carpeta tiene un README con el orden en que se corren los scripts, los parámetros y los requisitos.

## Programas principales

| Componente | Programas |
|---|---|
| 1 | QIIME 2 2025.10 (q2-fondue, q2-cutadapt, q2-dada2, q2-feature-classifier), Cutadapt 5.1, Tax4Fun2 1.1.5, R con vegan, ape, phytools y phangorn |
| 2 | NanoPlot 1.47.1, Chopper 0.13.0, Cutadapt 5.1, EMU 3.5.1, BLAST+, R 4.5.3 con phyloseq, vegan 2.7-6, ANCOMBC, DECIPHER, phangorn y FSA |

## Datos

- **Componente 1:** lecturas públicas del NCBI SRA. Los BioProjects usados se listan en la Tabla Suplementaria 1 de la tesis y en `componente1_reanalisis_integrado/config/config.sh`.

Los datos y los resultados no se incluyen en el repositorio (ver `.gitignore`).

## Licencia

MIT (ver `LICENSE`).
