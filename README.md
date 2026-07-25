PLOTS, CODE, AND SOURCE DATA (single-folder layout)
Metagenomic survey of soils from eight agro-ecological zones (AEZs) of Bangladesh
================================================================================

Everything lives in ONE folder. Each script reads its data from, and writes its
figures to, the same folder it sits in (no subfolders needed).

How to reproduce
----------------
  cd <this folder>
  python3 Fig1.py        # (or any FigX.py / FigSX.py)
Each script reads the Data S#.xlsx workbooks in this folder and writes
FigX.svg + FigX.png here. Run order does not matter; scripts are independent.

Requirements: Python 3, numpy, pandas, matplotlib, openpyxl (no internet needed).
Fonts: figures use Arial Narrow; SVGs keep text editable (svg.fonttype = none).

Data files (6 Excel workbooks, multiple sheets each)
---------------------------------------------------
Scripts read each table by sheet name, e.g. load_workbook('Data S2.xlsx')['PCoA_coordinates'].

  Data S1.xlsx  Taxonomic relative-abundance tables
                sheets: Bacteria | Archaea | Virus | Fungi
  Data S2.xlsx  Community statistics
                sheets: PERMANOVA | Mantel_tests | PCoA_variance | PCoA_coordinates |
                        Domain_Mantel_pH | pH_discriminant_genera | AOA_per_sample |
                        Domain_abundance_by_pH | Core_summary | Prevalence_distribution |
                        Core_abundance_per_sample | Top_core_features
  Data S3.xlsx  Resistome (CARD/RGI, contig-based)
                sheets: Gene x Sample matrix | Per-gene summary | Drug class | Mechanism |
                        Per-sample summary | Drug class x Sample | All ORF hits
  Data S4.xlsx  KEGG pathway abundance (RPK) per sample   (sheet: KEGG pathway abundance)
  Data S5.xlsx  Sample metadata: Sample, pH, SOM, Texture  (sheet: Metadata)
  Data S6.xlsx  Per-sample taxonomic feature table         (sheet: Feature table)

Sample metadata is NOT hard-coded in any script -- every script that needs
pH / SOM / texture reads it directly from Data S5.xlsx (sheet 'Metadata').

Which script uses which workbook/sheet
--------------------------------------
  Fig1  (alpha diversity)          Data S6 (Feature table) + Data S5 (Metadata)
  Fig2  (top bacterial genera)     Data S1 (Bacteria)
  Fig3  (PCoA + PERMANOVA)         Data S2 (PCoA_coordinates, PCoA_variance, PERMANOVA)
  Fig4  (bacteria vs pH)           Data S1 (Bacteria) + Data S2 (PCoA/Domain sheets)
  Fig5  (pH structure / Archaea)   Data S2 (Domain_Mantel_pH, pH_discriminant_genera,
                                   AOA_per_sample, Domain_abundance_by_pH)
  Fig6  (core microbiome)          Data S6 (Feature table) + Data S5 (Metadata)
  Fig7  (resistome)                Data S3 (Gene x Sample, Drug class, Per-sample summary,
                                   Mechanism) + Data S5 (Metadata)
  Fig8  (KEGG pathways)            Data S4 + Data S5 (Metadata)
  FigS1 (rarefaction)              Data S6 (Feature table) + Data S5 (Metadata)
  FigS2 (UPGMA clustering)         Data S2 (PCoA_coordinates)
  FigS3 (ARG detection quality)    Data S3 (All ORF hits)
