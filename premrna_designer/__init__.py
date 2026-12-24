"""RT-qPCR primers for unspliced pre-mRNA: the companion of rtqpcr_designer.

rtqpcr_designer measures mature mRNA.  This package designs the complementary
assay, an amplicon that crosses an exon-intron boundary and therefore only
exists before that intron is removed.  Thermodynamics, structure QC, BLAST
screening and pooling are imported from rtqpcr_designer, so both pipelines
judge primers by the same code and thresholds.  Nothing there is modified.
"""

__version__ = "1.0.0"
