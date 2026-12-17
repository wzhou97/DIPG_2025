# Processed H3K27me3 BigWig tracks

Browse both datasets in [Data_Share](https://drive.google.com/drive/folders/11F1rheXRcB5fcnASTINfwvYSxPDZtrag) or select a filename below to open the track in Google Drive. See [samples.tsv](../metadata/samples.tsv) for GEO and SRA accessions and paired FASTQ filenames. Each merged track combines both replicates of one group.

[Jump to the IGV example for Figure 4d and 4g](#igv-example-for-figure-4d-and-4g)

## DIPG17 H3K27M knockdown

[My Drive / Data_Share / H3K27M_KD](https://drive.google.com/drive/folders/1i4Z_da5wjLZ8y7gdY0QROi9vs1QKA57i)

| Group | Sample IDs | Track | BigWig file |
| --- | --- | --- | --- |
| WT | WT_H3K27me3_rep1 | rep1 | [WT_H3K27me3_rep1.fragments.normalized.bw](https://drive.google.com/file/d/11gpRW7yuC0H-TXWp6fIbOendzW6uOR5_/view) |
| WT | WT_H3K27me3_rep2 | rep2 | [WT_H3K27me3_rep2.fragments.normalized.bw](https://drive.google.com/file/d/1LS41nJr5kdjhbW4U7RFuW36xoL7YcAJ4/view) |
| WT | WT_H3K27me3_rep1, WT_H3K27me3_rep2 | merged | [WT_Merge.fragments.normalized.bw](https://drive.google.com/file/d/10h6peNYzL6NHAPHbcfvQVUV0l6FUpjkC/view) |
| H3K27MKD1 | H3K27MKD1_H3K27me3_rep1 | rep1 | [H3K27MKD1_H3K27me3_rep1.fragments.normalized.bw](https://drive.google.com/file/d/1t51njZDydwapWLn6SgCDcgpvikexZfVW/view) |
| H3K27MKD1 | H3K27MKD1_H3K27me3_rep2 | rep2 | [H3K27MKD1_H3K27me3_rep2.fragments.normalized.bw](https://drive.google.com/file/d/10mODCRb9AMuuw1v-SRS-v799z_xkhhPI/view) |
| H3K27MKD1 | H3K27MKD1_H3K27me3_rep1, H3K27MKD1_H3K27me3_rep2 | merged | [H3K27MKD1_Merge.fragments.normalized.bw](https://drive.google.com/file/d/1qeJib--lKrPyPj4moG-yoCRCAastXoLe/view) |
| H3K27MKD2 | H3K27MKD2_H3K27me3_rep1 | rep1 | [H3K27MKD2_H3K27me3_rep1.fragments.normalized.bw](https://drive.google.com/file/d/1bXtnZnb_IocHUN6QSh53hMbRBgxeRRJE/view) |
| H3K27MKD2 | H3K27MKD2_H3K27me3_rep2 | rep2 | [H3K27MKD2_H3K27me3_rep2.fragments.normalized.bw](https://drive.google.com/file/d/13r2JiiXSV4kzm1U8qy9q7zzk_WnvUjKQ/view) |
| H3K27MKD2 | H3K27MKD2_H3K27me3_rep1, H3K27MKD2_H3K27me3_rep2 | merged | [H3K27MKD2_Merge.fragments.normalized.bw](https://drive.google.com/file/d/1DPkJ8yGY6l6eid45duDF49K5LYCHm7YB/view) |

## PPC H3K27M overexpression

[My Drive / Data_Share / PPC_OE](https://drive.google.com/drive/folders/1LbCSv1DoDKtfQPa91f6M4H152EShIzIB)

| Group | Sample IDs | Track | BigWig file |
| --- | --- | --- | --- |
| H3WT | EV1 | rep1 | [PPC_H3WT_H3K27me3_rep1.bw](https://drive.google.com/file/d/1t7lfI4_LQBchWk4tLm3PfdXvuC3OtBsJ/view) |
| H3WT | EV2 | rep2 | [PPC_H3WT_H3K27me3_rep2.bw](https://drive.google.com/file/d/11i2VLXM1vTaLGamyYOHpeQpGdJa54e0w/view) |
| H3WT | EV1, EV2 | merged | [PPC_H3WT_H3K27me3_merged.bw](https://drive.google.com/file/d/1oqTxR6hy5CFeiVUEsGxSVcQrKSckPgr5/view) |
| H3K27MOE | OE1 | rep1 | [PPC_H3K27MOE_H3K27me3_rep1.bw](https://drive.google.com/file/d/1TxcwMARrRDhnzJ_AvFNuPKPHvqyH00IT/view) |
| H3K27MOE | OE2 | rep2 | [PPC_H3K27MOE_H3K27me3_rep2.bw](https://drive.google.com/file/d/1YCrCrXaoW_gzknUj7dX9lw34B3uUYJzB/view) |
| H3K27MOE | OE1, OE2 | merged | [PPC_H3K27MOE_H3K27me3_merged.bw](https://drive.google.com/file/d/1UDtW8UoW39Dnz1eU2zcE885u8GCMDFIM/view) |

## IGV example for Figure 4d and 4g

Load these H3K27me3 tracks in IGV using **hg19**. 

| Panel | Label | Merged BigWig |
| --- | --- | --- |
| PPC | EV | `PPC_H3WT_H3K27me3_merged.bw` |
| PPC | OE | `PPC_H3K27MOE_H3K27me3_merged.bw` |
| DIPG17 | Ctr | `WT_Merge.fragments.normalized.bw` |
| DIPG17 | KD1 | `H3K27MKD1_Merge.fragments.normalized.bw` |
| DIPG17 | KD2 | `H3K27MKD2_Merge.fragments.normalized.bw` |

| View | hg19 locus | PPC y-axis | DIPG17 y-axis |
| --- | --- | --- | --- |
| HOXA and CREB5 (left) | `chr7:26,974,570-28,983,339` | 0–183 | 0–7,541 |
| CREB5 detail (right) | `chr7:28,280,894-28,872,809` | 0–46 | 0–197 |
