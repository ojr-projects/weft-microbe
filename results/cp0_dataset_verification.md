# CP0 Live Dataset Verification Report (`weft-microbe`)

- **Generated (UTC):** `2026-12-02T10:57:45Z`
- **Generator Script:** `pilot/cp0_verify_datasets.py`
- **Vault Guard:** `VAULT_FINAL` files (`BC*`, `kp_*`) were never opened.

## 1. Zenodo Candidates (Pillar 1)

### Zenodo `15165726` — Comprehensive comparison of the third-generation sequencing tools for bacterial 6mA profiling
- **Status:** `OK` | **DOI:** `10.5281/zenodo.15165726` | **Files:** `64` | **Total Size:** `21923.01 MB`
- **Throughput probe (`Psph_dorado_downsample_18_6mA.bed`):** `1.007 MB/s` (HTTP `206`, `524288` bytes in `0.497s`)

**Programmatic Pillar 1 Subset Sizes (Computed Directly from Zenodo API):**

| Split Subset | Files | Total (MB) | Missing |
|---|---:|---:|---|
| `DEV_Psph_k12` | 11 | 1800.24 | `[]` |
| `DEV_ecoli_optional` | 4 | 861.26 | `[]` |
| `VAL_DEV_DC3000` | 4 | 610.73 | `[]` |
| `VAULT_FINAL_BC_kp` | 8 | 1561.36 | `[]` |

**`DEV` / `VAL_DEV` File Header & Contig Probes (Vault Never Opened):**

| File | Tab Cols | Contigs in Head | First Data Line Excerpt |
|---|---|---|---|
| `Psph_WT_dorado.bed` | `[18]` | `['refseq|NC_005773.3|chromosome']` | `refseq\|NC_005773.3\|chromosome	2	3	a	83	+	2	3	255,0,0	83	0.00	0	83	0	0	1	0	0` |
| `Psph_WGA_Dorado.bed` | `[18]` | `['refseq|NC_005773.3|chromosome']` | `refseq\|NC_005773.3\|chromosome	2	3	a	128	+	2	3	255,0,0	128	1.56	2	126	0	0	1	0	0` |
| `Psph_∆hsdMSR_dorado.bed` | `[18]` | `['refseq|NC_005773.3|chromosome']` | `refseq\|NC_005773.3\|chromosome	2	3	a	60	+	2	3	255,0,0	60	1.67	1	59	0	0	0	0	0` |
| `Psph_WT_SMRT.gff` | `[9]` | `['refseq|NC_005773.3|chromosome']` | `##gff-version 3` |
| `Psph_WT_m6A.gff` | `[15]` | `['refseq|NC_005773.3|chromosome']` | `##source-commandline /diskd/lubeifang/SMRT13/install/smrtlink-release_13.0.0.207600/bundle` |
| `Psph_WGA_SMRT.gff` | `[9]` | `['chromosome']` | `##gff-version 3` |
| `k12_dorado.bed` | `[18]` | `['NC_000913']` | `NC_000913	0	1	a	50	+	0	1	255,0,0	50	0.00	0	50	0	0	1	0	0` |
| `k12WGA_dorado.bed` | `[18]` | `['NC_000913']` | `NC_000913	0	1	a	36	+	0	1	255,0,0	36	0.00	0	36	0	0	1	0	0` |
| `ecoli_WT_6mA.bed` | `[18]` | `['ecoli1_980_2_tig00000001_pilon_pilon_pilon']` | `ecoli1_980_2_tig00000001_pilon_pilon_pilon	1	2	a	1	-	1	2	255,0,0	1	0.00	0	1	0	0	0	0	0` |
| `ecoli_SMRT.gff` | `[]` | `[]` | `##gff-version 3` |
| `DC3000WT_Dorado.bed` | `[18]` | `['NC_004578.1']` | `NC_004578.1	1	2	a	135	-	1	2	255,0,0	135	0.00	0	135	0	0	0	0	0` |
| `DC3000WT_SMRT.gff` | `[9]` | `['NC_004578.1']` | `##gff-version 3` |

### Zenodo `10964193` — Nanomotif: Identification and Exploitation of DNA Methylation Motifs in Metagenomes using Oxford Nanopore Sequencing
- **Status:** `OK` | **DOI:** `10.5281/zenodo.10964193` | **Files:** `8` | **Total Size:** `541.76 MB`
- **Throughput probe (`e_coli_K12.zip`):** `1.046 MB/s` (HTTP `206`, `524288` bytes in `0.478s`)

## 2. Companion Publication & Repository Verification

- **PubMed 6mA study:** `ok=False` | PMID `[]` | Journal `None` (`None`) | IDs `None`
- **`LuBeifang_TGS_6mA_files`:** `ok=True` | entries `['LICENCE.txt', 'README.md', 'main_code', 'readme_fig']`
- **`zfmandell_Term_seq_files`:** `ok=True` | entries `['LICENSE', 'README.md', 'TE_calc.py', 'local_peak.py', 'positional_slope.py', 'rev_inverse.py']`

## 3. NCBI GEO Candidates (Pillar 2)

### `GSE95211` — Evolutionary Convergence of Pathway-specific Enzyme Expression Stoichiometry
- **Status:** `OK` | **Samples:** `21` | **Organisms:** Bacillus subtilis subsp. subtilis str. 168, Caulobacter vibrioides, Escherichia coli str. K-12 substr. MG1655, Vibrio natriegens NBRC 15636 = ATCC 14048 = DSM 759
- **Throughput probe (`GSE95211_RAW.tar`):** `0.789 MB/s` (HTTP `206`, total `258846720` bytes)
- **FTP Suppl files:** `GSE95211_RAW.tar` (247M), `filelist.txt` (12K)
- **`filelist.txt` sample (first 8 lines):**
  - `#Archive/File	Name	Time	Size	Type`
  - `Archive	GSE95211_RAW.tar	03/29/2018 09:33:13	258846720	TAR`
  - `File	GSM2500125_Bacillus_subtilis_ribosome_profiling_LB_pooled_f.wig.gz	02/22/2017 13:44:25	4803626	WIG`
  - `File	GSM2500125_Bacillus_subtilis_ribosome_profiling_LB_pooled_r.wig.gz	02/22/2017 13:44:27	4548069	WIG`
  - `File	GSM2500126_Vibrio_natriegens_ribosome_profiling_MOPS_comp_3NaCl_chr1_f.wig.gz	02/22/2017 13:44:27	670504	WIG`
  - `File	GSM2500126_Vibrio_natriegens_ribosome_profiling_MOPS_comp_3NaCl_chr1_r.wig.gz	02/22/2017 13:44:27	518601	WIG`
  - `File	GSM2500126_Vibrio_natriegens_ribosome_profiling_MOPS_comp_3NaCl_chr2_f.wig.gz	02/22/2017 13:44:27	110668	WIG`
  - `File	GSM2500126_Vibrio_natriegens_ribosome_profiling_MOPS_comp_3NaCl_chr2_r.wig.gz	02/22/2017 13:44:27	97033	WIG`

### `GSE188366` — Rho stimulates both Rho-dependent and intrinsic termination in Bacillus subtilis
- **Status:** `OK` | **Samples:** `32` | **Organisms:** Bacillus subtilis
- **Throughput probe (`GSE188366_RAW.tar`):** `0.03 MB/s` (HTTP `206`, total `1792000` bytes)
- **FTP Suppl files:** `GSE188366_RAW.tar` (1.7M), `filelist.txt` (2.5K)
- **`filelist.txt` sample (first 8 lines):**
  - `#Archive/File	Name	Time	Size	Type`
  - `Archive	GSE188366_RAW.tar	08/13/2022 14:13:37	1792000	TAR`
  - `File	GSM5678284_WT_1_Term-ends.bedgraph.gz	11/07/2021 18:25:08	61453	BEDGRAPH`
  - `File	GSM5678285_WT_2_Term-ends.bedgraph.gz	11/07/2021 18:25:08	56843	BEDGRAPH`
  - `File	GSM5678286_WT_3_Term-ends.bedgraph.gz	11/07/2021 18:25:08	61681	BEDGRAPH`
  - `File	GSM5678287_G_1_Term-ends.bedgraph.gz	11/07/2021 18:25:08	37251	BEDGRAPH`
  - `File	GSM5678288_G_2_Term-ends.bedgraph.gz	11/07/2021 18:25:08	42459	BEDGRAPH`
  - `File	GSM5678289_G_3_Term-ends.bedgraph.gz	11/07/2021 18:25:08	34726	BEDGRAPH`

### `GSE154522` — NusG is an intrinsic transcription termination factor that stimulates motility and cooperatively coordinates global gene expression with NusA
- **Status:** `OK` | **Samples:** `8` | **Organisms:** Bacillus subtilis
- **Throughput probe (`GSE154522_RAW.tar`):** `0.792 MB/s` (HTTP `206`, total `115947520` bytes)
- **FTP Suppl files:** `GSE154522_RAW.tar` (111M), `filelist.txt` (1.4K)
- **`filelist.txt` sample (first 8 lines):**
  - `#Archive/File	Name	Time	Size	Type`
  - `Archive	GSE154522_RAW.tar	04/20/2021 17:10:52	115947520	TAR`
  - `File	GSM4672499_WT_1_final_coverage.bedgraph.gz	07/15/2020 16:49:55	13370051	BEDGRAPH`
  - `File	GSM4672499_WT_1_final_peaks.bedgraph.gz	07/15/2020 16:49:55	28277	BEDGRAPH`
  - `File	GSM4672500_dA_1_final_coverage.bedgraph.gz	07/15/2020 16:49:59	16366179	BEDGRAPH`
  - `File	GSM4672500_dA_1_final_peaks.bedgraph.gz	07/15/2020 16:49:59	34478	BEDGRAPH`
  - `File	GSM4672501_dG_1_final_coverage.bedgraph.gz	07/15/2020 16:50:02	12377032	BEDGRAPH`
  - `File	GSM4672501_dG_1_final_peaks.bedgraph.gz	07/15/2020 16:50:02	29459	BEDGRAPH`

### `GSE67058` — NusA-dependent Transcription Termination Prevents Global Misregulation of Gene Expression
- **Status:** `OK` | **Samples:** `12` | **Organisms:** Bacillus subtilis
- **Throughput probe (`GSE67058_RAW.tar`):** `0.8 MB/s` (HTTP `206`, total `181135360` bytes)
- **FTP Suppl files:** `GSE67058_RAW.tar` (173M), `GSE67058_deseq-diffExp-vals.txt.gz` (273K), `GSE67058_edgePro_counts.txt.gz` (105K), `GSE67058_terminators.txt.gz` (63K), `filelist.txt` (2.0K)
- **`filelist.txt` sample (first 8 lines):**
  - `#Archive/File	Name	Time	Size	Type`
  - `Archive	GSE67058_RAW.tar	01/02/2016 06:53:54	181135360	TAR`
  - `File	GSM1637661_Plus_NusA_1.bedgraph.gz	03/19/2015 09:05:09	14926340	BEDGRAPH`
  - `File	GSM1637661_Plus_NusA_1_oligo.bedgraph.gz	03/19/2015 09:05:09	1464882	BEDGRAPH`
  - `File	GSM1637662_Plus_NusA_2.bedgraph.gz	03/19/2015 09:05:12	12868117	BEDGRAPH`
  - `File	GSM1637662_Plus_NusA_2_oligo.bedgraph.gz	03/19/2015 09:05:12	1033122	BEDGRAPH`
  - `File	GSM1637663_Plus_NusA_3.bedgraph.gz	03/19/2015 09:05:15	12420875	BEDGRAPH`
  - `File	GSM1637663_Plus_NusA_3_oligo.bedgraph.gz	03/19/2015 09:05:15	811586	BEDGRAPH`
- **Header probe `GSE67058_terminators.txt.gz`:** cols=`[11]`, lines=`['POT\tStrand\tRelative position\t%T (+ NusA)\t%T (– NusA)\tΔ%T\tp-value\tTerminator identified\tU-tract (9 nt)\tΔG (kCal/mol)\tHairpin mismatch', '1839\t+\tdnaA+89nt\t71.26\t25.51\t45.75\t4.80E-06\tUCGGAAGUCAUACACAGUCUGUCCACAUGUGGAUAGGCUGUGUUUCCUGU\tUUUCCUGUC\t-20.7\t-', '3113\t+\tdnaN+38nt\t81.23\t38.34\t42.89\t2.20E-06\tAGAACCUAUUAAUCCGAUACACUGCUGCCGACCCGUCGGCAGCUUUUCUA\tUUUUCUAUU\t-15\t-']`

### `GSE109766` — High-resolution RNA 3’-ends mapping of bacterial rho-dependent transcripts
- **Status:** `OK` | **Samples:** `3` | **Organisms:** Escherichia coli
- **Throughput probe (`GSE109766_ecoli_termseq_rep1-3.counts_per_position.txt.gz`):** `0.813 MB/s` (HTTP `206`, total `1067437` bytes)
- **FTP Suppl files:** `GSE109766_ecoli_termseq_rep1-3.counts_per_position.txt.gz` (1.0M)

### `GSE147611` — Nascent RNA sequencing identifies a widespread sigma70-dependent pausing regulated by Gre factors in bacteria
- **Status:** `OK` | **Samples:** `14` | **Organisms:** Escherichia coli str. K-12 substr. W3110
- **Throughput probe (`GSE147611_betaprime_WT_RNET-seq_rep1_5prime_R1_negative_strand.wig.gz`):** `0.812 MB/s` (HTTP `206`, total `1219062` bytes)
- **FTP Suppl files:** `GSE147611_betaprime_WT_RNET-seq_rep1_5prime_R1_negative_strand.wig.gz` (1.2M), `GSE147611_betaprime_WT_RNET-seq_rep1_5prime_R1_positive_strand.wig.gz` (1.1M), `GSE147611_betaprime_greAB-_RNET-seq_rep1_5prime_R1_negative_strand.wig.gz` (1.2M), `GSE147611_betaprime_greAB-_RNET-seq_rep1_5prime_R1_positive_strand.wig.gz` (1.2M), `GSE147611_sigma70WT_RNET-seq_rep1_5prime_R1_negative_strand.wig.gz` (1.1M), `GSE147611_sigma70WT_RNET-seq_rep1_5prime_R1_positive_strand.wig.gz` (1.0M), `GSE147611_sigma70WT_and_sigma70greAB-_TPM.csv.gz` (155K), `GSE147611_sigma70greAB-_RNET-seq_rep1_5prime_R1_negative_strand.wig.gz` (586K), `GSE147611_sigma70greAB-_RNET-seq_rep1_5prime_R1_positive_strand.wig.gz` (565K)

## 4. NCBI RefSeq Reference Genomes (Null Panel + DEV / VAL_DEV References)

| Species | Assembly | Role | Replicons | FASTA (MB) | Speed (MB/s) | Status |
|---|---|---|---|---:|---:|---|
| `Streptomyces_coelicolor_A3_2` | `GCF_000203835.1_ASM20383v1` | CP0 null (~72% GC, linear chromosome) | AL645882.2:NC_003888.3 (8667507 bp), SCP1:NC_003903.1 (356023 bp), SCP2:NC_003904.1 (31317 bp) | 2.42 | 0.466 | `OK` |
| `Escherichia_coli_K12_MG1655` | `GCF_000005845.2_ASM584v2` | CP0 null + Pillar 1 k12 + Pillar 2A DEV (~51% GC) | U00096.3:NC_000913.3 (4641652 bp) | 1.32 | 0.468 | `OK` |
| `Bacillus_subtilis_168` | `GCF_000009045.1_ASM904v1` | CP0 null + Pillar 2A VAL_DEV / Pillar 2B (~43.5% GC) | AL009126.3:NC_000964.3 (4215606 bp), 1:na (4215606 bp) | 1.19 | 0.464 | `OK` |
| `Clostridioides_difficile_630` | `GCF_000009205.2_ASM920v2` | CP0 null (~29% GC) | AM180355.1:NC_009089.1 (4290252 bp), pCD630:NC_008226.2 (7881 bp) | 1.16 | 0.476 | `OK` |
| `Mycoplasma_capricolum_ATCC_27343` | `GCF_000012765.1_ASM1276v1` | CP0 null (~24% GC) | CP000123.1:NC_007633.1 (1010023 bp) | 0.26 | 0.476 | `OK` |
| `Pseudomonas_syringae_1448A_Psph` | `GCF_000012205.1_ASM1220v1` | Pillar 1 DEV reference (NC_005773.3) | CP000058.1:NC_005773.3 (5928787 bp), large plasmid:NC_007274.1 (131950 bp), small plasmid:NC_007275.1 (51711 bp) | 1.72 | 0.468 | `OK` |
| `Pseudomonas_syringae_DC3000` | `GCF_000007805.1_ASM780v1` | Pillar 1 VAL_DEV reference (NC_004578.1) | AE016853.1:NC_004578.1 (6397126 bp), pDC3000A:NC_004633.1 (73661 bp), pDC3000B:NC_004632.1 (67473 bp) | 1.84 | 0.46 | `OK` |

