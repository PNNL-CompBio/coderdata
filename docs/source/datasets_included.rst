Datasets Included
=================

This page provides an overview of the datasets included in CoderData version 2.4. This package collects 18 diverse sets of paired molecular datasets with corresponding drug sensitivity data. All data here is reprocessed and standardized so it can be easily used as a benchmark dataset for drug response prediction machine learning models.

The dataset files are in csv format and are available at the link below:

Figshare record: https://api.figshare.com/v2/articles/33990850

Version: 2.4

---------------------------
Dataset Overview
---------------------------
.. csv-table:: Datasets and Modalities
   :header: "Dataset", "References", "Model Type", "Sample", "Drug", "Drug Descriptor", "Experiments", "Transcriptomics", "Proteomics", "Mutations", "Copy Number"
   :widths: 12, 10, 16, 6, 7, 12, 10, 10, 10, 10, 10

   "BeatAML", "[1]_, [2]_", "ex vivo", "1022", "164", "X", "X", "X", "X", "X", ""
   "Bladder", "[3]_", "patient derived organoid; patient derived xenograft; tumor; xenograft derived organoid", "134", "50", "X", "X", "X", "", "X", "X"
   "CCLE", "[4]_", "cell line", "502", "24", "X", "X", "X", "X", "X", "X"
   "Colorectal", "[18]_", "patient derived organoid; tumor", "61", "10", "X", "X", "X", "", "X", "X"
   "CPTAC", "[5]_", "tumor", "1139", "", "", "", "X", "X", "X", "X"
   "CTRPv2", "[6]_, [7]_, [8]_", "cell line", "847", "460", "X", "X", "X", "X", "X", "X"
   "FIMM", "[9]_, [10]_", "cell line", "52", "52", "X", "X", "X", "X", "X", "X"
   "GDSC v1", "[23]_, [24]_, [25]_", "cell line", "984", "291", "X", "X", "X", "X", "X", "X"
   "GDSC v2", "[23]_, [24]_, [25]_", "cell line", "806", "169", "X", "X", "X", "X", "X", "X"
   "gCSI", "[21]_, [22]_", "cell line", "570", "43", "X", "X", "X", "X", "X", "X"
   "HCMI", "[11]_", "patient derived organoid; tumor; cell line", "2129", "", "", "", "X", "", "X", "X"
   "Liver", "[19]_", "patient derived organoid", "62", "76", "X", "X", "X", "X", "X", "X"
   "MPNST", "[12]_", "3D-MEDS; patient derived xenograft; tumor", "133", "39", "X", "X", "X", "X", "X", "X"
   "NCI60", "[13]_", "cell line", "83", "55712", "X", "X", "X", "X", "X", "X"
   "Novartis", "[20]_", "patient derived xenograft", "385", "25", "X", "X", "X", "", "X", "X"
   "Pancreatic", "[14]_", "patient derived organoid", "49", "25", "X", "X", "X", "", "X", "X"
   "PRISM", "[15]_, [16]_", "cell line", "478", "1416", "X", "X", "X", "X", "X", "X"
   "Sarcoma", "[17]_", "tumor; patient derived organoid", "36", "34", "X", "X", "X", "", "X", ""


The table above lists the datasets included in CoderData version 2.4, along with references to their original publications, counts of samples and drugs, and the types of data available for each dataset.

CoderData includes the following data:

- Model Type - the biological model the samples derive from (cell line, patient derived organoid, patient derived xenograft, tumor, ex vivo, or 3D-MEDS microtissue)
- Sample - cell lines, patient-derived samples, or patient-derived organoids
- Drug - compounds tested for sensitivity
- Drug Descriptor - molecular descriptors for each drug (Morgan fingerprints from RDKit and 2D descriptors from Mordred; see Data Processing below)
- Experiments - dose-response experiments (various metrics such as AUC, IC50, etc.)
- Transcriptomics - gene expression (in transcripts per million, TPM)
- Proteomics - protein expression, with each sample centered on its median (see Data Processing below)
- Mutations - gene mutations (variant calls)
- Copy Number - gene copy number on the DepMap scale, log2(relative copy number + 1), where 1 is diploid, plus a copy call for each gene

An "X" indicates the presence of a particular data type for the corresponding dataset.  Each sample in the datasets corresponds to either a cancer cell line, a patient-derived xenograft, or a patient-derived organoid, depending on the specific dataset.


---------------------------
Data Processing
---------------------------
Every dataset is reprocessed into the same formats, so data can be compared and combined across datasets. Genes are identified by Entrez ID, samples by ``improve_sample_id`` and drugs by ``improve_drug_id``.

- Transcriptomics - gene expression in transcripts per million (TPM). CPTAC values are kept on the log2 scale provided by the `cptac Python package <https://github.com/PayneLab/cptac>`_.
- Proteomics - each sample is centered on its median, starting from the values each source provides:

  - CCLE-based datasets (CCLE, CTRPv2, PRISM, gCSI, NCI60, FIMM): log2 ratios to a pooled reference sample, as published by Nusinow et al.; each sample is then centered on its median.
  - GDSC: Sanger's z-scored matrix, where each protein is standardized across all cell lines; each sample is then centered on its median.
  - CPTAC: log2 abundances from the `cptac Python package <https://github.com/PayneLab/cptac>`_. Each protein is centered on the log2 of its mean abundance across all ten cancer types, log2(mean(2^x)), and each sample is then centered on its median.
  - BeatAML: log2 ratios to a reference channel, before any centering or batch correction; each sample is then centered on its median.
  - MPNST: log ratios to a reference sample, as provided; each sample is then centered on its median.
  - Liver: log2 values already median-normalized by sample, as provided.

  Proteins not measured in a sample are left out, not imputed.

- Mutations - somatic variants for each gene, with variant types listed in our schema (e.g. ``Missense_Mutation``, ``Frame_Shift_Del``, ``Silent``). Novartis reports protein changes only (written as ``p.R24*``), so its frameshifts can't be split into insertions and deletions and are labeled ``Frameshift_Variant``. Variants outside a transcript, such as promoter mutations, have no transcript-level change, so their ``mutation`` value is blank.
- Copy Number - each source's values are converted to the DepMap scale, log2(relative copy number + 1), where 1 is diploid. Each value is also binned into a copy call: deep del (below 0.52), het loss (0.52 to 0.73), diploid (0.73 to 1.21), gain (1.21 to 1.42) and amp (above 1.42).
- Drugs - drug names are matched to `PubChem <https://pubchem.ncbi.nlm.nih.gov/>`_ to get each drug's structure (canonical SMILES and InChIKey), and drugs with the same structure share one ``improve_drug_id`` across datasets.
- Drug Descriptors - computed from each drug's canonical SMILES. Each drug has a ``morgan fingerprint`` (1024 bits, radius 2, from `RDKit <https://www.rdkit.org/docs/GettingStartedInPython.html#morgan-fingerprints-circular-fingerprints>`_) and about 1,600 2D descriptors from `Mordred <https://mordred-descriptor.github.io/documentation/master/descriptors.html>`_. The ``structural_descriptor`` column holds the descriptor name.
- Experiments - for datasets screened in culture (cell lines, organoids, microtissues and BeatAML's ex vivo samples), a Hill curve (Einf, EC50 and Hill slope) is fit to each sample and drug's dose-response data, and the curve metrics below are calculated from that fit. PDX datasets (MPNST and Novartis) use tumor volume metrics (ABC, LMM, mRECIST, TGI) instead. Sarcoma has only the published AUC, measured on the organoids. Its mutations were sequenced from the matched tumors and are attached to both the tumor and the organoid sample.

---------------------------
Dataset Summary Statistics
---------------------------
The following table summarizes combination counts for each dataset. This includes the number of experimental sample-drug pairs, with different molecular data types. Each column represents the number of unique combinations of samples and drugs with the specified molecular data types available.
For example, the "Sample-Drug-Transcriptomics-Mutations" column indicates the number of unique sample-drug pairs that have both transcriptomics and mutation data available. These counts let you estimate how much paired data is available for tasks like building predictive models with transcriptomics and drug response.

    .. csv-table:: Dataset Summary Statistics
       :file: _static/dataset_summary_statistics.csv
       :header-rows: 0


---------------------------------
Drug Curve Metrics Collected
---------------------------------
The following table summarizes the number of drugs associated with each dose-response metric across the datasets.

To compare drug response across datasets, use ``fit_auc``. It is calculated over the same dose range (10⁻¹⁰ to 10⁻⁴ M) for every dataset with dose-response curves, so values are on the same scale. ``auc``, ``aac`` and ``dss`` use each study's own dose range.

    .. csv-table:: Drug Curve Metrics Summary
       :file: _static/dataset_curve_metrics_wide.csv
       :header-rows: 0

Types of dose-response metrics collected include:

- AAC - Area above the response curve; the complement value of AUC.
- ABC - Area between curves, the difference between the AUC of the control and the treated cells. (PDX)
- AUC - Area under the fitted hill slope curve across all doses present. Lower AUC signifies lower levels of growth.
- delta_auc - Difference in AUC between a single drug and its combination (single-drug AUC minus combination AUC); used for MPNST treated-microtissue combination experiments.
- DSS - A multiparametric dose response value, that takes into account control and treated cells; the Drug Sensitivity Score is described in Yadav et al., 2014.
- fit_auc - Area under the fitted hill slope curve across the common interval of −log10[M], where the molar concentration ranges from 10⁻⁴ to 10⁻¹⁰.
- fit_ec50 - The fitted curve prediction of the −log10M concentration at which 50% of the maximal effect is observed.
- fit_ec50se - Standard error of the Fit_EC50 estimate.
- fit_einf - The fraction of cells that are unaffected even at an infinite dose concentration. Calculated as the lower asymptote of the hill slope function.
- fit_hs - The estimated hill slope binding cooperativity, calculated as the slope of the sigmoidal hill curve.
- fit_ic50 - The fitted curve prediction of the −log10M concentration required to reduce tumor growth by 50%.
- fit_r2 - Coefficient of determination between observed growth and the fitted hill slope curve, indicating goodness of fit.
- lmm - The resulting “time and treatment interaction” in a linear mixed model with fixed effects as time and treatment and with patient as a random effect. This indicates how much the treatment changes the slope of log(volume) over time compared to the control. (PDX)
- mRECIST - Disease status is classified into four categories: PD (progressive disease), SD (stable disease), PR (partial response), and CR (complete response). This is calculated as Day 10 percent volume change (%ΔV) and its cumulative average response under the following methods: CR if best %ΔV < −95% and avg < −40%, PR if %ΔV < −50% and avg < −20%, SD if %ΔV < +35% and avg < +30%, otherwise PD. (PDX)
- published_auc - Published Area Under the Curve
- TGI - The tumor growth inhibition (TGI) between the control and treatment time-volume curves. (PDX)



---------------------------
References
---------------------------

.. [1] Bottomly D, Long N, Schultz AR, et al. *Integrative analysis of drug response and clinical outcome in acute myeloid leukemia.* Cancer Cell. 2022;40(8):850-864.e9. doi:`10.1016/j.ccell.2022.07.002 <https://doi.org/10.1016/j.ccell.2022.07.002>`_
.. [2] Pino JC, Posso C, Joshi SK, et al. *Mapping the proteogenomic landscape enables prediction of drug response in acute myeloid leukemia.* Cell Rep Med. 2024;5(1):101359. doi:`10.1016/j.xcrm.2023.101359 <https://doi.org/10.1016/j.xcrm.2023.101359>`_
.. [3] Lee SH, Hu W, Matulay JT, et al. *Tumor Evolution and Drug Response in Patient-Derived Organoid Models of Bladder Cancer.* Cell. 2018;173(2):515-528.e17. doi:`10.1016/j.cell.2018.03.017 <https://doi.org/10.1016/j.cell.2018.03.017>`_
.. [4] Barretina J, Caponigro G, Stransky N, et al. *The Cancer Cell Line Encyclopedia enables predictive modelling of anticancer drug sensitivity.* Nature. 2012;483(7391):603-607. doi:`10.1038/nature11003 <https://doi.org/10.1038/nature11003>`_
.. [5] Lindgren CM, Adams DW, Kimball B, et al. *Simplified and Unified Access to Cancer Proteogenomic Data.* J Proteome Res. 2021;20(4):1902-1910. doi:`10.1021/acs.jproteome.0c00919 <https://doi.org/10.1021/acs.jproteome.0c00919>`_
.. [6] Rees MG, Seashore-Ludlow B, Cheah JH, et al. *Correlating chemical sensitivity and basal gene expression reveals mechanism of action.* Nat Chem Biol. 2016;12(2):109-116. doi:`10.1038/nchembio.1986 <https://doi.org/10.1038/nchembio.1986>`_
.. [7] Seashore-Ludlow B, Rees MG, Cheah JH, et al. *Harnessing Connectivity in a Large-Scale Small-Molecule Sensitivity Dataset.* Cancer Discov. 2015;5(11):1210-1223. doi:`10.1158/2159-8290.CD-15-0235 <https://doi.org/10.1158/2159-8290.CD-15-0235>`_
.. [8] Basu A, Bodycombe NE, Cheah JH, et al. *An interactive resource to identify cancer genetic and lineage dependencies targeted by small molecules.* Cell. 2013;154(5):1151-1161. doi:`10.1016/j.cell.2013.08.003 <https://doi.org/10.1016/j.cell.2013.08.003>`_
.. [9] Mpindi JP, Yadav B, Östling P, et al. *Consistency in drug response profiling.* Nature. 2016;540(7631):E5-E6. doi:`10.1038/nature20171 <https://doi.org/10.1038/nature20171>`_
.. [10] Pemovska T, Kontro M, Yadav B, et al. *Individualized systems medicine strategy to tailor treatments for patients with chemorefractory acute myeloid leukemia.* Cancer Discov. 2013;3(12):1416-1429. doi:`10.1159/2159-8290.CD-13-0350 <https://doi.org/10.1158/2159-8290.CD-13-0350>`_
.. [11] Human Cancer Models Initiative (HCMI). dbGaP accession phs001486. `https://cancer.gov/ccg/research/functional-genomics/hcmi <https://cancer.gov/ccg/research/functional-genomics/hcmi>`_
.. [12] Dehner C, Moon CI, Zhang X, et al. *Chromosome 8 gain is associated with high-grade transformation in MPNST.* JCI Insight. 2021;6(6):e146351. doi:`10.1172/jci.insight.146351 <https://doi.org/10.1172/jci.insight.146351>`_
.. [13] Shoemaker RH. *The NCI60 human tumour cell line anticancer drug screen.* Nat Rev Cancer. 2006;6(10):813-823. doi:`10.1038/nrc1951 <https://doi.org/10.1038/nrc1951>`_
.. [14] Tiriac H, Belleau P, Engle DD, et al. *Organoid Profiling Identifies Common Responders to Chemotherapy in Pancreatic Cancer.* Cancer Discov. 2018;8(9):1112-1129. doi:`10.1158/2159-8290.CD-18-0349 <https://doi.org/10.1158/2159-8290.CD-18-0349>`_
.. [15] Corsello SM, Nagari RT, Spangler RD, et al. *Discovering the anti-cancer potential of non-oncology drugs by systematic viability profiling.* Nat Cancer. 2020;1(2):235-248. doi:`10.1038/s43018-019-0018-6 <https://doi.org/10.1038/s43018-019-0018-6>`_
.. [16] Yu C, Mannan AM, Yvone GM, et al. *High-throughput identification of genotype-specific cancer vulnerabilities in mixtures of barcoded tumor cell lines.* Nat Biotechnol. 2016;34(4):419-423. doi:`10.1038/nbt.3460 <https://doi.org/10.1038/nbt.3460>`_
.. [17] Al Shihabi A, Tebon PJ, Nguyen HTL, et al. *The landscape of drug sensitivity and resistance in sarcoma.* Cell Stem Cell. 2024;31(10):1524-1542.e4. doi:`10.1016/j.stem.2024.08.010 <https://doi.org/10.1016/j.stem.2024.08.010>`_
.. [18] van de Wetering M, Francies HE, Francis JM, et al. *Prospective derivation of a living organoid biobank of colorectal cancer patients.* Cell. 2015;161(4):933-945. doi:`10.1016/j.cell.2015.03.053 <https://doi.org/10.1016/j.cell.2015.03.053>`_
.. [19] Ji S, Feng L, Fu Z, et al. *Pharmaco-proteogenomic characterization of liver cancer organoids for precision oncology.* Sci Transl Med. 2023;15(706):eadg3358. doi:`10.1126/scitranslmed.adg3358 <https://doi.org/10.1126/scitranslmed.adg3358>`_
.. [20] Gao H, Korn JM, Ferretti S, et al. *High-throughput screening using patient-derived tumor xenografts to predict clinical trial drug response.* Nat Med. 2015;21(11):1318–1325. doi:`10.1038/nm.3954 <https://doi.org/10.1038/nm.3954>`_
.. [21] Haverty PM, Lin E, Tan J, et al. *Reproducible pharmacogenomic profiling of cancer cell line panels.* Nature. 2016;533(7603):333–337. doi:`10.1038/nature17987 <https://doi.org/10.1038/nature17987>`_
.. [22] Klijn C, Durinck S, Stawiski EW, et al. *A comprehensive transcriptional portrait of human cancer cell lines.* Nat Biotechnol. 2015;33(3):306–312. doi:`10.1038/nbt.3080 <https://doi.org/10.1038/nbt.3080>`_
.. [23] Garnett MJ, Edelman EJ, Heidorn SJ, et al. *Systematic identification of genomic markers of drug sensitivity in cancer cells.* Nature. 2012;483(7391):570–575. doi:`10.1038/nature11005 <https://doi.org/10.1038/nature11005>`_
.. [24] Iorio F, Knijnenburg TA, Vis DJ, et al. *A Landscape of Pharmacogenomic Interactions in Cancer.* Cell. 2016;166(3):740–754. doi:`10.1016/j.cell.2016.06.017 <https://doi.org/10.1016/j.cell.2016.06.017>`_
.. [25] Yang W, Soares J, Greninger P, et al. *Genomics of Drug Sensitivity in Cancer (GDSC): a resource for therapeutic biomarker discovery in cancer cells.* Nucleic Acids Res. 2013;41(Database issue):D955–D961. doi:`10.1093/nar/gks1111 <https://doi.org/10.1093/nar/gks1111>`_


