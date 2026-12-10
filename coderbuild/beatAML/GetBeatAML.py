import synapseclient
import pandas as pd
import os
import re
import wget
from synapseclient import Project, Folder, File, Link
import requests
import numpy as np
import subprocess
import argparse
import time
import pubchem_retrieval as pr
from normalize_proteomics import center_samples


def retrieve_figshare_data(url):
    """
    Retrieve data from a given figshare URL and identify the downloaded file by its name.

    This function uses the wget tool to download a file from the provided figshare URL.
    By comparing the directory contents before and after the download, 
    it identifies the newly downloaded file's name.

    Parameters
    ----------
    url : str
        The figshare URL pointing to the data to be downloaded.

    Returns
    -------
    str
        Name of the downloaded file, e.g., "genes.csv".
    """
    files_0 = os.listdir()
    wget.download(url)
    files_1 = os.listdir()
    new_file = str(next(iter(set(files_1) - set(files_0))))
    return new_file

def remove_sixth_from_last_quote(s):
    """
    Modify an incorrectly formatted file. 
    """
    reversed_s = s[::-1]  # Reverse the string
    count = 0
    index_to_remove = None
    for i, char in enumerate(reversed_s):
        if char == '"':
            count += 1
        if count == 6:
            index_to_remove = i
            break
    # Remove the 6th occurrence of the quote character
    if index_to_remove is not None:
        reversed_s = reversed_s[:index_to_remove] + reversed_s[index_to_remove+1:]
    return reversed_s[::-1]  # Reverse again to obtain the original order

def modify_patient_file(file_path):
    """
    Modify an incorrectly formatted file. 
    """
    with open(file_path, 'r', encoding='ISO-8859-1') as f:
        lines = f.readlines()
    # Modify the 110th line (0-based index is 109)
    lines[109] = remove_sixth_from_last_quote(lines[109])
    with open(file_path, 'w', encoding='utf-8') as f:
        f.writelines(lines)
        
def generate_samples_file(prev_samples_path):
    """
    Generate samples file by reading, processing and merging multiple source files.

    This function reads two Excel files, processes the contained data,
    and generates a combined sample file in CSV format.

    Returns
    -------
    pd.DataFrame
        A DataFrame containing the combined samples data.
    """

    # Read the beataml_waves1to4_sample_mapping.xlsx file
    beataml_samples = pd.read_excel('beataml_waves1to4_sample_mapping.xlsx')
    additional_samples = beataml_samples[~beataml_samples['rna_control'].isin(['No', '']) & pd.notna(beataml_samples['rna_control'])]
    
    # Map rna_control to common_name and retain columns LabId, dbgap_rnaseq_sample
    additional_samples = additional_samples[['labId', 'dbgap_rnaseq_sample', 'rna_control']]

    # Read the other file
    mapped_info = pd.read_excel('1-s2.0-S1535610822003129-mmc2.xlsx', skiprows=1)

    # Merge with the original samples on dbgap_rnaseq_sample
    original_samples = mapped_info.merge(beataml_samples, on="dbgap_rnaseq_sample", how="inner")

    # Concatenate the original samples and the additional samples
    full_samples = pd.concat([original_samples, additional_samples], ignore_index=True)

    full_samples = full_samples[["labId", "specificDxAtInclusion", "specimenType","rna_control"]]
    full_samples['common_name'] = np.where(full_samples['specimenType'].isna(), full_samples['rna_control'], full_samples['specimenType'])
    full_samples.drop(columns=["specimenType","rna_control"], inplace=True)
    full_samples.rename(columns={"labId": "other_id"}, inplace=True)
    full_samples.rename(columns={"specificDxAtInclusion": "other_names"}, inplace=True)
    full_samples['other_names'] = full_samples['other_names'].fillna('Control')
    full_samples["cancer_type"] = "Acute Myeloid Leukaemia"
    full_samples["model_type"] = "ex vivo"
    full_samples["other_id_source"] = "beatAML"
    full_samples.drop_duplicates(subset='other_id', keep='first', inplace=True)
    
    prot_sample_file = 'PNNL_clinical_summary_12_08_2021_updated_OS_4patients_02_28_2022.txt'
    modify_patient_file(prot_sample_file)
    prot_samples = pd.read_csv(prot_sample_file, delimiter=' ', skipinitialspace=True, encoding='ISO-8859-1', quotechar='"')
    prot_samples = prot_samples[["labId","specificDxAtInclusion","specimenType"]]
    prot_samples.rename(columns={"labId": "other_id"}, inplace=True)
    prot_samples.rename(columns={"specificDxAtInclusion": "other_names"}, inplace=True)
    prot_samples.rename(columns={"specimenType": "common_name"}, inplace=True)
    prot_samples["cancer_type"] = "Acute Myeloid Leukaemia"
    prot_samples["model_type"] = "ex vivo"
    prot_samples["other_id_source"] = "beatAML"
    
    all_samples = pd.concat([prot_samples, full_samples])
    all_samples['species'] = 'Homo sapiens (Human)'
    if prev_samples_path == "":
        maxval = 0
    else:
        _prev = pd.read_csv(prev_samples_path)
        _max = _prev['improve_sample_id'].max()
        maxval = int(_max) if pd.notna(_max) else 0
    mapping = {labId: i for i, labId in enumerate(all_samples['other_id'].unique(), start=(int(maxval)+1))}
    all_samples['improve_sample_id'] = all_samples['other_id'].map(mapping)
    all_samples.insert(1, 'improve_sample_id', all_samples.pop('improve_sample_id'))
    all_samples.drop_duplicates(inplace=True)
    all_samples.to_csv("/tmp/beataml_samples.csv", index=False)
    return all_samples


def map_exp_to_improve(exp_path):#df,improve_map_file):
    """
    Map 'sample_id' in the given dataframe to 'improve_sample_id' using a provided mapping file.

    Parameters
    ----------
    df : pd.DataFrame
        Dataframe containing 'sample_id' which needs mapping.
    improve_map_file : str
        Path to the CSV file containing the mapping between 'sample_id' and 'improve_sample_id'.

    Returns
    -------
    pd.DataFrame
        Mapped dataframe with 'improve_sample_id' added and 'sample_id' removed.
    """
    mapped_df = pd.read_csv(exp_path,sep='\t')
    mapped_df['source'] = 'synapse'
    mapped_df['study'] = 'BeatAML'
    return mapped_df


def map_and_combine(df, data_type, entrez_map_file, improve_map_file, map_file=None):
    """
    Map the sample ids, combine dataframes and output the merged dataframe based on the given data type.

    Parameters
    ----------
    df : pd.DataFrame
        Dataframe containing data which needs to be mapped and combined.
    data_type : str
        String specifying the type of data ('expression' or 'mutation').
    entrez_map_file : str
        Path to the file containing mapping from gene name to entrez gene id.
    improve_map_file : str
        Path to the file containing mapping between 'sample_id' and 'improve_sample_id'.
    map_file : str, optional
        Additional mapping file required based on the data type. Default is None.

    Returns
    -------
    pd.DataFrame
        Mapped and combined dataframe.
    """
    # Load mapping files
    genes = pd.read_csv(entrez_map_file)          # Map gene_name to entrez_id
    improve = pd.read_csv(improve_map_file)        # Map sample_id to improve_sample_id
    if map_file:
        mapped_ids = pd.read_excel(map_file)
    
    # Process each dataframe based on its data_type
    if data_type == "transcriptomics":
        df['Gene'] = df['Gene'].str.replace(r'\.\d+$', '', regex=True)
        mapped_df = df.merge(genes, left_on='Gene', right_on='other_id', how='left').reindex(
                        columns=['transcriptomics', 'entrez_id', "sample_id","Gene"])
        mapped_df = mapped_df.merge(mapped_ids[['dbgap_rnaseq_sample', 'labId']], 
                         left_on='sample_id', 
                         right_on='dbgap_rnaseq_sample', 
                         how='left')
        mapped_df.drop(columns=['sample_id', 'dbgap_rnaseq_sample'], inplace=True)

        mapped_df.rename(columns={'labId': 'sample_id'}, inplace=True)
    
    elif data_type == "mutations":
        df = df[['dbgap_sample_id','hgvsc', 'hgvsp', 'gene', 'variant_classification','t_vaf', 'refseq', 'symbol']]
        mapped_df = df.merge(genes, left_on='symbol', right_on='gene_symbol', how='left').reindex(
                        columns=['hgvsc', 'entrez_id', "dbgap_sample_id","variant_classification"])
        mapped_df = mapped_df.merge(mapped_ids[['dbgap_dnaseq_sample', 'labId']], 
                         left_on='dbgap_sample_id', 
                         right_on='dbgap_dnaseq_sample', 
                         how='left')

        mapped_df.rename(columns={"hgvsc": "mutation"}, inplace=True)
        mapped_df.rename(columns={"labId": "sample_id"}, inplace=True)
        mapped_df.rename(columns={"Entrez_Gene_Id": "entrez_id"}, inplace=True)
        
        #remove (gene) information preceeding the colon - this formats it like other datasets.
        mapped_df["mutation"] = mapped_df["mutation"].astype(str).str.split(":", n=1).str[-1]

        variant_mapping = {
            'missense_variant': 'Missense_Mutation',
            'stop_gained': 'Nonsense_Mutation',
            'inframe_deletion': 'In_Frame_Del',
            'splice_acceptor_variant': 'Splice_Site',
            'splice_donor_variant': 'Splice_Site',
            'start_lost': 'Translation_Start_Site',
            'inframe_insertion': 'In_Frame_Ins',
            'stop_lost': 'Nonstop_Mutation'
        }

        # Other datasets split these by indel type; HGVS dup/ins add bases, del removes them
        # (protein_altering_variant here is in-frame insertions, e.g. c.283_284insGCG)
        vc = mapped_df['variant_classification']
        is_ins = mapped_df['mutation'].str.contains("dup|ins") & ~mapped_df['mutation'].str.contains("del")
        indel_class = pd.Series(None, index=mapped_df.index, dtype=object)
        indel_class[(vc == 'frameshift_variant') & is_ins] = 'Frame_Shift_Ins'
        indel_class[(vc == 'frameshift_variant') & ~is_ins] = 'Frame_Shift_Del'
        indel_class[(vc == 'protein_altering_variant') & is_ins] = 'In_Frame_Ins'
        indel_class[(vc == 'protein_altering_variant') & ~is_ins] = 'In_Frame_Del'
        mapped_df['variant_classification'] = vc.map(variant_mapping).fillna(indel_class)

    elif data_type == "proteomics":
        mapped_ids['sampleID'] = mapped_ids['sampleID'].str.split('_').apply(lambda x: x[2])
        mapped_ids.rename(columns={"sampleID": "id"}, inplace=True)
        mapped_ids = mapped_ids.reindex(columns=['labId', "id"])        
        df = df.merge(mapped_ids,
                      left_on='id',
                      right_on='id',
                      how='left')
        df = df.reindex(columns=["Protein", "proteomics", "labId"])
        mapped_df = df.merge(genes,
                             left_on='Protein',
                             right_on='gene_symbol',
                             how='left').reindex(
            columns=['proteomics', 'entrez_id', 'labId'])
        mapped_df.rename(
            columns={
                "labId": "sample_id",
            },
            inplace=True
        )
        
    mapped_df = pd.merge(mapped_df, improve[['other_id', 'improve_sample_id']], 
                         left_on='sample_id', 
                         right_on='other_id',
                         how='left')
    mapped_df.insert(0, 'improve_sample_id', mapped_df.pop('improve_sample_id'))
    
    # Replace NaNs, round values, and convert to integers for specified columns
    columns_to_convert = ['improve_sample_id', 'entrez_id']
    mapped_df[columns_to_convert] = mapped_df[columns_to_convert].fillna(0).round().astype('int32')
    
    mapped_df['source'] = 'synapse'
    mapped_df['study'] = 'BeatAML'
    mapped_df =mapped_df.drop_duplicates()

    final_dataframe = mapped_df.dropna()
    return final_dataframe


def _lookup(drug_df, map_df, value_col):
    """
    Return value_col for each drug row, looked up by dbgap_rnaseq_sample and
    falling back to dbgap_dnaseq_sample. Rows with a missing key, and map rows
    with a missing key, never match.
    """
    result = pd.Series(pd.NA, index=drug_df.index, dtype=object)
    for key in ('dbgap_rnaseq_sample', 'dbgap_dnaseq_sample'):
        lut = map_df.dropna(subset=[key]).drop_duplicates(subset=[key]).set_index(key)[value_col]
        result = result.combine_first(drug_df[key].map(lut))
    return result


def resolve_drug_names(names, drug_df):
    """
    Map raw inhibitor names onto chem_name values present in the drugs file.

    Raw names such as "afatinib (bibw-2992)" carry an alias in parentheses
    that is not itself a chem_name. Exact matches are kept; otherwise the name
    without the parenthetical is tried, then the alias. Unmatched names are
    returned unchanged and drop out at the drug merge.
    """
    known = set(drug_df['chem_name'].str.lower())
    resolved = {}
    for name in pd.unique(names):
        candidates = [name, re.sub(r'\s*\(.*\)\s*$', '', name).strip()]
        candidates += re.findall(r'\((.*?)\)', name)
        resolved[name] = next((c for c in candidates if c in known), name)
    return names.map(resolved)


def generate_raw_drug_file(original_drug_file, sample_mapping_file, updated_raw_drug_file, wave_file):
    """
    Generate the formatted raw drug file to input into the curve fitting algorithm.
    Outputs {updated_raw_drug_file}.0 into the local directory

    Parameters
    ----------
    original_drug_file : str
        File path to the original unaltered drug file.
    sample_mapping_file : str
        File path to the sample mapping. Used to get labID which later maps to improve.
    updated_raw_drug_file : str
        File path to the newly generated raw drug file.
    wave_file: Supplimentary file with wave information
    Returns
    -------
    None
    """
    raw_drug = pd.read_csv(original_drug_file, sep="\t")
    drug_mod = raw_drug.rename(columns={"well_concentration": "DOSE",
                                        "normalized_viability": "GROWTH",
                                        "inhibitor": "DRUG"})
    drug_mod['DRUG'] = [a.lower() for a in drug_mod['DRUG']]
    
    # Map dbGaP sample ids to labId with key lookups rather than merges. A
    # merge matches NaN keys to each other (about 71k raw rows have no
    # rnaseq id), which multiplied rows, and assigning the merged column back
    # by position then attached responses to the wrong specimens.
    sample_map = pd.read_excel(sample_mapping_file)
    drug_mod['CELL'] = _lookup(drug_mod, sample_map, 'labId')

    cohort_data = pd.read_excel(wave_file, skiprows=1)
    drug_mod['source'] = _lookup(drug_mod, cohort_data, 'cohort')
    drug_mod['study'] = "BeatAML"
    drug_mod = drug_mod[['CELL', 'DRUG', 'DOSE', 'GROWTH', 'source', 'study']]
    drug_mod = drug_mod.sort_values(by=['DRUG', 'CELL'])
    drug_mod = drug_mod.groupby(['DRUG', 'CELL']).filter(lambda x: len(x) >= 5)
    drug_mod['time'] = 72
    drug_mod['time_unit'] ='hrs'
    print("Drug Raw Complete: drug_mod")
    print(drug_mod)
    drug_mod.to_csv(updated_raw_drug_file, index=False, sep="\t")
    return



def create_beataml_drug_data(raw_drug_info_path: str,
                             prev_drug_file: str,
                             output_drug_tsv: str):
    """
    Parse current BeatAML drug names and any synonyms and delegate to the
    PubChem retrieval script, restricting output to only BeatAML drugs.
    """
    df = pd.read_csv(raw_drug_info_path, sep="\t")
    df[['chem_name', 'other_name']] = (
        df['inhibitor']
          .str.extract(r'^(.*?)\s*(?:\((.+)\))?$')
          .fillna('')
    )
    df['chem_name'] = df['chem_name'].str.lower()
    df['other_name'] = df['other_name'].str.lower()
    raw_names = set(df['chem_name']) | set(df['other_name'].replace('', pd.NA).dropna())

    final_df = pr.update_dataframe_and_write_tsv(
        unique_names=raw_names,
        output_filename=output_drug_tsv,
        batch_size=50,
        isname=True,
        prev_drug_filepaths=prev_drug_file if prev_drug_file else None,
        restrict_to_raw_names=raw_names
    )

    if final_df.empty:
        print("Warning: no BeatAML drugs were retained/fetched.")
    else:
        unique_ids = set(final_df['improve_drug_id'])
        print(f"Retained {len(final_df)} rows covering {len(unique_ids)} improve_drug_id(s).")

    return final_df



if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='This script handles all aspects of the beatAML data but was designed for four modes (samples, drugs, omics, exp). If no argument is provided it will try to run all four at once.')
    parser.add_argument('-t', '--token', type=str, help='Synapse Token')
    ##the next three arguments determine what we'll do

    parser.add_argument('-s', '--samples', action = 'store_true', help='Only generate samples, requires previous samples',default=False)
    parser.add_argument('-p', '--prevSamples', nargs='?',type=str, default='', const='', help='Use this to provide previous sample file, will run sample file generation')
    parser.add_argument('-d', '--drugs',action='store_true', default=False,help='Query drugs only, requires drug file')
    parser.add_argument('-r', '--drugFile',nargs='?',type=str, default='', const='',help='Path to existing drugs.tsv file to query')
    parser.add_argument('-o', '--omics',action='store_true',default=False,help='Set this flag to query omics, requires current samples')
    parser.add_argument('-c', '--curSamples', type=str, help='Add path if you want to generate data')
    parser.add_argument('-g', '--genes',type=str, help='Path to gene file, required for omics processing')
    parser.add_argument('-e', '--exp', action='store_true', default=False,help='Set this to generate dose response curves. requires drug file and sample file')

    args = parser.parse_args()

    #######
    
    print("Logging into Synapse")
    syn = synapseclient.Synapse()
    PAT = args.token
    syn.login(authToken=PAT)
    # drug response: syn51674470
    # proteomics, gene level, not normalized: syn25714254
    # mutatons: syn32533104
    # rna: syn32529921
    # clinical summary: syn26642974
    # Proteomics: syn26427390
    entity_ids = [
#         'syn51674470', 
        'syn25714254', 
#         'syn32533104', 
#         'syn32529921', 
        'syn26642974',
        'syn26427390',
        'syn64126458',
        'syn64126462',
        'syn64126463',
        'syn64126464',
        'syn64126468'
    ]
    print("Downloading Files from Synapse")
    for entity_id in entity_ids:
        entity = syn.get(entity_id, downloadLocation='.')
        
    # Download required files. Files in github repo also required.
    #gene_url = "https://figshare.com/ndownloader/files/40576109?private_link=525f7777039f4610ef47"
    #entrez_map_file = retrieve_figshare_data(gene_url)

    # additional_mapping_url = "https://github.com/biodev/beataml2.0_data/raw/main/beataml_waves1to4_sample_mapping.xlsx"
    sample_mapping_file = "beataml_waves1to4_sample_mapping.xlsx"
    # download_from_github(additional_mapping_url, sample_mapping_file)

    # supplementary_url = 'https://ars.els-cdn.com/content/image/1-s2.0-S1535610822003129-mmc2.xlsx'
    supplimentary_file = '1-s2.0-S1535610822003129-mmc2.xlsx'
    # download_from_github(supplementary_url, supplimentary_file)
    
    
    if args.samples:
        if args.prevSamples is None or args.prevSamples=='':
            print("No Previous Samples file was found. Data will not align with other datasets. Use ONLY for testing purposes.")
        else:
            print("Previous Samples File Provided. Running BeatAML Sample File Generation")
        #Generate Samples File
        generate_samples_file(args.prevSamples)

    if args.drugs:
        if not args.drugFile:
            print("No prior drugFile provided. Results may not align with existing data.")
            prev = None
        else:
            print("Using existing drugFile:", args.drugFile)
            prev = args.drugFile

        original_drug_file = "beataml_wv1to4_raw_inhibitor_v4_dbgap.txt"
        create_beataml_drug_data(
            raw_drug_info_path=original_drug_file,
            prev_drug_file=prev,
            output_drug_tsv="/tmp/beataml_drugs.tsv"
        )

    if args.omics:
        if args.genes is None or args.curSamples is None:
            print('Cannot process omics without sample mapping and gene mapping files')
            exit()
        else:
            improve_map_file = args.curSamples
            transcriptomics_file = "beataml_waves1to4_counts_dbgap.txt" #"beataml_waves1to4_norm_exp_dbgap.txt" ##this is the wrong file, these are the normalize values
            # transcriptomics_url = "https://github.com/biodev/beataml2.0_data/raw/main/beataml_waves1to4_counts_dbgap.txt" #"https://github.com/biodev/beataml2.0_data/raw/main/beataml_waves1to4_norm_exp_dbgap.txt"
            # download_from_github(transcriptomics_url, transcriptomics_file)
            
            mutations_file = "beataml_wes_wv1to4_mutations_dbgap.txt"
            # mutations_url = "https://github.com/biodev/beataml2.0_data/raw/main/beataml_wes_wv1to4_mutations_dbgap.txt"
            # download_from_github(mutations_url, mutations_file)
            
            mutation_map_file = "beataml_waves1to4_sample_mapping.xlsx"
            # mutation_map_url = "https://github.com/biodev/beataml2.0_data/raw/main/beataml_waves1to4_sample_mapping.xlsx"
            # download_from_github(mutation_map_url, mutation_map_file)
            # New Transcriptomics Data
            print("Starting Transcriptomics Data")
            ##first run conversion tool
            # Check the exit status and clear any stale output first: os.system()
            # returns a status rather than raising, so a failed conversion would
            # otherwise fall through to the read below and reuse an old file.
            _tpm_out = 'tpm_' + transcriptomics_file
            if os.path.exists(_tpm_out):
                os.remove(_tpm_out)
            _rc = os.system("python tpmFromCounts.py --counts {} --out_file {}".format(transcriptomics_file, _tpm_out))
            if _rc != 0:
                raise RuntimeError(f"tpmFromCounts.py failed for beatAML (exit status {_rc}).")
            if not os.path.exists(_tpm_out) or os.path.getsize(_tpm_out) == 0:
                raise RuntimeError(f"tpmFromCounts.py produced no output at {_tpm_out}.")
            
            # Transcriptomic Data
            t_df = pd.read_csv('tpm_'+transcriptomics_file, sep = '\t')
            t_df = t_df.reset_index().rename(columns={'stable_id': 'Gene'})
            t_df = pd.melt(t_df, id_vars=['Gene'], var_name='sample_id', value_name='transcriptomics')
            print(improve_map_file)
            t_df = map_and_combine(t_df, "transcriptomics", args.genes, improve_map_file, sample_mapping_file)
            t_df = t_df[t_df.entrez_id.notna()]
            t_df = t_df[t_df.entrez_id != 0]
            t_df = t_df[["improve_sample_id","transcriptomics","entrez_id","source","study"]].drop_duplicates()
            t_df.to_csv("/tmp/beataml_transcriptomics.csv.gz",index=False,compression='gzip')

            # Proteomics Data
            print("Starting Proteomics Data")
            proteomics_map = "Data Available for Proteomic Samples.xlsx"
            # the raw file contains log2 ratios to the reference sample
            # it is not centered, so we need to subtract the sample median
            p_df = pd.read_csv("ptrc_ex10_crosstab_global_gene_original.txt", sep = '\t')
            p_df = p_df.reset_index().rename(columns={'index': 'Protein'})
            p_df = pd.melt(p_df, id_vars=['Protein'], var_name='id', value_name='proteomics')
            p_df = map_and_combine(p_df, "proteomics", args.genes, improve_map_file, proteomics_map)
            p_df = p_df[["improve_sample_id","proteomics","entrez_id","source","study"]]
            p_df = p_df[p_df.entrez_id != 0]
            # the raw file has missing values, so we drop them before subtracting the sample median
            p_df = p_df.dropna(subset=['proteomics'])
            p_df['proteomics'] = center_samples(p_df['proteomics'], p_df['improve_sample_id'])
            p_df.to_csv("/tmp/beataml_proteomics.csv.gz",index=False,compression='gzip')
        
            # Mutation Data
            print("Starting Mutation Data")
            m_df = pd.read_csv(mutations_file, sep = '\t')
            m_df = map_and_combine(m_df, "mutations", args.genes,improve_map_file, mutation_map_file)
            m_df = m_df[["improve_sample_id","mutation", "entrez_id","variant_classification","source","study"]]
            m_df = m_df[m_df.entrez_id != 0]
            m_df.to_csv("/tmp/beataml_mutations.csv.gz",index=False,compression='gzip')
        
    if args.exp:
        if args.curSamples is None or args.drugFile is None:
            print("Cannot run curve fitting without drug mapping and sample mapping")
            exit()
        else:
            imp_samp_map = pd.read_csv(args.curSamples)
            imp_drug_map = pd.read_csv(args.drugFile,sep='\t')
            original_drug_file = "beataml_wv1to4_raw_inhibitor_v4_dbgap.txt"
            # original_drug_url = "https://github.com/biodev/beataml2.0_data/raw/main/beataml_wv1to4_raw_inhibitor_v4_dbgap.txt"    
            # Generate Raw Drugs File to use in Curve fitting algorithm
            # download_from_github(original_drug_url, original_drug_file)
             # Experiment Data
            updated_raw_drug_file = "beatAML_drug_raw.tsv"
            generate_raw_drug_file(original_drug_file,sample_mapping_file, updated_raw_drug_file,supplimentary_file)
            d_df = pd.read_csv(updated_raw_drug_file,sep='\t')
            d_res = d_df.rename(columns={"CELL":"other_id","AUC":"fit_auc",'DRUG':'chem_name'})
            # One improve_sample_id per labId; the samples file can carry more
            # than one metadata row per sample, which would duplicate doses.
            samp_lut = imp_samp_map[['other_id', 'improve_sample_id']].drop_duplicates()
            d_res = d_res.merge(samp_lut, on='other_id')
            d_res['chem_name'] = resolve_drug_names(d_res['chem_name'], imp_drug_map)
            drug_lut = imp_drug_map[['chem_name', 'improve_drug_id']].drop_duplicates()
            d_res = d_res.merge(drug_lut, on='chem_name')
            d_res = d_res.rename(columns = {'improve_drug_id':'Drug'}) ## stupid but we have to change aks later
            d_res.to_csv(updated_raw_drug_file,sep='\t')

            print("Starting Curve Fitting Algorithm")
            # Run Curve fitting algorithm from scripts directory.
            # Note the file path to fit_curve.py may need to be changed.
            command = ['python3', 'fit_curve.py' ,'--input', 'beatAML_drug_raw.tsv', '--output', 'beatAML_drug_processed.tsv', '--beataml']
            result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            if result.returncode == 0:
                print("Curve Fitting executed successfully!")
            else:
                print("Curve fitting failed.")
                print("Out:", result.stdout)
                print("Error:", result.stderr)
            print("Starting Experiment Data")
            drug_path = "beatAML_drug_processed.tsv.0"
            exp_res = map_exp_to_improve(drug_path)
            exp_res.to_csv("/tmp/beataml_experiments.tsv", index=False, sep='\t')
          
#        print("Finished Pipeline")
    
