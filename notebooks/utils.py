import sys 
# sys.path.append('/home/prichter/Documents/banfield/betazoid/src/files/')
sys.path.append('/home/prichter/Documents/banfield/betazoid/src/')

from files.fasta import FASTAFile
from files.tmhmm import TMHMMFile, DeepTMHMMFile
from files.gfa import GFAFile
from files.msa import MSAFile
from files.bam import BamFile
from files.dssp import DSSPFile
from files.alphafold import AlphaFoldInputFile, AlphaFoldOutput, AlphaFoldServerOutput
from files.colabfold import ColabFoldOutput
from files.blast import BLASTFile
from files.gff import GFFFile 
from files.bed import BEDFile
from files.structure import StructureFile, cif_to_pdb, sph_to_pdb, ATOMS
from ppi import PPI
import orjson
from phylo import Tree
import ast

import os 
import re 
import pandas as pd 
import io 
import glob
import numpy as np 
import seaborn as sns 
from scipy.stats import gmean 
from tqdm import tqdm

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap, to_hex

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner 
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import Bio.Entrez as Entrez
from Bio import Phylo
Entrez.email = 'prichter@berkeley.edu'

import itertools 
import subprocess
import json

from cycler import cycler
from datetime import date

FOLDSEEK_FIELD_MAP = dict()
FOLDSEEK_FIELD_MAP['query'] = 'query_id'
FOLDSEEK_FIELD_MAP['target'] = 'target_id'
FOLDSEEK_FIELD_MAP['evalue'] = 'e_value'
FOLDSEEK_FIELD_MAP['gapopen'] = 'num_gaps'
FOLDSEEK_FIELD_MAP['pident'] = 'percent_identity'
FOLDSEEK_FIELD_MAP['fident'] = 'fraction_identical'
FOLDSEEK_FIELD_MAP['nident'] = 'num_identical'
FOLDSEEK_FIELD_MAP['qstart'] = 'query_start'
FOLDSEEK_FIELD_MAP['qend'] = 'query_end'
FOLDSEEK_FIELD_MAP['qlen'] = 'query_length'
FOLDSEEK_FIELD_MAP['tstart'] = 'target_start'
FOLDSEEK_FIELD_MAP['tend'] = 'target_end'
FOLDSEEK_FIELD_MAP['tlen'] = 'target_length'
FOLDSEEK_FIELD_MAP['alnlen'] = 'alignment_length'
FOLDSEEK_FIELD_MAP['bits'] = 'bit_score'
FOLDSEEK_FIELD_MAP['cigar'] = 'cigar'
FOLDSEEK_FIELD_MAP['qseq'] = 'query_seq'
FOLDSEEK_FIELD_MAP['tseq'] = 'target_seq'
FOLDSEEK_FIELD_MAP['qheader'] = 'query_header'
FOLDSEEK_FIELD_MAP['theader'] = 'target_header'
FOLDSEEK_FIELD_MAP['qaln'] = 'query_alignment'
FOLDSEEK_FIELD_MAP['taln'] = 'target_alignment'
FOLDSEEK_FIELD_MAP['mismatch'] = 'num_mismatches'
FOLDSEEK_FIELD_MAP['qcov'] = 'query_coverage'
FOLDSEEK_FIELD_MAP['tcov'] = 'target_coverage'
FOLDSEEK_FIELD_MAP['taxid'] = 'taxonomy_id'
FOLDSEEK_FIELD_MAP['taxname'] = 'taxonomy'
FOLDSEEK_FIELD_MAP['taxlineage'] = 'lineage'
FOLDSEEK_FIELD_MAP['lddt'] = 'lddt'
FOLDSEEK_FIELD_MAP['lddtfull'] = 'lddt_full'
FOLDSEEK_FIELD_MAP['qtmscore'] = 'query_tm_score'
FOLDSEEK_FIELD_MAP['ttmscore'] = 'target_tm_score'
FOLDSEEK_FIELD_MAP['alntmscore'] = 'alignment_tm_score'
FOLDSEEK_FIELD_MAP['rmsd'] = 'rmsd'
FOLDSEEK_FIELD_MAP['prob'] = 'probability'

FOLDSEEK_SEARCH_FIELDS = 'query,target,evalue,gapopen,pident,fident,nident,qstart,qend,qlen,tstart,tend,tlen,alnlen,bits,cigar,qseq,tseq,qheader,theader,qaln,taln,mismatch,qcov,tcov,lddt,lddtfull,qtmscore,ttmscore,alntmscore,rmsd,prob'
# FOLDSEEK_SEARCH_FIELDS = 'query target evalue gapopen pident fident nident qstart qend qlen tstart tend tlen alnlen bits cigar qseq tseq qheader theader qaln taln mismatch qcov tcov taxid taxname taxlineage lddt lddtfull qtmscore ttmscore alntmscore rmsd prob'
FOLDSEEK_SEARCH_FIELDS = [FOLDSEEK_FIELD_MAP.get(field) for field in FOLDSEEK_SEARCH_FIELDS.split(',')]

SIGNALP_FIELDS = ['gene_id', 'prediction', 'other', 'sp_sec_spi', 'lipo_sec_spii', 'tat_tat_spi', 'tatlipo_tat_spii', 'pilin_sec_spiii', 'cleavage_site']

INTERPROSCAN_FIELDS = ['gene_id', 'checksum', 'length', 'analysis', 'accession', 'description', 'start','stop', 'e_value', 'status', 'date', 'interpro_accession', 'interpro_description', 'go_terms', 'pathways']

PROJECT_IDS = pd.read_csv('project_ids.csv', index_col=0).project_id.to_dict()
FORWARD_READS_PATHS = pd.read_csv('reads_paths.csv', index_col=0).forward_reads_path.to_dict()
REVERSE_READS_PATHS = pd.read_csv('reads_paths.csv', index_col=0).reverse_reads_path.to_dict()


colors = ['#8A5E3B', '#A0704F', '#B38A5A', '#9AA45A', '#7FA65E', '#62A46A', '#4F9D78', '#4F9A8C', '#5A93A0', '#6A89B0', '#7A7FB8']
GENOME_ID_COLORS = dict(zip(['bz_0', 'bz_1', 'bz_2', 'bz_3', 'bz_4', 'bz_5', 'bz_7', 'bz_8', 'bz_9', 'bz_10', 'bz_11'], colors))

plt.rcParams['axes.prop_cycle'] = cycler(color=['#262626', '#525252', '#737373', '#969696', '#BDBDBD', '#D9D9D9', '#F0F0F0'])

START_CODONS = ['ATG', 'GTG', 'TTG']
STOP_CODONS = ['TAA', 'TAG', 'TGA']

get_reverse_complement = lambda seq : str(Seq(seq).reverse_complement())
# get_gene_id = lambda path : os.path.basename(path).replace('_pred.txt', '').replace('genes_', '') # Remove the prefix and file extension. 
get_gene_id = lambda string : re.search(r'orfm.bz_\d+\.\d+_\d+', string).group(0) if (re.search(r'orfm.bz_\d+\.\d+_\d+', string) is not None) else None
get_genome_id = lambda string : re.search(r'bz_\d+', string).group(0)
get_gc_content = lambda seq : (seq.count('G') + seq.count('C')) / len(seq)
get_codons = lambda nt_seq : [nt_seq[i:i + 3] for i in range(0, len(nt_seq), 3)]


REDUCED_ALPHABET = {'A':'A', 'V':'A', 'L':'A', 'I':'A', 'M':'A', 'F':'R', 'W':'R','Y':'R','K':'+','R':'+','H':'+','D':'-','E':'-','S':'P','T':'P','N':'P','Q':'P','G':'G','P':'P','C':'C', '.':'.'}
HYDROPHOBICITY_SCALE = {'I': 4.5, 'V': 4.2, 'L': 3.8, 'F': 2.8, 'C': 2.5,'M': 1.9, 'A': 1.8, 'G': -0.4, 'T': -0.7, 'S': -0.8,'W': -0.9, 'Y': -1.3, 'P': -1.6, 'H': -3.2, 'E': -3.5,'Q': -3.5, 'D': -3.5, 'N': -3.5, 'K': -3.9, 'R': -4.5}
CHARGE_SCALE = {'D': -1, 'E': -1, 'K': 1, 'R': 1, 'H': 0, 'A': 0, 'C': 0, 'F': 0, 'G': 0, 'I': 0, 'L': 0, 'M': 0, 'N': 0, 'P': 0, 'Q': 0, 'S': 0, 'T': 0, 'V': 0, 'W': 0, 'Y': 0}

CLUSTER_ID_TO_NAME_MAP = {18: "bzI", 25: "bzII", 8: "bzIII", 7: "bzIV", 0: "bzV", 20: "bzVI", 4: "bzVII", 24: "bzVIII", 5: "bzIX", 13: "bzX", 9: "bzXI", 10: "bzXII", 6: "bzXIII", 1: "bzXIV", 3: "bzXV", 2: "bzXVI"}

contig_ids = dict()
contig_ids['bz_0'] = ['SR-VP_05_06_2024_coassembly_scaffold_41898']
contig_ids['bz_1'] = ['Landfill_SRR22315504_scaffold_40513', 'Landfill_SRR22315504_scaffold_124901']
contig_ids['bz_2'] = ['Dalian_Groundwater_SRR22387926_scaffold_5929']
contig_ids['bz_3'] = ['Mangrove_60-80cm_incl_SRR17658263_scaffold_5020']
contig_ids['bz_4'] = ['Nantong_Groundwater_SRR22387873_scaffold_1350']
contig_ids['bz_5'] = ['Nantong_Groundwater_SRR22387873_scaffold_2044']
contig_ids['bz_7'] = ['RifSed_csp1_16ft_4_scaffold_2135']
contig_ids['bz_8'] = ['Shanghai_Industrial_Park_soil_SRR23875558_scaffold_1066']
contig_ids['bz_9'] = ['SRR17498766_aquifer_sediment_scaffold_1816', 'SRR17498766_aquifer_sediment_scaffold_47226', 'SRR17498766_aquifer_sediment_scaffold_61411']
contig_ids['bz_10'] = ['SRR17498766_aquifer_sediment_scaffold_6555', 'SRR17498766_aquifer_sediment_scaffold_7403', 'SRR17498766_aquifer_sediment_scaffold_93350']
contig_ids['bz_11'] = ['SR-VP_9_9_2021_56_4A_0_95m_scaffold_3886', 'SR-VP_9_9_2021_31_2B_1_5m_scaffold_14874', 'SR-VP_9_9_2021_72_4B_1_05m_2_scaffold_578826', 'SR-VP_9_9_2021_56_4A_0_95m_scaffold_5485', 'SR-VP_9_9_2021_72_4B_1_05m_2_METASPADES_scaffold_91666']
contig_ids['bz_12'] = ['Bodega_Bay_wetland_SRR22808026_scaffold_1073'] # Had to manually add this to the seed contigs FASTA file. 

contig_id_to_genome_id_map = {contig_id:genome_id for genome_id, contig_ids_ in contig_ids.items() for contig_id in contig_ids_}

alphafold_dir = f'../data/genes/alphafold/af_output/genes_prodigal-custom_msa/'


def get_ncbi_protein_data(ids:list, entrez_dir='../data/genes/entrez'):
    '''Use Entrez to download the GenBank files for proteins specified by the input accessions.'''
    for id_ in tqdm(ids, 'get_ncbi_protein_data: Downloading protein information from NCBI...'):
        output_path = os.path.join(entrez_dir, f'{id_}.gbk')
        if os.path.exists(output_path):
            continue
        try:
            with Entrez.efetch(db='protein', id=id_, rettype='gp', retmode="text") as handle:
                record = handle.read()

            with open(output_path, 'w') as f:
                f.write(record)
        except Exception as err:
            print(f'get_ncbi_protein_data: Failed on {id_}: {err}')


def get_ncbi_contig_data(ids:list, entrez_dir='../data/genes/entrez'):
    '''Use Entrez to download the GenBank files for contig specified by the input accessions.'''
    for id_ in tqdm(ids, 'get_ncbi_protein_data: Downloading protein information from NCBI...'):
        output_path = os.path.join(entrez_dir, f'{id_}.gbk')
        if os.path.exists(output_path):
            continue
        try:
            with Entrez.efetch(db='nuccore', id=id_, rettype='gb', retmode="text") as handle:
                record = handle.read()
            with open(output_path, 'w') as f:
                f.write(record)
        except Exception as err:
            print(f'get_ncbi_contig_data: Failed on {id_}: {err}')

def plot_oligomerization(df:pd.DataFrame, cluster_id:int=None, legend:bool=False, path:str=None):
    '''Plot the ipTM of different oligomeriztion states of a particular gene.

    :param df: A DataFrame containing the data to plot. This is expected to be the output of get_fold_metadata. 
    :param cluster_id: The cluster ID of the gene being plotted. 
    :param legend: Whether or not to show a legend. 
    :param path: The path to save the figure to. If None, the figure is just displayed.
    '''
    figure_df = df.copy()
    figure_df = figure_df[['name', 'iptms', 'ptms']].copy()
    figure_df['genome_id'] = figure_df.name.apply(get_genome_id)
    figure_df['num_subunits'] = figure_df.name.apply(lambda name : int(re.search(r'(\d+)mer', name).group(1)))
    figure_df = figure_df.explode('iptms').rename(columns={'iptms':'iptm'}).reset_index()
    figure_df = figure_df[~figure_df.iptm.isnull()].copy()
    figure_df['genome_id'] = figure_df.genome_id.str.replace('_', '-').str.capitalize()
    figure_df = figure_df.sort_values(['genome_id', 'iptm'], ascending=False)

    fig, ax = plt.subplots(figsize=(4, 3))

    sns.lineplot(figure_df, x='num_subunits', y='iptm', hue='genome_id', lw=0.7, palette='Grays', zorder=-1,legend=False, err_style='bars', err_kws={"capsize": 3})
    sns.scatterplot(figure_df.drop_duplicates('genome_id'), x='num_subunits', y='iptm', legend=legend, hue='genome_id', palette='Grays', s=50, zorder=10)

    ax.set_ylabel('ipTM')
    ax.set_xlabel('number of subunits')
    ax.set_title(CLUSTER_ID_TO_NAME_MAP[cluster_id])
    
    if legend:
        ax.legend().set_title('')
        sns.move_legend(ax, loc='upper left')
    if path is not None:
        fig.savefig('../figures/1-clusters-cluster_9-figure_1.png', format='PNG', dpi=500)
    plt.show()


def get_ncbi_sample_data(ids:list, entrez_dir='../data/genes/entrez'):
    '''Download BioSample XML records from NCBI.'''
    os.makedirs(entrez_dir, exist_ok=True)

    for id_ in ids:
        output_path = os.path.join(entrez_dir, f'{id_}.xml')
        if os.path.exists(output_path):
            continue
        with Entrez.efetch( db='biosample', id=id_,retmode='xml') as handle:
            data = handle.read()
        with open(output_path, 'wb') as f:
            f.write(data)



def dereplicate(path, output_dir='../data/genes/mmseqs/', filter_mode:int=0, clean_up:bool=True, gene_ids:list=None, min_seq_identity:float=0.9, min_coverage=0.9, coverage_mode:int=0, tmp_dir:str='../data/genes/mmseqs/tmp'):
    '''

    :param path: The path to a FASTA file containing the sequences to dereplicate. 
    :param output_dir: The directory where all MMseqs output files will be written. 
    :param query_gene_ids: The IDs of sequences which will be input to AlphaFold, and therefore require an af3 MSA where they are the 
        reference sequence (i.e. in the first line of the file). These genes must be included in the dereplicated dataset.
    :param min_seq_identity: The minimum sequence identity for MMseqs clustering. 
    :param min_coverage: The minimum coverage mode for MMseqs clustering. 
    :param coverage_mode: The coverage mode, which specifies how coverage will be computed.
    '''

    name, extension = os.path.basename(path).split('.')
    output_path = os.path.join(output_dir, name) # The file root name; this does not have a file extension. 

    cmd = f'mmseqs easy-cluster {path} {output_path} {tmp_dir} --cov-mode {coverage_mode} -c {min_coverage} --min-seq-id {min_seq_identity}'
    print('dereplicate:', cmd)
    subprocess.run(cmd, shell=True, check=True, stdout=subprocess.DEVNULL)

    # Load the mmseqs clusters and select representatives, ensuring the MSA queries are included in the final set. 
    cluster_df = pd.read_csv(output_path + '_cluster.tsv', names=['rep_gene_id', 'gene_id'], sep='\t')

    cluster_df['include'] = cluster_df.gene_id.isin(gene_ids) if (gene_ids is not None) else False
    cluster_df['cluster_size'] = cluster_df.groupby('rep_gene_id').transform('size')
    cluster_df = cluster_df.sort_values(['include', 'cluster_size'], ascending=[False, False])    
    cluster_df['cluster_id'] = pd.factorize(cluster_df.rep_gene_id)[0] # Assign cluster IDs, with larger clusters having lower cluster IDs.
    # If two queries end up in the same cluster, this can cause problems, because one will be dropped despite the sorting step.
    # Therefore, we take the union of the query IDs and de-replicated sequences to ensure all query gene IDs are included. 

    if filter_mode == 0:
        cluster_df = cluster_df[~cluster_df.rep_gene_id.duplicated(keep='first') | cluster_df.include].copy()
    else:
        cluster_df = cluster_df[~cluster_df.rep_gene_id.duplicated(keep='first')].copy()

    # assert np.all(np.isin(gene_ids, cluster_df.gene_id.unique())), f'msa_dereplicate: Some query IDs are missing from the set of dereplicated sequences.'

    print(f'dereplicate: {len(cluster_df)} sequences remaining after dereplication.')

    reps_df = FASTAFile.from_file(path).to_df() # Load the input sequences. 
    reps_df = reps_df.loc[cluster_df.gene_id.unique()].copy() # Get the representative sequences. 
    reps_df = reps_df[~reps_df.index.duplicated(keep='first')].copy() # Ensure there are no duplicates (happening sometimes, not sure why).
    reps_df['cluster_id'] = cluster_df.set_index('gene_id').cluster_id

    print(f"dereplicate: Writing dereplicated sequences to {os.path.join(output_dir, f'{name}_reps.{extension}')}")
    FASTAFile.from_df(reps_df).write(os.path.join(output_dir, f'{name}_reps.{extension}'))

    # Clean up the output files. 
    for extension_ in ['_rep_seq.fasta', '_all_seqs.fasta']:
        os.remove(output_path + extension_)

    return reps_df, output_path + f'_reps.{extension}'



def get_alphafold_metadata_table(gene_ids:list, alphafold_metadata_path:str='./0-structures-alphafold_metadata.csv', show:bool=True):

    table_df = pd.read_csv(alphafold_metadata_path)
    table_df = table_df[table_df.name.isin(gene_ids)].copy()
    table_df['mean_plddts_best_model'] = table_df.plddts_best_model.apply(ast.literal_eval).apply(np.mean)
    table_df = table_df.set_index('name')
    table_df.index.name = ''

    columns = ['mean_plddts_best_model', 'ptm_best_model', 'msa_num_seqs']
    column_map = {'mean_plddts_best_model':'pLDDT', 'ptm_best_model':'pTM', 'msa_num_seqs':'MSA length'}

    table_df = table_df[columns].copy()
    table_df = table_df.rename(columns=column_map)

    if show:
        print(table_df.to_string())
    return table_df



def get_foldseek_search(gene_ids:list=None, filter_:bool=True, paths:list=glob.glob('../data/genes/foldseek/genes_prodigal-custom_msa*'), target_metadata_path:str='../data/genes/bfvd_target_metadata.tsv', alphafold_metadata_path:str='0-structures-alphafold_metadata.csv'):
    '''Load the Foldseek search results and incorporate additional target metadata stored at atarget_metadata_path.
    Also incorporate information about the query structure prediction quality.
    
    :param target_metadata_path: The path to the CSV file storing the target metadata. 
    :param alphafold_metadata_path: The path to the CSV file storing the AlphaFold prediction metadata.
    '''

    alphafold_metadata_df = pd.read_csv(alphafold_metadata_path)
    target_metadata = pd.read_csv(target_metadata_path, usecols=['uniprotDescription', 'uniprotAccession']).set_index('uniprotAccession')['uniprotDescription'].to_dict()

    foldseek_search_df = pd.concat([pd.read_csv(path, sep='\t', names=FOLDSEEK_SEARCH_FIELDS).assign(path=path) for path in paths]).reset_index(drop=True)
    if gene_ids is not None:
        foldseek_search_df = foldseek_search_df[foldseek_search_df.query_id.isin(set(gene_ids))].copy()

    foldseek_search_df['query_mean_plddt'] = foldseek_search_df.query_id.map(alphafold_metadata_df.set_index('name').mean_plddt_best_model)
    foldseek_search_df['query_ptm'] = foldseek_search_df.query_id.map(alphafold_metadata_df.set_index('name').ptm_best_model)
    foldseek_search_df['genome_id'] = foldseek_search_df.query_id.apply(get_genome_id)

    foldseek_search_df['target_header'] = np.where(foldseek_search_df.path.str.contains('bfvd'), foldseek_search_df.target_header.map(target_metadata), foldseek_search_df.target_header)
    foldseek_search_df['target_header'] = foldseek_search_df.target_header.fillna('uncharacterized')

    if filter_:
        filters = dict()
        filters['low_alignment_tm_score'] = foldseek_search_df.alignment_tm_score < 0.5
        filters['low_query_coverage'] = foldseek_search_df.query_coverage < 0.25
        filters['low_lddt'] = foldseek_search_df.query_coverage < 0.5
        foldseek_search_df = apply_filters(filters, foldseek_search_df)

    return foldseek_search_df.reset_index(drop=True)

def plot_foldseek_search_panel_a(foldseek_search_df:pd.DataFrame, exclude_categories:list=['none', 'uncharacterized'], ax:plt.Axes=None):
    ''''''
    figure_df = foldseek_search_df[~foldseek_search_df.category.isin(set(exclude_categories))].copy()
    figure_df = figure_df.sort_values(['alignment_tm_score', 'lddt'], ascending=False) #.drop_duplicates('target_id') # Keep the best hit to each target.
    figure_df['genome_id'] = figure_df.query_id.apply(get_genome_id)

    sns.stripplot(figure_df, y='category', x='alignment_tm_score', ax=ax, hue='lddt', palette='Grays', edgecolor='black', linewidth=0.5)
    ax.set_xlabel('alignment TM score')
    ax.get_legend().set_title('lDDT')
    ax.set_ylabel('')


def plot_foldseek_search_panel_b(foldseek_search_df:pd.DataFrame, exclude_categories:list=['none', 'uncharacterized'], ax:plt.Axes=None):
    ''''''
    figure_df = foldseek_search_df[~foldseek_search_df.category.isin(set(exclude_categories))].copy()
    figure_df = figure_df.sort_values(['alignment_tm_score', 'lddt'], ascending=False) #.drop_duplicates('target_id') # Keep the best hit to each target.
    figure_df['genome_id'] = figure_df.query_id.apply(get_genome_id)

    order = figure_df.category.unique()

    figure_df = pd.crosstab(figure_df.genome_id, figure_df.category).T
    figure_df = figure_df.loc[order]

    sns.heatmap(figure_df, cbar=False, annot=True, cmap='Grays', fmt='d', ax=ax)
    ax.set_ylabel('')
    ax.set_xlabel('')
    ax.set_yticklabels([])



def plot_foldseek_search(foldseek_search_df:pd.DataFrame, path:str=None, title:str='', **kwargs):
    '''Plot the results of Foldseek search, which is a figure consisting of two panels. The panel A displays the category of the Foldseek hits, with the
    alignment TM score on the x-axis and the scatter points color-coded by lDDT. Panel B displays the number of hits for the corresponding query proteins.
    
    :param foldseek_search_df
    :param exclude_categories
    :param path 
    '''

    fig, axes = plt.subplots(ncols=2, figsize=(10, foldseek_search_df.category.nunique() / 4), sharey=False)
    plot_foldseek_search_panel_a(foldseek_search_df, ax=axes[0], **kwargs)
    plot_foldseek_search_panel_b(foldseek_search_df, ax=axes[1], **kwargs)

    fig.tight_layout()
    fig.suptitle(title)

    if path is not None:
        fig.savefig(path, dpi=500, format='PNG')

    plt.show()



def chimerax(name:str, dir_=alphafold_dir, path:str=None):
    '''Use ChimeraX to open a structure file.'''
    if path is None:
        path = os.path.join(dir_, f'{name}/{name}_model.cif')
    assert os.path.exists(path), f'chimerax: {path} does not exist.'
    cmd = f'chimerax --cmd "open {path}; set bgColor white; color byattribute bfactor palette alphafold"'
    subprocess.run(cmd, shell=True, check=True)


def save_table(table_df:pd.DataFrame, path:str, dpi:int=500, format='png', column_width:float=1.2, show:bool=True):
    '''Save a pandas DataFrame as a table in PNG format.'''
    fig, ax = plt.subplots(figsize=(12, len(table_df) * 0.4 + 1))

    ax.axis('off')
    ax.axis('tight')

    table = ax.table(cellText=table_df.values, colLabels=table_df.columns, cellLoc='center', loc='center')

    table.auto_set_font_size(False)
    table.set_fontsize(10)
    table.scale(column_width, 1.8) # Increase cell width and height.

    for (row, col), cell in table.get_celld().items():
        if row == 0:
            cell.set_text_props(fontweight='bold')

    # Add padding inside cells
    for cell in table.get_celld().values():
        cell.PAD = 0.15

    plt.savefig(path, dpi=dpi, bbox_inches='tight', format=format)
    if show:
        plt.show()
    else:
        plt.close()



def get_msas(gene_ids:list, dir_:str='../data/genes/custom_msa'):
    '''Load the unpaired MSAs for the specified gene IDs.
    
    :param gene_ids: The IDs of the genes to construct paired MSAs for. These should all be from the same genome.   
    :param dir_: The path to the directory where the MSAs are stored. This function assumes the a3m files have names matching 
        the gene ID of the query sequence. 
    '''
    paths = {gene_id:os.path.join(dir_, f'{gene_id}.a3m') for gene_id in gene_ids}
    paths = {gene_id:path for gene_id, path in paths.items() if os.path.exists(path)}
    if len(paths) == 0:
        return dict()
    return {gene_id:str(FASTAFile.from_file(path)) for gene_id, path in paths.items()}


def get_cleaved_msa(msa:str, cleavage_site:int, seq_processed:str=None):
    '''Modify the MSA so that it can be used with a processed sequence, i.e. a sequence with the signal peptide removed.'''
    if np.isnan(cleavage_site):
        return msa 

    msa = FASTAFile.from_text(msa)
    lengths = np.array([len(seq) for seq in msa.seqs])
    assert np.all(lengths == lengths[0]), f'get_cleaved_msa: The alignments in the original MSA are not the same length.'

    msa.seqs = [seq[int(cleavage_site):] for seq in msa.seqs]
    lengths = np.array([len(seq) for seq in msa.seqs])
    assert np.all(lengths == lengths[0]), f'get_cleaved_msa: The alignments in the new MSA are not the same length.'

    if seq_processed is not None: # Just for checking that everything worked.
        assert msa.seqs[0] == seq_processed, f'get_cleaved_msa: Expected the first MSA sequence to be equal to {seq_processed}.'
    return str(msa)



def get_msas_betazoid_genes(gene_ids:list,  dir_:str='../data/genes/custom_msa', return_df:bool=False, verbose:bool=True):
    '''Scan the MSAs for the specified genes for genes either (1) found on one of the contigs used in the curated Betazoid genomes or (2) has an ID corresponding to one
     of the Betazoid genes in the dataset, i.e. orfm.* This is useful in cases where initial Mmseqs-based clustering was insufficient to detect sequences with remote
     sequence homology, but BLAST search was able to identify relationships.  
    
    :param gene_ids: The IDs of the genes to construct paired MSAs for. These should all be from the same genome.   
    :param dir_: The path to the directory where the MSAs are stored. This function assumes the a3m files have names matching 
        the gene ID of the query sequence. 
    :param return_df
    '''
    get_contig_id = lambda id_ :  '_'.join(id_.split('_')[:-1])
    # All contig IDs used to produce the curated Betazoid genomes.
    contig_ids_ = ['SR-VP_05_06_2024_coassembly_scaffold_41898', 'Landfill_SRR22315504_scaffold_40513', 'Landfill_SRR22315504_scaffold_124901', 'Dalian_Groundwater_SRR22387926_scaffold_5929', 'Mangrove_60-80cm_incl_SRR17658263_scaffold_5020', 'Nantong_Groundwater_SRR22387873_scaffold_1350', 'Nantong_Groundwater_SRR22387873_scaffold_2044', 'RifSed_csp1_16ft_4_scaffold_2135', 'Shanghai_Industrial_Park_soil_SRR23875558_scaffold_1066', 'SRR17498766_aquifer_sediment_scaffold_1816', 'SRR17498766_aquifer_sediment_scaffold_47226', 'SRR17498766_aquifer_sediment_scaffold_61411', 'SRR17498766_aquifer_sediment_scaffold_6555', 'SRR17498766_aquifer_sediment_scaffold_7403', 'SRR17498766_aquifer_sediment_scaffold_93350', 'SR-VP_9_9_2021_56_4A_0_95m_scaffold_3886', 'SR-VP_9_9_2021_31_2B_1_5m_scaffold_14874', 'SR-VP_9_9_2021_72_4B_1_05m_2_scaffold_578826', 'SR-VP_9_9_2021_56_4A_0_95m_scaffold_5485', 'SR-VP_9_9_2021_72_4B_1_05m_2_METASPADES_scaffold_91666', 'Bodega_Bay_wetland_SRR22808026_scaffold_1073']

    # Load the custom MSAs used to generate the AlphaFold structures, concatenate, and remove duplicate entries.
    msas = get_msas(gene_ids, dir_=dir_)
    msas = {gene_id:msa.replace('query', gene_id) for gene_id, msa in msas.items()}
    msa_df = pd.concat([MSAFile.from_string(msa).to_df() for msa in msas.values()])

    if verbose:
        for gene_id, msa in msas.items():
            print(f'get_msas_betazoid_genes: Number of sequences in the {gene_id} MSA:', msa.count('>'))
        
    contig_id_to_genome_id_map = {contig_id:genome_id for genome_id, contig_ids_ in contig_ids.items() for contig_id in contig_ids_}
    contig_id_to_genome_id_map.update({f'orfm.bz_{i}.1':f'bz_{i}' for i in range(12)})

    msa_df = msa_df[~msa_df.index.duplicated()].copy()
    msa_df['contig_id'] = [get_contig_id(gene_id) for gene_id in msa_df.index]
    msa_df['genome_id'] = msa_df.contig_id.map(contig_id_to_genome_id_map)

    if verbose:
        print('get_msas_betazoid_genes: Represented genomes:', msa_df.genome_id.dropna().unique().tolist())

    filter_ = msa_df.contig_id.isin(contig_ids_) | msa_df.index.str.startswith('orfm')

    if not return_df:
        return np.unique(msa_df[filter_].index.values), np.unique(msa_df.index.values)
    else:
        return msa_df



def plot_entropy(msa:MSAFile, max_entropy=0.2, x_min=20, x_max=70, ax:plt.Axes=None, color:str='gray', alphabet:dict=None, annotate:bool=False, max_gap_fraction=0.2):
    '''Plot the positional entropy for a multi-sequence alignment.
    
    :param msa:
    :param max_entropy:
    '''
    entropy = msa.get_entropy(alphabet=alphabet, max_gap_fraction=max_gap_fraction)

    ax.plot(np.arange(len(entropy)), entropy, color=color)

    if annotate:
        conserved_idxs = np.where((entropy < max_entropy) & (~np.isnan(entropy)))[0] 
        # conserved_idxs = [idx for idx in conserved_idxs if (msa.gap_symbol not in msa.to_array().T[idx])] # Remove indices that look conserved but have a gap. 
        conserved_aas = [np.unique(msa.to_array().T[idx]) for idx in conserved_idxs]
        for idx, aas in zip(conserved_idxs, conserved_aas):
            if (idx > x_max) or (idx < x_min):
                continue
            aas = [aa for aa in aas if (aa != '.')]
            ax.text(idx, ax.get_ylim()[-1] + 0.05, '/'.join(aas), ha='center', fontsize='xx-small', rotation=90)
            ax.axvline(idx, color='black', lw=0.5)

    x_ticks = np.arange(x_min, x_max, 2)
    ax.set_xticks(x_ticks, labels=x_ticks, fontsize='xx-small')
    ax.set_xlim(xmin=x_min, xmax=x_max)
    ax.set_ylabel('entropy')
    ax.set_xlabel('position')


def plot_orfs(figure_df:pd.DataFrame, palette=dict(), color_by:str='cluster_id', ax=None, legend:bool=True):
    ''''''

    figure_df = figure_df.sort_values('genome_id')
    figure_df['genome_num'] = pd.factorize(figure_df.genome_id)[0]

    for row in figure_df.drop_duplicates('genome_id').itertuples():
        ax.hlines(y=row.genome_num, color='black', xmin=0, xmax=row.genome_size, zorder=-1)

    for row in figure_df.itertuples():
        color = palette.get(getattr(row, color_by), 'lightgray')
        z_order = -1 if (color == 'black') else 1
        ax.hlines(y=[row.genome_num], xmin=row.start, xmax=row.stop, linewidth=5, color=color, zorder=z_order)
        if row.strand == '+':
            ax.scatter([row.stop], [row.genome_num], s=70, marker='>', color=color, zorder=z_order)
        elif row.strand == '-':
            ax.scatter([row.start], [row.genome_num], s=70, marker='<', color=color, zorder=z_order)

    ax.set_xlim(xmin=0, xmax=figure_df.genome_size.max())
    y_tick_labels = [f"Bz-{genome_id.split('_')[1]}" for genome_id in figure_df.genome_id.unique()]
    ax.set_yticks(figure_df.genome_num.unique(), labels=y_tick_labels)
    ax.set_xticks(np.arange(0, 22000, 1000), labels=np.arange(0, 22000, 1000), rotation=90)
    ax.set_xlabel('position')

    for location, spine in ax.spines.items():
        if location in ['top', 'right', 'left']:
            spine.set_visible(False)


def cif_to_pdb(path:str, output_path:str=None, output_dir:str=None, overwrite:bool=False):
    '''Convert a CIF file to a PDB file. This is necessary for running the HOLE program, which only accepts
    PDB files as input. 

    :param path: A path to a CIF file. 
    :param path: If specified, this is the path of the output PDB file. 
    :param output_dir: If specified, and if output_path is not specified, this is the directory where the output PDB
        file will be written.
    :param overwrite: Whether or not to overwrite an existing PDB file.
    '''
    file_name, ext = os.path.splitext(os.path.basename(path))
    assert ext == '.cif', f'cif_to_pdb: Expected the input file to have the .cif extension, but got {ext}.'

    if output_path is None:
        output_dir = os.path.dirname(path) if (output_dir is None) else output_dir
        output_path = os.path.join(output_dir, file_name + '.pdb')

    if (not os.path.exists(output_path)) or overwrite:
        file = StructureFile.from_file(path, format='cif')
        file.write(output_path)
        
    return output_path


def plot_hydrophobicity(msa:MSAFile, window_size:int=5, step_size:int=1, x_min:int=0, x_max:int=100, ax:plt.Axes=None, legend:bool=False, palette=dict()):
    '''
    
    '''
    is_gap = lambda seq : np.all(np.array(list(seq)) == msa.gap_symbol)
    get_hydrophobicity = lambda seq : None if is_gap(seq) else np.mean([HYDROPHOBICITY_SCALE[aa] for aa in seq if (aa != msa.gap_symbol)])
    # get_charge = lambda seq : None if is_gap(seq) else np.mean([CHARGE_SCALE[aa] for aa in seq if (aa != msa.gap_symbol)])

    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 4))

    x = list(range(0, msa.n_cols, step_size))
    y = list()

    for id_, seq in zip(msa.ids, msa.seqs):
        seq = seq.replace('X', msa.gap_symbol)
        windows = [seq[i:i + window_size] for i in x]
        y.append(np.array([get_hydrophobicity(window) for window in windows]))
        ax.plot(x, y[-1], label=id_, color=palette.get(id_, 'lightgray'))

    get_mean = lambda arr : None if np.all(np.isnan(arr)) else np.mean(arr[~np.isnan(arr)])

    y = np.array(y)
    y_mean = [get_mean(y_.astype(float)) for y_ in y.T]

    # ax.scatter(x, y_mean, color='black', zorder=100)

    ax.set_ylabel('hydrophobicity')
    ax.set_xlabel('position')
    ax.set_xlim(xmin=x_min, xmax=x_max)

    if legend:
        ax.legend()


# class DALIFile():
#     fields = 'number target_id z_score rmsd lali target_length percent_identity description'.split()

#     def __init__(self):
#         pass 

#     @classmethod
#     def from_file(cls, path:str):

#         with open(path, 'r') as f:
#             lines = f.readlines()

#         df = list()
#         for line in lines:
#             print(line)
#             if re.match(r'\s+', line): # Skip blank lines.
#                 continue
#             if line.startswith('#') or line.startswith('-matrix'):
#                 continue 
#             row = line.split(maxsplit=len(DALIFile.fields))
#             row = dict(zip(DALIFile.fields, row))
#             row['path'] = path
#             df += [row]

#         obj = cls()
#         obj.df = pd.DataFrame(df)
#         return obj 

#     def to_df(self):
#         return self.df.copy()

def get_fold_metadata(paths:list, output_path:str=None, parser=AlphaFoldOutput, include_plddts:bool=False) -> pd.DataFrame:
    '''Collect metadata about the AlphaFold or ColabFoldjobs stored at the given paths in a pandas DataFrame. 

    :param paths: A list of paths specifying the output location. For AlphaFoldOutputs, this is a directory name. For
        ColabFold outputs, which are not organized into directories, this is a file prefix.
    :param output_path:
    :param parser:
    '''
    if (output_path is not None) and os.path.exists(output_path):
        df = pd.read_csv(output_path)
        df['iptms'] = df.iptms.apply(ast.literal_eval) # The list of ipTMS gets stored as a string, so need to convert to a list. 
        df['ptms'] = df.ptms.apply(ast.literal_eval) # The list of pTMS gets stored as a string, so need to convert to a list. 
        return df 
    
    df = list() 
    for path in tqdm(paths, desc='get_fold_metadata'):

        output = parser(path)

        chain_to_chain_id_map = output.get_chain_to_chain_id_map(chain_types=['protein'])
        # assert len(chain_to_chain_id_map) == 1, f'get_fold_metadata: Expected 1 unique protein per structure, but got {output.get_num_proteins()} in {path}'

        row = dict()
        row['path'] = os.path.abspath(path)
        row['name'] = output.name 
        row['iptms'] = list(output.get_iptms().values())
        row['ptms'] = list(output.get_ptms().values())
        row['best_model'] = output.best_model
        row['iptm_best_model'] = list(output.get_iptms(best_model=True).values())[0]
        row['ptm_best_model'] = list(output.get_ptms(best_model=True).values())[0]
        row['num_seeds'] = output.get_num_seeds()
        row['num_protein_chains'] = len(output.get_chain_ids(chain_types=['protein']))
        row['num_proteins'] = len(chain_to_chain_id_map)

        # If there is only one type of protein in the structure, get the MSA information. 
        if len(chain_to_chain_id_map) == 1:
            row['msa_num_seqs'] = output.get_msas()[0].get('unpaired', '').count('>')

        if isinstance(output, ColabFoldOutput):
            row.update(output.get_msa_metadata()[0])
            row['plddts_best_model'] = list(output.get_plddts(best_model=True).values())[0]
            row['mean_plddt_best_model'] = np.mean(row['plddts_best_model'])

        # Loading the full data JSON file can be time-consuming, so only do this if the option is specified.
        if isinstance(output, AlphaFoldOutput) and include_plddts:
            # There should only be one entry in the chain_to_chain_id_map (checked above). 
            # AlphaFold3 outputs the per-atom pLDDT; splitting this array evenly into num_residues sections will probably not 
            # correspond perfectly to the per-residue pLDDT, but will be a reasonable approximation. 
            num_residues = len(list(chain_to_chain_id_map.keys())[0])
            plddts_best_model = list(output.get_atom_plddts(best_model=True).values())[0]

            get_mean = lambda values : float(round(np.mean(values), 2))
            row['mean_plddt_best_model'] = get_mean(plddts_best_model) # Store the mean before merging sub-arrays.
            row['plddts_best_model'] = [get_mean(plddts) for plddts in np.array_split(plddts_best_model, num_residues)]


        df.append(row)

    df = pd.DataFrame(df)

    if (output_path is not None):
        df.to_csv(output_path, index=False)

    return df

# Functions for JSON parsing. 
# -------------------------------------------------------------------------------------------------------------------------------------------------

def default(obj):
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    raise TypeError


def load_json(path):
    '''Read a JSON file from the input path using the faster orjson parser. '''
    try:
        with open(path, 'rb') as f:
            data = f.read()
            data = orjson.loads(data)
        return data
    except Exception as err:
        print(f'load_json: Could not decode {path}, {err.msg}')
        print(data)
        return None
# -------------------------------------------------------------------------------------------------------------------------------------------------




# # Functions for analyzing interfaces in multi-chain AlphaFold structures. 
# # -------------------------------------------------------------------------------------------------------------------------------------------------

# def get_interfaces(contact_probs_df:np.ndarray, min_contact_prob=0.5):
#     '''Use the contact_probs in the AlphaFold output to locate potential inter-chain residue contacts.
    
#     :param contact_probs_df: A square DataFrame containing the contact_probs for a given structure. 
#     :param min_contact_prob: The minimum contact_prob to say whether or not two residues are likely to be in contact. 
#     :returns: A two-tuple containing (1) the number of predicted contacts and (2) a square DataFrame containing boolean
#         values indicating the interface contacts. 
#     '''
#     token_chain_ids = contact_probs_df.index.to_numpy()
#     mask = (contact_probs_df.values > min_contact_prob) # Require a minimum contact probability. 
#     mask = mask & (np.expand_dims(token_chain_ids, axis=1) != token_chain_ids)  # Don't include intra-chain contacts. 
#     # print(f'get_interfaces: {mask.sum().sum()} inter-chain residues predicted to be in contact.')
#     return mask.ravel().sum(), pd.DataFrame(mask, index=token_chain_ids, columns=token_chain_ids)


# def get_interface(contact_probs_df, chain_ids=['A', 'B'], min_contact_prob:float=0.5):
#     '''Get the interface specifically between the two specified chains.
    
#     :param contact_probs_df: A square DataFrame containing the contact_probs for a given structure. 
#     :param chain_ids: The IDs for the chains to find the interface between. No more than two chains are expected. 
#     :param min_contact_prob: The minimum contact_prob to say whether or not two residues are likely to be in contact. 
#     :returns: A square DataFrame containing boolean values indicating the interface contacts. 
#     ''' 
#     assert len(chain_ids) == 2, f'get_interface: Expected two chains, but got {len(chain_ids)}.'
#     df = get_interfaces(contact_probs_df, min_contact_prob=min_contact_prob)[1] # Get all interface contacts. 
#     mask = (df.index.values == chain_ids[0]).reshape(-1, 1) & (df.columns.values == chain_ids[1])
#     mask = mask & (df.values) # Also make sure the residues are in contact. 
#     n = mask.sum(axis=None)
#     # print(f'get_interface: Found {n} residues at the interface of chains {chain_ids[0]} and {chain_ids[1]}.')
#     return mask 


# def has_interface(contact_probs_df, chain_ids=None, min_contact_prob:float=0.5):
#     '''

#     :param contact_probs_df: A square DataFrame containing the contact_probs for a given structure. 
#     :param chain_ids: The IDs for the chains to find the interface between. No more than two chains are expected. 
#     :param min_contact_prob: The minimum contact_prob to say whether or not two residues are likely to be in contact. 
#     :returns: A two-tuple with the first element being the number of predicted contacts at the specified threshold, and the second element
#         being a boolean indicating whether or not the two chains are in contact. 
#     '''
#     mask = get_interface(contact_probs_df, chain_ids=chain_ids, min_contact_prob=min_contact_prob)
#     n = mask.sum(axis=None)
#     return n, n > 0


# def get_interface_idxs(contact_probs_df, chain_ids=['A', 'B'], min_contact_prob:float=0.5, shift:bool=True):
#     '''Get the indices of the residues in the two specified chains participating in an interface.
    
#     :param contact_probs_df: A square DataFrame containing the contact_probs for a given structure. 
#     :param chain_ids: The IDs for the chains to find the interface between. No more than two chains are expected. 
#     :param min_contact_prob: The minimum contact_prob to say whether or not two residues are likely to be in contact. 
#     '''
#     token_chain_ids = contact_probs_df.index.values # Get the token chain IDs from the interface DataFrame. 

#     # def _shift_idxs(idxs:np.ndarray, chain_id:str='A'):
#     #     delta = np.where(token_chain_ids == chain_id)[0][0] # Get the first occurrence of the chain ID. 
#     #     return idxs - delta # Subtract the shift from the indices. 

#     def _get_shift(chain_id:str):
#         return np.where(token_chain_ids == chain_id)[0][0] # Get the first occurrence of the chain ID. 

#     mask = get_interface(contact_probs_df, chain_ids=chain_ids, min_contact_prob=min_contact_prob)
#     idxs =  dict(zip(chain_ids, np.where(mask)))
#     shifts = {chain_id:_get_shift(chain_id) for chain_id in chain_ids}
    
#     if shift:
#         return idxs, {chain_id:idxs_ - shifts[chain_id] for chain_id, idxs_ in idxs.items()}
#     else:
#         return idxs
# -------------------------------------------------------------------------------------------------------------------------------------------------


COLABFOLD_FILE_NAME_PATTERN = r'({gene_ids})_relaxed_rank_001_alphafold2_ptm_model_\d_seed_000.pdb'

def copy_structures(gene_ids:list, source_dir:str=None, file_name_pattern=COLABFOLD_FILE_NAME_PATTERN, output_dir:str=None):
    '''Copy structures from the specified source directory to the output directory, and create the output directory if it
    does not already exist. The structure files in the output directory will be renamed according to their gene ID.
    
    :param gene_ids: The list of gene IDs to copy the structures for. 
    :param source_dir: The directory containing the structures. 
    :param file_name_pattern: The regex pattern matching the structure files to copy over. There should be one capturing group 
        matching the gene ID in the file name. 
    :param output_dir: The destination directory for the copied structure files.
    '''
    os.makedirs(output_dir, exist_ok=True)
    file_name_pattern = file_name_pattern.format(gene_ids='|'.join(gene_ids))

    for path in glob.glob(os.path.join(source_dir, '**', '*')):
        match_ = re.search(file_name_pattern, path)
        if match_ is None:
            continue 
        else:
            ext = os.path.splitext(path)[-1] # Get the source file extension. 
            output_path = os.path.join(output_dir, match_.group(1) + f'{ext}')
            subprocess.run(f'cp {path} {output_path}', shell=True, check=True)



def apply_filters(filters:dict, df:pd.DataFrame, return_idxs=False):
    keep = None
    for name, filter_ in filters.items(): # mask should correspond to things failing the test. 
        keep = ~filter_ if (keep is None) else (keep & ~filter_)
        print(f'apply_filters: {filter_.sum()} entries removed by {name}.')

    if return_idxs:
        return df[keep].copy(), df[~keep].index.values  
    else:
        return df[keep].copy()


def get_pairwise_alignments(seqs, mode:str='global', metric='identities', normalize:bool=True):
    '''Returns an n-by-n DataFrame containing the pairwise identity of each sequence in the input. 
    
    :param seqs: pd.Series containing the sequences to compare.
    :param mode: The alignment mode, either local or global. The mode is global by default. 

    '''
    n = len(seqs)
    df = pd.DataFrame(np.zeros((n, n)), columns=seqs.index, index=seqs.index)
    aligner =  PairwiseAligner()
    aligner.mode = mode 

    for ((id_1, seq_1), (id_2, seq_2)) in itertools.combinations(seqs.to_dict().items(), 2):
        alignment = aligner.align(seq_1, seq_2)[0]

        n = len(alignment[0]) if normalize else 1
        df.loc[id_1, id_2] = getattr(alignment.counts(), metric) / n
        df.loc[id_2, id_1] = getattr(alignment.counts(), metric) / n
    
    # np.fill_diagonal(df.values, 1) # Because the self-alignments are not computed. 
    # for id_ in seqs.index:
    #     df.loc[id_, id_] = np.nan
    return df


