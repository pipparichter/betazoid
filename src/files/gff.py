import numpy as np 
import pandas as pd 


class GFFFile():
    '''A class for reading and writing GFF files, which are needed as input for the featureCounts program.'''
    fields = ['genome_id', 'tool', 'feature', 'start', 'stop',  'score', 'strand', 'frame', 'gene_id']

    def __init__(self):
        pass 

    @classmethod
    def from_df(cls, df:pd.DataFrame, tool:str='Prodigal'):

        for col in ['genome_id', 'start', 'stop', 'strand', 'gene_id']:
            assert col in df.columns, f'gff_file_from_df: DataFrame is missing column {col}.'

        df = df[['genome_id', 'start', 'stop', 'strand', 'gene_id']].copy()
        df['gene_id'] = df.gene_id.apply(lambda gene_id : f'ID={gene_id}') # Needs to be in this format for featureCounts.
        df['tool'], df['frame'], df['score'], df['feature'] = tool, 0, '.', 'CDS'
        
        # Make sure these are in the right order... 
        df = df[GFFFile.fields].copy()

        obj = cls()
        obj.df = df.copy()
        return obj 

    def write(self, path:str):
        self.df.to_csv(path, header=False, index=False, sep='\t')