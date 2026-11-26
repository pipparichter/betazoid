import numpy as np 
import pandas as pd 


class BEDFile():
    '''A class for reading and writing BED files, which are needed as input for the infer_experiment program.'''
    fields = ['genome_id', 'start', 'stop', 'gene_id', 'score', 'strand']

    def __init__(self):
        pass 

    @classmethod
    def from_df(cls, df:pd.DataFrame):

        df = df.copy()
        df['start'] = df.start - 1 # Switch to 0-indexed for BED.
        df['score'] = '.'
        df = df[BEDFile.fields].copy()
        df = df.astype({'start':int, 'stop':int})

        obj = cls()
        obj.df = df.copy()
        return obj 

    def write(self, path:str):
        self.df.to_csv(path, header=False, index=False, sep='\t')