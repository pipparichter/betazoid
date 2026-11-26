import numpy as np 
import pandas as pd 
from tqdm import tqdm
import re  
import os 
import matplotlib.pyplot as plt 
import networkx as nx
import seaborn as sns

get_node_type = lambda node_id : node_id.split(':')[0]
get_position = lambda node_id : int(node_id.split(':')[1])
get_edge_type = lambda contact_id : '-'.join(sorted([get_node_type(node_id) for node_id in contact_id.split('-')]))


def get_contact_id(row):
    '''Construct a contact_id from a contact_df entry. These IDs are of the form {node_type}:{position}. The contact IDs are necessarily order-invariant; 
    in other words, the contact ID for an edge (u, v) must be the same ad the contact ID for (v, u).'''
    contact_id = sorted([f'{row.gene_id_0}:{row.residue_num_0}', f'{row.gene_id_1}:{row.residue_num_1}'])
    # contact_id = sorted([f'{row.gene_id_0}:0', f'{row.gene_id_1}:0'])
    return '-'.join(contact_id)


class PPI():

    @staticmethod
    def _get_contact_idxs(scores:np.ndarray, ids:np.ndarray, min_score:float=None):
        '''Use the contact_probs in the AlphaFold output to locate potential inter-chain residue contacts.
        
        :param scores: A square numpy array containing the contact_probs or iPTMs for a given structure. 
        :param ids: Either chain_ids or token_chain_ids. 
        :param idx: The zero-indexed contact location relative to the token_chain_ids array. 
        :param min_score: The minimum score to say whether or not two residues are likely to be in contact. 
        :returns: A list of two-tuples containing the indices where contacts occur.
        '''
        assert isinstance(scores, np.ndarray), f'get_contact_idxs: Expected scores to be a numpy array, but got {type(scores)}'
        mask = (scores > min_score) # Require a minimum contact score. 
        # expand_dims adds a new axis at the specified position, so the ids array becomes shape (n, 1) and (1, n)
        mask = mask & (np.expand_dims(ids, axis=1) != np.expand_dims(ids, axis=0))  # Don't include intra-chain contacts. 
        mask[np.tril_indices_from(mask, k=-1)] = False # Don't include duplicate contacts, as the matrix is symmetric.
        return list(zip(*np.where(mask))) # Gets the contact indices as a list of two-tuples (i1, j1), (12, j2), ...


    @staticmethod
    def _get_residue_num(idx, token_chain_ids:np.ndarray):
        '''

        :param idx: The zero-indexed contact location relative to the token_chain_ids array. 
        :param token_chain_ids: The token_chain_ids array from the AlphaFold output. 
        :returns: A two-tuple containing (1) the chain ID and (2) zero-indexed residue number relative to the start of the chain. 
        '''
        # token_chain_ids is an array like [A, A, A, A, A, B, B, B, C, C, ...]. 
        chain_start_idxs = dict(zip(*np.unique(token_chain_ids, return_index=True))) # This is a dictionary mapping the chain IDs to their start indices.
        chain_id = token_chain_ids[idx] # Get the chain that the specified index belongs to. 
        return (chain_id, idx - chain_start_idxs[chain_id])

    @staticmethod 
    def _parse_output(output, min_contact_prob:float=0.5, best_model:bool=False):
        '''
        '''    
        token_chain_ids = output.get_token_chain_ids()
        chain_ids = np.unique(token_chain_ids)
        chain_id_to_chain_map = output.get_chain_id_to_chain_map()

        models = output.models if (not best_model) else [output.best_model]
        df = list()
        for model in models:

            data = output.get_model_data(model, fields=['contact_probs', 'pae', 'chain_ptm', 'ptm', 'iptm'])
            contact_idxs = PPI._get_contact_idxs(data['contact_probs'], ids=token_chain_ids, min_score=min_contact_prob)
            output.clear()

            for idxs in contact_idxs:
                row = dict()
                for i, idx in enumerate(idxs):
                    row[f'idx_{i}'] = idx 
                    row[f'chain_id_{i}'], residue_num = PPI._get_residue_num(idx, token_chain_ids)

                    seq = chain_id_to_chain_map.get(row[f'chain_id_{i}'], None) # Only the protein chains are in the chains dictionary, but there could be contacts defined with ligands.
                    if seq is not None: # seq is None if the chain ID corresponds to a ligand. 
                        row[f'residue_num_{i}'] = residue_num
                        row[f'residue_{i}'] = seq[residue_num]
                        row[f'seq_{i}'] = seq # Need this to match the chain with the gene ID (not a better way to do this without chain descriptions). 
                        row[f'chain_ptm_{i}'] = data['chain_ptm'][chain_ids == row[f'chain_id_{i}']].item()

                row['pae'] = data['pae'][idxs[0], idxs[1]] # PAE is not symmetric. 
                row['contact_prob'] = data['contact_probs'][idxs[0], idxs[1]] # This should be symmetric. 
                row['name'] = output.name 
                row['model'] = model
                row['best_model'] = model == output.best_model
                row['ptm'] = data['ptm']
                row['iptm'] = data['iptm']
                df.append(row)

        return pd.DataFrame(df)


    @classmethod
    def from_file(cls, path:str, contact_id_func=get_contact_id, gene_id_to_cluster_id_map:dict=None):
        '''
        
        :param path 
        :param contact_id_func 
        :param gene_id_to_cluster_id_map
        '''
        obj = cls()
        obj.df = pd.read_csv(path)

        if gene_id_to_cluster_id_map is not None:
            obj.df['cluster_id_0'] = obj.df.gene_id_0.map(gene_id_to_cluster_id_map)
            obj.df['cluster_id_1'] = obj.df.gene_id_1.map(gene_id_to_cluster_id_map)
        # Make sure to assign the contact ID after updating the clusters, in case the contact ID function uses these.
        obj.df['contact_id'] = obj.df.apply(contact_id_func, axis=1)

        return obj 

    @classmethod
    def from_outputs(cls, outputs:list, min_contact_prob:float=0.5, contact_id_func=get_contact_id, seq_to_gene_id_map:dict=None, gene_id_to_cluster_id_map:dict=None):
        obj = cls()
        df = pd.concat([PPI._parse_output(output, min_contact_prob=min_contact_prob) for output in tqdm(outputs, desc='PPI.from_outputs')])
        df['gene_id_0'] = df.seq_0.map(seq_to_gene_id_map)
        df['gene_id_1'] = df.seq_1.map(seq_to_gene_id_map)
        df['cluster_id_0'] = df.gene_id_0.map(gene_id_to_cluster_id_map)
        df['cluster_id_1'] = df.gene_id_1.map(gene_id_to_cluster_id_map)
        df['contact_id'] = df.apply(contact_id_func, axis=1)
        obj.df = df 
        return obj

    def write(self, path:str):
        self.df.set_index('name').to_csv(path) 

    def to_df(self, best_model:bool=True):
        df = self.df.copy()
        df = df[df.best_model].copy() if best_model else df 
        return df

    def get_graph(self, edge_types:list=None, min_contact_prob:float=0.5, node_ids:list=None):
        '''Build an undirected graph encoding the contacts. 
        
        '''
        graph = nx.Graph()
        graph_df = self.df[self.df.contact_prob > min_contact_prob].copy()
        graph_df['num_models'] = graph_df.groupby('name').model.transform('nunique')
        graph_df = graph_df.sort_values('contact_prob', ascending=False).drop_duplicates('contact_id')
        graph_df['edge_type'] = graph_df.contact_id.apply(get_edge_type)

        # for edge_type, df in graph_df.groupby('edge_type'):
            # print(f'get_contact_graph: Number of {edge_type} edges:', len(df))

        if edge_types is not None: # If edge types are specified, filter for those before constructing the graph. 
            graph_df = graph_df[graph_df.edge_type.isin(edge_types)].copy()

        if node_ids is None:
            node_ids = np.unique([node_id for node_ids in graph_df.contact_id for node_id in node_ids.split('-')])

        assert np.all([re.match(r'.+:\d+', node_id) for node_id in list(graph.nodes)]), f'get_contact_graph: Some of the node IDs are not in the correct format.'

        graph.add_nodes_from(node_ids)

        for contact_id in graph_df.contact_id:
            # Only include edges where at least one node is in the node_ids list.
            if not np.any(np.isin(contact_id.split('-'), node_ids)):
                continue
            graph.add_edge(*contact_id.split('-'))
        return graph 


def ppi_plot_graph(graph:nx.Graph, palette=dict(), k:float=0.3, color:str='lightgray', ax=None):
    '''Construct a networkx Graph object using the contacts in the df, and plot the graph with a custom
    layout, where nodes are positioned in columns corresponding to groups (see get_pos)
    '''
    node_colors = [palette.get(get_node_type(node_id), color) for node_id in graph.nodes] 
    node_ids = list(graph.nodes)

    pos = nx.spring_layout(graph, k=k)
    nx.draw_networkx_nodes(graph, pos=pos, node_color=node_colors, label=node_ids)
    nx.draw_networkx_edges(graph, pos=pos, edge_color='black')
    nx.draw_networkx_labels(graph, pos, labels=dict(zip(node_ids, node_ids)))

    for _, spine in ax.spines.items():
        spine.set_visible(False)







def plot_contact_profile(df, node_type:str=None, edge_types=None, ax:plt.Axes=None, x_min:int=0, x_max:int=100, min_contact_prob:float=0, metric:str='num_contacts', **kwargs):
    '''Construct a networkx Graph object using the contacts in the df.

    :param df:
    :param metric
    :returns None:
    '''

    figure_df = pd.DataFrame({metric:get_contact_profile(df, node_type=node_type, edge_types=edge_types, metric=metric, min_contact_prob=min_contact_prob)})
    figure_df = figure_df.reset_index(names='position', drop=False)

    color = kwargs.get('color', 'gray')
    alpha = kwargs.get('alpha', 1)
    label = kwargs.get('label', None)
    legend = kwargs.get('legend', False)

    # sns.lineplot(figure_df, x='position', y='degree', color=color, ax=ax, alpha=alpha, edgecolor='black', linewidth=0.5)
    sns.lineplot(figure_df, x='position', y=metric, color=color, ax=ax, alpha=alpha, linewidth=1, label=label, legend=legend)
    ax.set_xticks(np.arange(x_min, x_max, 10), labels=np.arange(x_min, x_max, 10))
    ax.set_xlim(xmin=x_min, xmax=x_max)






# def get_contacts_pooled(output, min_iptm:float=0.1):
#     '''Obtain protein-protein interactions from the pooled AlphaFold co-fold, based on the ipTM scores.
#     This approach is based on the work presented in https://www.biorxiv.org/content/10.1101/2025.07.01.662654v2. 

#     :param 
#     :param 
#     :return
#     ''' 
#     pae_mins = output.get_chain_pair_pae_mins(mean_pool=False, best_model=False)
#     ptms = output.get_chain_ptms(mean_pool=False, best_model=False)
#     iptms = output.get_chain_pair_iptms(mean_pool=False, best_model=False)

#     chain_ids = np.unique(np.array(output.get_chain_ids()))
#     chains = output.get_chain_id_to_chain_map()

#     df = list()
#     for model in iptms.keys():

#         contact_idxs = get_contact_idxs(np.array(iptms[model]), chain_ids, min_score=min_iptm) # This is a list of two-tuples.
#         for idxs in contact_idxs:
#             row = dict()
#             for i, idx in enumerate(idxs):
#                 row[f'chain_id_{i}'] = chain_ids[idx]
#                 row[f'seq_{i}'] = chains.get(row[f'chain_id_{i}'], None) # Only the protein chains are in the chains dictionary, but there could be contacts defined with ligands.
#                 row[f'ptm_{i}'] = ptms[model][idx]
#             row['pae_min'] = pae_mins[model][idxs[0]][idxs[1]] # PAE is not symmetric. 
#             row['iptm'] = iptms[model][idxs[0]][idxs[1]] # PAE is not symmetric. 
#             row['name'] = output.name 
#             row['model'] = model

#             df.append(row)
#     if len(df) == 0:
#         print(f'get_contacts: No contacts found for {output.name}')
#     return pd.DataFrame(df)
