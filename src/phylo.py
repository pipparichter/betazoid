import matplotlib.pyplot as plt 
from Bio import Phylo
import copy 


class Tree():

    @classmethod
    def from_file(cls, path:str, tool:str=None):
        tree = Phylo.read(path, "newick")
        print('Tree.from_file: Number of leaves in tree:', len(tree.get_terminals()))
        return cls(tree, tool=tool)


    def get_subset(self, ids:list, level:int=0):

        clade = self.tree.common_ancestor(ids)
        path = list(self.tree.get_path(clade))

        print(f'Tree.get_subset: Length of path to clade: {len(path)}')
        print(f'Tree.get_subset: Number of leaves in specified level: {len(path[level].get_terminals())}')

        clade = copy.deepcopy(path[level])
        tree = Phylo.BaseTree.Tree(root=clade, rooted=True)

        obj = self.__init__(tree, tool=self.tool)
        return obj 


    def __init__(self, tree, tool:str=None):

        self.tree = tree
        self.tree.root_at_midpoint()
        self.tool = tool.lower() if (tool is not None) else tool

        self.min_branch_support = 0.7 if (self.tool == 'fasttree') else 70

  
    def plot_tree(self, label_colors:dict=None, label_func=None):
        '''Plot a Tree.

        :param label_colors: A dictionary mapping node names to colors. 
        :param label_func: A function which takes a node name as input, and returns the label to show on the plot.
        '''

        fig, ax = plt.subplots(figsize=(20, len(tree.get_terminals()) / 5))

        for clade in self.tree.find_clades():
            if clade.confidence is not None:
                if clade.confidence < self.min_branch_support:
                    clade.color = 'gray'
                    clade.width = 0.6
                else:
                    clade.color = 'black'
                    clade.width = 1.2

        # This collapses uncertain branches. If the confidence of a branch leading into a clade is less than self.min_branch_support, then
        # find the parent of that clade. If the parent exists, then replace the problematic clade with its children, effectively removing that branch.
        for clade in list(self.tree.find_clades(order="postorder")):
            if clade.confidence is not None and clade.confidence < self.min_branch_support:
                parent = next((p for p in self.tree.find_clades() if clade in p.clades), None)
                if parent:
                    idx = parent.clades.index(clade)
                    parent.clades[idx:idx+1] = clade.clades

        for text in ax.texts:
            text.set_fontsize(8)

        Phylo.draw(self.tree, axes=ax, do_show=False, branch_labels=None, show_confidence=True, label_colors=label_colors, label_func=label_func)
        ax.set_axis_off()
        plt.show()