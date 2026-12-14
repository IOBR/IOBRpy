import numpy as np
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import os

def norm_to_one(ref, pseudo_min):
    
    ref_index = ref.index
    ref_columns = ref.columns
    
    ref = ref.to_numpy()
    g = ref.shape[1]

    phi = ref / np.sum(ref, axis = 1, keepdims=True) * (1 - pseudo_min * g) + pseudo_min

    min_value = np.min(ref, axis = 1)
    which_row = min_value > 0
    if np.any(which_row):
            phi[which_row, :] = ref[which_row, :] / np.sum(ref[which_row, :], axis = 1, keepdims=True)
    
    phi = pd.DataFrame(phi, index = ref_index, columns = ref_columns)
    return phi


def collapse(ref, labels, n_cores=1):
    if ref.shape[0] != len(labels):
        raise ValueError("nrow(ref) and length(labels) do not match")
    groups = {}
    for row, label in enumerate(labels):
        if label is not None:
            groups.setdefault(label, []).append(row)
    if any(label is None for label in labels):
        print("Warning: NA found in the cell type/state labels. These cells will be excluded!")

    values = ref.to_numpy()
    def group_sum(rows):
        return values[rows].sum(axis=0)

    if n_cores > 1 and len(groups) > 1:
        with ThreadPoolExecutor(max_workers=min(n_cores, len(groups))) as pool:
            sums = list(pool.map(group_sum, groups.values()))
    else:
        sums = [group_sum(rows) for rows in groups.values()]
    return pd.DataFrame(sums, index=list(groups), columns=ref.columns)


def expressed_cells(ref, n_cores):
    """Count positive cells in bounded column blocks, preserving gene order."""
    values = ref.to_numpy()
    n_cells, n_genes = values.shape
    if not n_genes:
        return np.empty(0, dtype=np.intp)
    width = max(1, min((n_genes + n_cores - 1) // n_cores, (4 << 20) // max(1, n_cells)))
    starts = range(0, n_genes, width)

    def count(start):
        return np.count_nonzero(values[:, start:start + width] > 0, axis=0)

    if n_cores > 1 and len(starts) > 1:
        with ThreadPoolExecutor(max_workers=min(n_cores, len(starts))) as pool:
            return np.concatenate(list(pool.map(count, starts)))
    return np.concatenate([count(start) for start in starts])


def validate_input(input):
        input_ndarray = input.to_numpy()
        if np.max(input_ndarray) <= 1:
            print("Warning: input seems to be normalized.")
        elif np.max(input_ndarray) < 20:
            print("Warning: input seems to be log-transformed. Please double \
                  check your input. Log transformation should be avoided")
        
        if np.any(input_ndarray < 0) or np.any(np.isinf(input_ndarray)):
            raise ValueError("Error: input contains negative, non-finite or \
                             non-numeric values. Please double check your \
                             input is unnormalized and untransformed raw count.")
        
        if input.columns.empty:
            raise ValueError("Error: please specify the colnames of mixture / \
                             reference using gene identifiers!")

        if not isinstance(input, pd.DataFrame):
            raise ValueError("Error: the type of mixture and reference need \
                             to be DataFrame!")
        

def filter_bulk_outlier(mixture, outlier_cut, outlier_fraction):

    mixture_ndarray = mixture.to_numpy()

    mixture_norm = mixture_ndarray / np.sum(mixture_ndarray, axis = 1, keepdims=True)

    outlier_idx = np.sum(mixture_norm > outlier_cut, axis = 0) / mixture_norm.shape[0] > outlier_fraction

    mixture = mixture.loc[:, ~outlier_idx]
    print("Number of outlier genes filtered from mixture =", np.sum(outlier_idx))
    return mixture

def assign_category(input_genes, species):
    """
    Assign each input gene to one (or more) predefined categories
    (Rb, Mrp, other_Rb, chrM, MALAT1, chrX, chrY, etc.).

    Parameters
    ----------
    input_genes : list-like
        Gene identifiers (column names of the input matrix).
    species : {"hs", "mm"}
        Human ("hs") or mouse ("mm"). Controls which gene list file is used.

    Returns
    -------
    pandas.DataFrame
        Boolean matrix of shape (n_genes, n_categories), where rows are
        input genes (same order as `input_genes`) and columns are categories.
        True indicates that the gene belongs to that category.
    """
    assert species in ["hs", "mm"], "species must be 'hs' or 'mm'"

    if species == "hs":
        gene_list_path = os.path.join(
            os.path.split(__file__)[0], "txt", "genelist.hs.new.txt"
        )
    else:  # species == "mm"
        gene_list_path = os.path.join(
            os.path.split(__file__)[0], "txt", "genelist.mm.new.txt"
        )

    gene_list = pd.read_table(gene_list_path, sep="\t", header=None)

    # Detect whether input genes are mostly Ensembl IDs or gene symbols
    use_ensembl = sum(gene[:3] == "ENS" for gene in input_genes) > len(input_genes) * 0.8

    if use_ensembl:
        print("EMSEMBLE IDs detected.")
        # Strip version suffix from Ensembl IDs (e.g. ENSG000001.1 -> ENSG000001)
        input_genes_short = [gene.split(".")[0] for gene in input_genes]
        # gene_list: column 0 = category, column 1 = Ensembl ID
        gene_df = gene_list.iloc[:, [0, 1]].copy()
    else:
        print("Gene symbols detected.")
        input_genes_short = list(input_genes)
        # gene_list: column 0 = category, column 2 = gene symbol
        gene_df = gene_list.iloc[:, [0, 2]].copy()

    # Make column names explicit for clarity
    gene_df.columns = ["category", "gene"]

    # Convert input gene list to numpy array for fast membership checks
    input_arr = np.array(input_genes_short)

    # Build a boolean matrix: rows = input_genes, columns = categories
    categories = gene_df["category"].unique()
    logic = []

    for cat in categories:
        # Subset rows of gene_df that belong to this category
        subset = gene_df[gene_df["category"] == cat]
        genes_in_cat = subset["gene"].to_numpy()

        # Boolean vector: for each input gene, is it in this category?
        logic.append(np.isin(input_arr, genes_in_cat))

    # Stack along columns to shape (n_genes, n_categories)
    logic = np.column_stack(logic)

    gene_group_matrix = pd.DataFrame(
        logic,
        index=input_genes,     # keep original gene names as index
        columns=categories,    # category names as columns
    )

    return gene_group_matrix

def cleanup_genes(input : pd.DataFrame, input_type, species, gene_group, exp_cells=1, n_cores=1):
    
    assert species in ["hs", "mm"]
    a = ["other_Rb", "chrM", "chrX", "chrY", "Rb", "Mrp", "act", "hb", "MALAT1"]
    assert all([g in a for g in gene_group])
    assert input_type in ["GEP", "count.matrix"]
    
    if input_type == "GEP":
        exp_cells = min(exp_cells, 1)
        print("As the input is a collpased GEP, exp.cells is set to min(exp.cells,1)")
    
    category_matrix = assign_category(input_genes = input.columns, species = species)
    category_matrix = category_matrix.loc[:, gene_group]

    print("number of genes filtered in each category: ")
    print(np.sum(category_matrix, axis = 0))

    exclude_idx = np.sum(category_matrix, axis=1) > 0
    print("A total of", exclude_idx.sum(), "genes from", gene_group, "have been excluded")
    input_filtered = input.loc[:, ~exclude_idx]
    
    if exp_cells > 0:
        exclude_lowexp_idx = expressed_cells(input_filtered, n_cores) >= exp_cells
        print("A total of", (~exclude_lowexp_idx).sum(), "gene expressed in fewer than", exp_cells, "cells have been excluded")
        input_filtered = input_filtered.loc[:, exclude_lowexp_idx]
    else:
        print("A total of 0 lowly expressed genes have been excluded")
    
    return input_filtered


def select_gene_type(input : pd.DataFrame, gene_type):
    assert all([g in ["protein_coding", "pseudogene", "lincRNA"] for g in gene_type])
    
    input_genes = input.columns
    gene_tab_path = os.path.join(os.path.split(__file__)[0], "txt", "gencode.v22.broad.category.txt")
    gene_list = pd.read_table(gene_tab_path, sep="\t", header=None)
    
    if sum(1 for gene in input_genes if gene[:3] == "ENS") > len(input_genes) * 0.8:
        print("EMSEMBLE IDs detected.")
        input_genes = [gene.split(".")[0] for gene in input_genes]
        gene_id_column = 7
    else:
        print("Gene symbols detected.")
        gene_id_column = 4

    gene_df = gene_list[[gene_id_column, 8]].drop_duplicates(subset=gene_id_column)
    category_by_gene = gene_df.set_index(gene_id_column)[8]

    # Keep one entry per input column so missing annotations are skipped in place.
    categories = category_by_gene.reindex(input_genes).rename("category")
    keep = categories.isin(gene_type)

    print("number of genes retained in each category: ")
    print(categories[keep].value_counts())
    return input.loc[:, keep.to_numpy()]
