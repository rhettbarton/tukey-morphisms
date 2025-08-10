"""
Tukey Morphisms Between Finite Relations

This package provides tools for creating finite binary relations and determining
whether Tukey morphisms exist between them.

Based on: Barton, Rhett, "Tukey Morphisms Between Finite Binary Relations" (2021).
Boise State University Theses and Dissertations. 1868.
https://doi.org/10.18122/td.1868.boisestate
"""

import numpy as np
import pandas as pd
import networkx as nx
from itertools import combinations_with_replacement, combinations, permutations
from typing import List, Tuple, Optional, Dict, Any, Union
import pickle
import os
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
import logging

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class TukeyMorphismAnalyzer:
    """
    Main class for analyzing Tukey morphisms between finite binary relations.
    """
    
    def __init__(self, max_size: int = 5, output_dir: str = "output"):
        """
        Initialize the analyzer.
        
        Args:
            max_size: Maximum size for relation dimensions (default 5)
            output_dir: Directory to save outputs
        """
        self.max_size = max_size
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(exist_ok=True)
        
        # Storage for relations and morphisms
        self.relations: List[np.ndarray] = []
        self.skeleton_relations: List[np.ndarray] = []
        self.morphism_matrix: Optional[np.ndarray] = None
        self.characteristics_df: Optional[pd.DataFrame] = None
        
    def graph_from_matrix(self, matrix: np.ndarray, plot_graph: bool = False, 
                         graph_name: str = "", save_path: Optional[str] = None) -> nx.Graph:
        """
        Convert incidence matrix to NetworkX bipartite graph.
        
        Args:
            matrix: Binary incidence matrix
            plot_graph: Whether to plot the graph
            graph_name: Name for the graph
            save_path: Path to save the plot
            
        Returns:
            NetworkX bipartite graph
        """
        if matrix.size == 0:
            return nx.Graph()
            
        rows, cols = matrix.shape
        G = nx.Graph()
        
        # Add nodes with bipartite attribute
        G.add_nodes_from(range(rows), bipartite=0, node_type='A-')
        G.add_nodes_from(range(rows, rows + cols), bipartite=1, node_type='A+')
        
        # Add edges based on matrix
        edges = []
        for i in range(rows):
            for j in range(cols):
                if matrix[i, j] == 1:
                    edges.append((i, rows + j))
        G.add_edges_from(edges)
        
        if plot_graph:
            self._plot_bipartite_graph(G, graph_name, save_path)
            
        return G
    
    def _plot_bipartite_graph(self, G: nx.Graph, title: str = "", save_path: Optional[str] = None):
        """Plot a bipartite graph with proper layout."""
        plt.figure(figsize=(8, 6))
        
        # Get bipartite node sets
        top_nodes = [n for n, d in G.nodes(data=True) if d.get('bipartite') == 0]
        bottom_nodes = [n for n, d in G.nodes(data=True) if d.get('bipartite') == 1]
        
        # Create layout
        pos = {}
        for i, node in enumerate(top_nodes):
            pos[node] = (i, 1)
        for i, node in enumerate(bottom_nodes):
            pos[node] = (i, 0)
        
        # Draw graph
        nx.draw_networkx_nodes(G, pos, nodelist=top_nodes, node_color='lightblue', 
                              node_size=300, label='A-')
        nx.draw_networkx_nodes(G, pos, nodelist=bottom_nodes, node_color='lightcoral', 
                              node_size=300, label='A+')
        nx.draw_networkx_edges(G, pos, alpha=0.7)
        nx.draw_networkx_labels(G, pos, font_size=8)
        
        plt.title(title)
        plt.legend()
        plt.axis('off')
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    def generate_finite_relations(self, u_sizes: List[int], v_sizes: List[int]) -> List[np.ndarray]:
        """
        Generate all finite relations of given sizes.
        
        Args:
            u_sizes: Sizes for A- (rows)
            v_sizes: Sizes for A+ (columns)
            
        Returns:
            List of binary matrices representing relations
        """
        relations = []
        
        for u_size in u_sizes:
            for v_size in v_sizes:
                logger.info(f"Generating relations of size {u_size}x{v_size}")
                
                # Generate all possible column vectors (excluding zero vector)
                column_vectors = []
                for i in range(1, 2**v_size):  # Exclude 0 (all zeros)
                    binary_str = format(i, f'0{v_size}b')
                    column_vectors.append([int(b) for b in binary_str])
                
                # Generate all combinations with replacement
                for combo in combinations_with_replacement(range(len(column_vectors)), u_size):
                    matrix = np.array([column_vectors[i] for i in combo])
                    relations.append(matrix)
        
        # Add empty relation
        relations.insert(0, np.zeros((1, 1), dtype=int))
        
        logger.info(f"Generated {len(relations)} relations")
        self.relations = relations
        return relations
    
    def count_graph_generation(self, u_sizes: List[int], v_sizes: List[int]) -> int:
        """Estimate the number of relations that will be generated."""
        count = 0
        for u_size in u_sizes:
            for v_size in v_sizes:
                # Number of non-zero column vectors
                num_vectors = 2**v_size - 1
                # Combinations with replacement
                from math import comb
                count += comb(num_vectors + u_size - 1, u_size)
        return count + 1  # +1 for empty relation
    
    def dual_relation(self, matrix: np.ndarray) -> np.ndarray:
        """Find the dual of a finite relation."""
        return (1 - matrix).T
    
    @lru_cache(maxsize=1000)
    def _cached_dominating_number(self, matrix_tuple: tuple) -> Optional[int]:
        """Cached version of dominating number calculation."""
        matrix = np.array(matrix_tuple)
        return self._dominating_number_impl(matrix)
    
    def _dominating_number_impl(self, matrix: np.ndarray) -> Optional[int]:
        """Implementation of dominating number calculation."""
        if matrix.size == 0:
            return None
            
        rows, cols = matrix.shape
        
        # Check if dominating family exists
        if np.any(np.sum(matrix, axis=1) == 0):
            return None
        
        # Test for dominating number = 1
        if rows in np.sum(matrix, axis=0):
            return 1
        
        # Test for dominating numbers 2 through 6
        for d in range(2, min(7, cols + 1)):
            for combo in combinations(range(cols), d):
                union = np.max(matrix[:, combo], axis=1)
                if np.sum(union) == rows:
                    return d
        
        # For larger dominating numbers, use greedy approach
        return self._greedy_dominating_number(matrix)
    
    def dominating_number(self, matrix: np.ndarray) -> Optional[int]:
        """
        Find the dominating number of a finite relation using caching.
        
        Args:
            matrix: Binary incidence matrix
            
        Returns:
            Dominating number or None if no dominating family exists
        """
        # Convert to tuple for caching
        matrix_tuple = tuple(map(tuple, matrix))
        return self._cached_dominating_number(matrix_tuple)
    
    def _greedy_dominating_number(self, matrix: np.ndarray) -> int:
        """Greedy algorithm for finding dominating number."""
        rows, cols = matrix.shape
        uncovered = set(range(rows))
        selected_cols = []
        
        while uncovered:
            # Find column that covers the most uncovered rows
            best_col = -1
            best_coverage = -1
            
            for col in range(cols):
                coverage = len([row for row in uncovered if matrix[row, col] == 1])
                if coverage > best_coverage:
                    best_coverage = coverage
                    best_col = col
            
            if best_col == -1:
                break
                
            selected_cols.append(best_col)
            # Remove covered rows
            for row in range(rows):
                if matrix[row, best_col] == 1:
                    uncovered.discard(row)
        
        return len(selected_cols)
    
    def maximal_points_from_matrix(self, matrix: np.ndarray, axis: str = "cols") -> np.ndarray:
        """Identify maximal points from a matrix."""
        if axis.lower() == "cols":
            n = matrix.shape[1]
            maximal = np.ones(n, dtype=bool)
            
            for i in range(n):
                for j in range(n):
                    if i != j:
                        # Check if column j dominates column i
                        if np.all(matrix[:, j] >= matrix[:, i]) and np.any(matrix[:, j] > matrix[:, i]):
                            maximal[i] = False
                            break
            return maximal
        else:  # rows
            n = matrix.shape[0]
            maximal = np.ones(n, dtype=bool)
            
            for i in range(n):
                for j in range(n):
                    if i != j:
                        # Check if row j dominates row i
                        if np.all(matrix[j, :] >= matrix[i, :]) and np.any(matrix[j, :] > matrix[i, :]):
                            maximal[i] = False
                            break
            return maximal
    
    def minimal_points_from_matrix(self, matrix: np.ndarray, axis: str = "rows") -> np.ndarray:
        """Identify minimal points from a matrix."""
        if axis.lower() == "cols":
            n = matrix.shape[1]
            minimal = np.ones(n, dtype=bool)
            
            for i in range(n):
                for j in range(n):
                    if i != j:
                        # Check if column j is dominated by column i
                        if np.all(matrix[:, i] >= matrix[:, j]) and np.any(matrix[:, i] > matrix[:, j]):
                            minimal[i] = False
                            break
            return minimal
        else:  # rows
            n = matrix.shape[0]
            minimal = np.ones(n, dtype=bool)
            
            for i in range(n):
                for j in range(n):
                    if i != j:
                        # Check if row j is dominated by row i
                        if np.all(matrix[i, :] >= matrix[j, :]) and np.any(matrix[i, :] > matrix[j, :]):
                            minimal[i] = False
                            break
            return minimal
    
    def remove_twins(self, matrix: np.ndarray) -> np.ndarray:
        """Remove duplicate rows and columns from matrix."""
        if matrix.size == 0:
            return matrix
            
        # Remove duplicate rows
        _, unique_row_indices = np.unique(matrix, axis=0, return_index=True)
        matrix = matrix[np.sort(unique_row_indices)]
        
        # Remove duplicate columns
        _, unique_col_indices = np.unique(matrix.T, axis=0, return_index=True)
        matrix = matrix[:, np.sort(unique_col_indices)]
        
        return matrix
    
    def skeleton_bimorphic_form(self, matrix: np.ndarray) -> np.ndarray:
        """
        Reduce matrix to its skeleton bimorphic form.
        
        Args:
            matrix: Input binary matrix
            
        Returns:
            Skeleton bimorphic form of the matrix
        """
        if matrix.size == 0:
            return matrix
            
        current_matrix = matrix.copy()
        
        while True:
            maximal_cols = self.maximal_points_from_matrix(current_matrix, "cols")
            minimal_rows = self.minimal_points_from_matrix(current_matrix, "rows")
            
            # If all points are maximal/minimal, we're done with this step
            if np.all(maximal_cols) and np.all(minimal_rows):
                break
                
            # Keep only maximal columns and minimal rows
            current_matrix = current_matrix[minimal_rows][:, maximal_cols]
            
            if current_matrix.size == 0:
                break
        
        # Remove twins (duplicate rows/columns)
        current_matrix = self.remove_twins(current_matrix)
        
        return current_matrix
    
    def canonical_form(self, matrix: np.ndarray) -> np.ndarray:
        """
        Convert matrix to canonical form by sorting rows and columns by degree.
        
        Args:
            matrix: Input binary matrix
            
        Returns:
            Matrix in canonical form
        """
        if matrix.size == 0:
            return matrix
            
        rows, cols = matrix.shape
        row_sums = np.sum(matrix, axis=1)
        col_sums = np.sum(matrix, axis=0)
        
        # Check for special cases (perfect matching and near-perfect matching)
        if np.all(row_sums == 1) and np.all(col_sums == 1) and rows == cols:
            return np.eye(rows, dtype=int)
        elif np.all(row_sums == cols - 1) and np.all(col_sums == rows - 1) and rows == cols:
            return 1 - np.eye(rows, dtype=int)
        else:
            # Sort by degree (ascending order for canonical form)
            row_order = np.argsort(-row_sums)  # Descending order (negative for reverse)
            col_order = np.argsort(-col_sums)  # Descending order
            return matrix[np.ix_(row_order, col_order)]
    
    def morphism_exists(self, A: np.ndarray, B: np.ndarray) -> bool:
        """
        Check if a Tukey morphism exists from relation A to relation B.
        
        Args:
            A: Source relation matrix
            B: Target relation matrix
            
        Returns:
            True if morphism exists, False otherwise
        """
        # Reduce to skeleton bimorphic forms
        A_skel = self.skeleton_bimorphic_form(A)
        B_skel = self.skeleton_bimorphic_form(B)
        
        # Identity check
        if np.array_equal(A_skel, B_skel):
            return True
        
        # Calculate dominating numbers
        d_A = self.dominating_number(A_skel)
        d_B = self.dominating_number(B_skel)
        
        # A morphisms onto everything when d(A) doesn't exist
        if d_A is None:
            return True
        
        # No relation morphisms onto B when d(B) doesn't exist
        if d_B is None:
            return False
        
        # All relations morphism onto B when d(B) = 1
        if d_B == 1:
            return True
        
        # d(A) < d(B) violates dominating number condition
        if d_A < d_B:
            return False
        
        # Check dual conditions
        A_dual = self.dual_relation(A_skel)
        B_dual = self.dual_relation(B_skel)
        d_A_dual = self.dominating_number(A_dual)
        d_B_dual = self.dominating_number(B_dual)
        
        # d(A_dual) > d(B_dual) violates dominating number condition
        if d_A_dual is not None and d_B_dual is not None and d_A_dual > d_B_dual:
            return False
        
        # Special case: Two-ladder relations
        if d_A == 2 and d_A_dual == 2:
            A_skel = np.array([[1, 0], [0, 1]])
        if d_B == 2 and d_B_dual == 2:
            B_skel = np.array([[1, 0], [0, 1]])
        
        # Ladder conditions
        rows_A, cols_A = A_skel.shape
        rows_B, cols_B = B_skel.shape
        
        # Check various ladder morphism conditions
        if (d_A == cols_A and cols_A == rows_A and d_A > d_B and 
            d_B == cols_B and cols_B == rows_B):
            return True
        
        if (d_A_dual is not None and d_B_dual is not None and
            d_A_dual == cols_A and cols_A == rows_A and d_A_dual < d_B_dual and 
            d_B_dual == cols_B and cols_B == rows_B):
            return True
        
        if (d_A == cols_A and cols_A == rows_A and d_A == d_B):
            return True
        
        if (d_B_dual is not None and d_A_dual is not None and
            d_B_dual == cols_B and cols_B == rows_B and d_A_dual == d_B_dual):
            return True
        
        # If none of the quick conditions apply, do explicit check
        return self._explicit_morphism_check(A_skel, B_skel)
    
    def _explicit_morphism_check(self, A: np.ndarray, B: np.ndarray) -> bool:
        """
        Explicitly check for morphism existence using recursive search.
        This is expensive and should only be used when quick checks fail.
        """
        if A.size == 0 or B.size == 0:
            return True
            
        rows_A, cols_A = A.shape
        rows_B, cols_B = B.shape
        
        # For small matrices, do exhaustive search
        if rows_A <= 3 and cols_A <= 3 and rows_B <= 3 and cols_B <= 3:
            return self._exhaustive_morphism_search(A, B)
        
        # For larger matrices, use heuristic approaches
        return self._heuristic_morphism_check(A, B)
    
    def _exhaustive_morphism_search(self, A: np.ndarray, B: np.ndarray) -> bool:
        """Exhaustive search for morphism (only for small matrices)."""
        rows_A, cols_A = A.shape
        rows_B, cols_B = B.shape
        
        # Generate all possible phi_minus mappings
        for phi_minus in permutations(range(rows_B), min(rows_A, rows_B)):
            if len(phi_minus) < rows_A:
                # Extend with repetitions
                for extensions in combinations_with_replacement(range(rows_B), rows_A - len(phi_minus)):
                    full_phi_minus = list(phi_minus) + list(extensions)
                    if self._check_phi_minus(A, B, full_phi_minus):
                        return True
            else:
                if self._check_phi_minus(A, B, list(phi_minus)):
                    return True
        
        return False
    
    def _check_phi_minus(self, A: np.ndarray, B: np.ndarray, phi_minus: List[int]) -> bool:
        """Check if a given phi_minus can be extended to a valid morphism."""
        rows_A, cols_A = A.shape
        rows_B, cols_B = B.shape
        
        # Try to find a valid phi_plus
        def find_phi_plus(current_phi_plus: List[int]) -> bool:
            if len(current_phi_plus) == cols_A:
                # Check if this is a valid morphism
                mapped_A = A[phi_minus, :]
                mapped_B = B[:, current_phi_plus]
                return np.all(mapped_B[phi_minus, :] >= mapped_A)
            
            # Try extending phi_plus
            for b_col in range(cols_B):
                extended_phi_plus = current_phi_plus + [b_col]
                
                # Check if partial morphism is still valid
                if len(extended_phi_plus) <= cols_A:
                    partial_A = A[phi_minus, :len(extended_phi_plus)]
                    partial_B = B[phi_minus, :][:, extended_phi_plus]
                    
                    if np.all(partial_B >= partial_A):
                        if find_phi_plus(extended_phi_plus):
                            return True
            
            return False
        
        return find_phi_plus([])
    
    def _heuristic_morphism_check(self, A: np.ndarray, B: np.ndarray) -> bool:
        """Heuristic check for morphism existence (for larger matrices)."""
        # This is a simplified heuristic - in practice, you might want more sophisticated approaches
        d_A = self.dominating_number(A)
        d_B = self.dominating_number(B)
        
        if d_A is None or d_B is None:
            return d_A is None
        
        # Basic size and dominating number checks
        if d_A < d_B:
            return False
        
        # If B is much smaller than A, likely morphism exists
        if A.shape[0] >= 2 * B.shape[0] and A.shape[1] >= 2 * B.shape[1]:
            return True
        
        # Default to conservative estimate
        return d_A >= d_B
    
    def generate_skeleton_relations(self, relations: Optional[List[np.ndarray]] = None) -> List[np.ndarray]:
        """
        Generate unique skeleton bimorphic forms from relations.
        
        Args:
            relations: List of relations to process (uses self.relations if None)
            
        Returns:
            List of unique skeleton relations
        """
        if relations is None:
            relations = self.relations
            
        if not relations:
            logger.warning("No relations to process")
            return []
        
        logger.info(f"Processing {len(relations)} relations to find skeleton forms")
        
        skeleton_relations = []
        seen_forms = set()
        
        for i, relation in enumerate(relations):
            if i % 10000 == 0:
                logger.info(f"Processed {i}/{len(relations)} relations")
            
            skeleton = self.skeleton_bimorphic_form(relation)
            canonical = self.canonical_form(skeleton)
            
            # Convert to tuple for hashing
            canonical_tuple = tuple(map(tuple, canonical))
            
            if canonical_tuple not in seen_forms:
                seen_forms.add(canonical_tuple)
                skeleton_relations.append(canonical)
        
        logger.info(f"Found {len(skeleton_relations)} unique skeleton relations")
        self.skeleton_relations = skeleton_relations
        return skeleton_relations
    
    def compute_morphism_matrix(self, relations: Optional[List[np.ndarray]] = None, 
                               use_parallel: bool = False, n_jobs: Optional[int] = None) -> np.ndarray:
        """
        Compute the morphism matrix for skeleton relations.
        
        Args:
            relations: List of relations to analyze (uses self.skeleton_relations if None)
            use_parallel: Whether to use parallel processing
            n_jobs: Number of parallel jobs (None for auto)
            
        Returns:
            Boolean matrix indicating morphism existence
        """
        if relations is None:
            relations = self.skeleton_relations
            
        if not relations:
            logger.error("No skeleton relations to analyze")
            return np.array([])
        
        n = len(relations)
        morphism_matrix = np.zeros((n, n), dtype=bool)
        
        logger.info(f"Computing morphism matrix for {n}x{n} = {n*n} pairs")
        
        if use_parallel and n > 10:
            morphism_matrix = self._compute_morphism_matrix_parallel(relations, n_jobs)
        else:
            # Sequential computation
            total_pairs = n * n
            completed = 0
            
            for i in range(n):
                for j in range(n):
                    morphism_matrix[i, j] = self.morphism_exists(relations[i], relations[j])
                    completed += 1
                    
                    if completed % 1000 == 0:
                        logger.info(f"Completed {completed}/{total_pairs} pairs ({100*completed/total_pairs:.1f}%)")
        
        self.morphism_matrix = morphism_matrix
        logger.info("Morphism matrix computation complete")
        return morphism_matrix
    
    def _compute_morphism_matrix_parallel(self, relations: List[np.ndarray], 
                                        n_jobs: Optional[int] = None) -> np.ndarray:
        """Compute morphism matrix using parallel processing."""
        import multiprocessing
        
        n = len(relations)
        morphism_matrix = np.zeros((n, n), dtype=bool)
        
        if n_jobs is None:
            n_jobs = min(multiprocessing.cpu_count(), 8)
        
        # Create list of all pairs to compute
        pairs = [(i, j) for i in range(n) for j in range(n)]
        
        def compute_pair(pair_data):
            i, j = pair_data
            return i, j, self.morphism_exists(relations[i], relations[j])
        
        # Process in parallel
        with ProcessPoolExecutor(max_workers=n_jobs) as executor:
            future_to_pair = {executor.submit(compute_pair, pair): pair for pair in pairs}
            completed = 0
            
            for future in as_completed(future_to_pair):
                i, j, result = future.result()
                morphism_matrix[i, j] = result
                completed += 1
                
                if completed % 1000 == 0:
                    logger.info(f"Completed {completed}/{len(pairs)} pairs ({100*completed/len(pairs):.1f}%)")
        
        return morphism_matrix
    
    def compute_characteristics(self, relations: Optional[List[np.ndarray]] = None) -> pd.DataFrame:
        """
        Compute characteristics for skeleton relations.
        
        Args:
            relations: List of relations to analyze
            
        Returns:
            DataFrame with relation characteristics
        """
        if relations is None:
            relations = self.skeleton_relations
            
        if not relations:
            logger.error("No relations to analyze")
            return pd.DataFrame()
        
        logger.info(f"Computing characteristics for {len(relations)} relations")
        
        characteristics = []
        
        for i, relation in enumerate(relations):
            dual_relation = self.dual_relation(relation)
            
            char_dict = {
                'index': i,
                'rows': relation.shape[0],
                'cols': relation.shape[1],
                'dominating_number': self.dominating_number(relation),
                'dual_dominating_number': self.dominating_number(dual_relation),
                'is_symmetric': np.array_equal(relation, relation.T),
                'density': np.mean(relation) if relation.size > 0 else 0
            }
            
            characteristics.append(char_dict)
        
        self.characteristics_df = pd.DataFrame(characteristics)
        logger.info("Characteristics computation complete")
        return self.characteristics_df
    
    def save_results(self, prefix: str = "tukey_morphisms"):
        """Save all computed results to files."""
        if self.morphism_matrix is not None:
            np.savetxt(self.output_dir / f"{prefix}_morphism_matrix.csv", 
                      self.morphism_matrix, delimiter=',', fmt='%d')
            logger.info(f"Saved morphism matrix to {prefix}_morphism_matrix.csv")
        
        if self.characteristics_df is not None:
            self.characteristics_df.to_csv(self.output_dir / f"{prefix}_characteristics.csv", 
                                         index=False)
            logger.info(f"Saved characteristics to {prefix}_characteristics.csv")
        
        if self.skeleton_relations:
            with open(self.output_dir / f"{prefix}_skeleton_relations.pkl", 'wb') as f:
                pickle.dump(self.skeleton_relations, f)
            logger.info(f"Saved skeleton relations to {prefix}_skeleton_relations.pkl")
        
        # Save graphs
        graphs_dir = self.output_dir / "graphs"
        graphs_dir.mkdir(exist_ok=True)
        
        for i, relation in enumerate(self.skeleton_relations):
            graph = self.graph_from_matrix(relation)
            save_path = graphs_dir / f"relation_{i:03d}.png"
            self.graph_from_matrix(relation, plot_graph=True, 
                                 graph_name=f"Relation {i}", save_path=str(save_path))
            plt.close()  # Close to save memory
    
    def load_results(self, prefix: str = "tukey_morphisms"):
        """Load previously computed results."""
        morphism_file = self.output_dir / f"{prefix}_morphism_matrix.csv"
        if morphism_file.exists():
            self.morphism_matrix = np.loadtxt(morphism_file, delimiter=',', dtype=bool)
            logger.info("Loaded morphism matrix")
        
        char_file = self.output_dir / f"{prefix}_characteristics.csv"
        if char_file.exists():
            self.characteristics_df = pd.read_csv(char_file)
            logger.info("Loaded characteristics")
        
        relations_file = self.output_dir / f"{prefix}_skeleton_relations.pkl"
        if relations_file.exists():
            with open(relations_file, 'rb') as f:
                self.skeleton_relations = pickle.load(f)
            logger.info("Loaded skeleton relations")
    
    def analyze_relations(self, u_sizes: List[int], v_sizes: List[int], 
                         use_parallel: bool = False, save_results: bool = True) -> Dict[str, Any]:
        """
        Complete analysis pipeline for Tukey morphisms.
        
        Args:
            u_sizes: Sizes for A- (rows)
            v_sizes: Sizes for A+ (columns)  
            use_parallel: Whether to use parallel processing
            save_results: Whether to save results to files
            
        Returns:
            Dictionary containing all results
        """
        logger.info("Starting Tukey morphism analysis")
        
        # Step 1: Generate all relations
        logger.info("Step 1: Generating finite relations")
        total_count = self.count_graph_generation(u_sizes, v_sizes)
        logger.info(f"Will generate approximately {total_count:,} relations")
        
        if total_count > 1000000:
            logger.warning(f"Large number of relations ({total_count:,}). Consider using smaller sizes.")
        
        relations = self.generate_finite_relations(u_sizes, v_sizes)
        
        # Step 2: Find skeleton bimorphic forms
        logger.info("Step 2: Computing skeleton bimorphic forms")
        skeleton_relations = self.generate_skeleton_relations(relations)
        
        # Step 3: Compute characteristics
        logger.info("Step 3: Computing relation characteristics")
        characteristics = self.compute_characteristics(skeleton_relations)
        
        # Step 4: Compute morphism matrix
        logger.info("Step 4: Computing morphism matrix")
        morphism_matrix = self.compute_morphism_matrix(skeleton_relations, use_parallel)
        
        # Step 5: Save results
        if save_results:
            logger.info("Step 5: Saving results")
            self.save_results()
        
        # Compile results
        results = {
            'total_relations': len(relations),
            'skeleton_relations': len(skeleton_relations),
            'morphism_matrix': morphism_matrix,
            'characteristics': characteristics,
            'morphism_count': np.sum(morphism_matrix),
            'morphism_percentage': 100 * np.sum(morphism_matrix) / morphism_matrix.size
        }
        
        logger.info(f"Analysis complete!")
        logger.info(f"Total relations: {results['total_relations']:,}")
        logger.info(f"Skeleton relations: {results['skeleton_relations']:,}")
        logger.info(f"Morphisms found: {results['morphism_count']:,}/{morphism_matrix.size:,} "
                   f"({results['morphism_percentage']:.2f}%)")
        
        return results


def main():
    """Example usage of the TukeyMorphismAnalyzer."""
    # Create analyzer
    analyzer = TukeyMorphismAnalyzer(max_size=5, output_dir="output")
    
    # Analyze relations up to 4x4 (for demonstration)
    u_sizes = [1, 2, 3, 4]
    v_sizes = [1, 2, 3, 4]
    
    results = analyzer.analyze_relations(u_sizes, v_sizes, use_parallel=True)
    
    # Print summary
    print("\n=== Analysis Summary ===")
    print(f"Total relations generated: {results['total_relations']:,}")
    print(f"Unique skeleton forms: {results['skeleton_relations']:,}")
    print(f"Morphisms found: {results['morphism_count']:,}")
    print(f"Morphism percentage: {results['morphism_percentage']:.2f}%")
    
    # Show some characteristics
    if analyzer.characteristics_df is not None:
        print("\n=== Dominating Number Distribution ===")
        dom_dist = analyzer.characteristics_df['dominating_number'].value_counts().sort_index()
        for dom_num, count in dom_dist.items():
            print(f"d = {dom_num}: {count} relations")


if __name__ == "__main__":
    main()