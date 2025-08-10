"""
Utility functions for Tukey morphism analysis.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from typing import List, Tuple, Optional, Dict, Any
import networkx as nx
from pathlib import Path


class TukeyVisualizationUtils:
    """Utilities for visualizing Tukey morphism results."""
    
    @staticmethod
    def plot_morphism_matrix(morphism_matrix: np.ndarray, 
                           save_path: Optional[str] = None,
                           title: str = "Tukey Morphism Matrix") -> None:
        """
        Plot the morphism matrix as a heatmap.
        
        Args:
            morphism_matrix: Boolean matrix of morphisms
            save_path: Path to save the plot
            title: Title for the plot
        """
        plt.figure(figsize=(12, 10))
        
        # Create heatmap
        sns.heatmap(morphism_matrix.astype(int), 
                   cmap='RdYlBu_r', 
                   cbar_kws={'label': 'Morphism Exists'},
                   square=True,
                   xticklabels=False,
                   yticklabels=False)
        
        plt.title(title)
        plt.xlabel('Target Relation')
        plt.ylabel('Source Relation')
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    @staticmethod
    def plot_dominating_number_distribution(characteristics_df: pd.DataFrame,
                                          save_path: Optional[str] = None) -> None:
        """
        Plot the distribution of dominating numbers.
        
        Args:
            characteristics_df: DataFrame with relation characteristics
            save_path: Path to save the plot
        """
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))
        
        # Regular dominating numbers
        dom_counts = characteristics_df['dominating_number'].value_counts().sort_index()
        ax1.bar(dom_counts.index, dom_counts.values, alpha=0.7, color='skyblue')
        ax1.set_xlabel('Dominating Number')
        ax1.set_ylabel('Count')
        ax1.set_title('Distribution of Dominating Numbers')
        ax1.grid(True, alpha=0.3)
        
        # Dual dominating numbers
        dual_dom_counts = characteristics_df['dual_dominating_number'].value_counts().sort_index()
        ax2.bar(dual_dom_counts.index, dual_dom_counts.values, alpha=0.7, color='lightcoral')
        ax2.set_xlabel('Dual Dominating Number')
        ax2.set_ylabel('Count')
        ax2.set_title('Distribution of Dual Dominating Numbers')
        ax2.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    @staticmethod
    def plot_relation_sizes(characteristics_df: pd.DataFrame,
                          save_path: Optional[str] = None) -> None:
        """
        Plot the distribution of relation sizes.
        
        Args:
            characteristics_df: DataFrame with relation characteristics
            save_path: Path to save the plot
        """
        plt.figure(figsize=(10, 8))
        
        # Create scatter plot of rows vs cols
        sizes = characteristics_df.groupby(['rows', 'cols']).size().reset_index(name='count')
        
        scatter = plt.scatter(sizes['cols'], sizes['rows'], 
                            s=sizes['count'] * 50, 
                            alpha=0.6, 
                            c=sizes['count'], 
                            cmap='viridis')
        
        plt.colorbar(scatter, label='Number of Relations')
        plt.xlabel('Number of Columns (|A+|)')
        plt.ylabel('Number of Rows (|A-|)')
        plt.title('Distribution of Relation Sizes')
        plt.grid(True, alpha=0.3)
        
        # Add text annotations for counts
        for _, row in sizes.iterrows():
            plt.annotate(f"{int(row['count'])}", 
                        (row['cols'], row['rows']), 
                        ха='center', va='center', 
                        fontsize=8, fontweight='bold')
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()
    
    @staticmethod
    def plot_morphism_statistics(morphism_matrix: np.ndarray,
                               characteristics_df: pd.DataFrame,
                               save_path: Optional[str] = None) -> None:
        """
        Plot various morphism statistics.
        
        Args:
            morphism_matrix: Boolean matrix of morphisms
            characteristics_df: DataFrame with relation characteristics
            save_path: Path to save the plot
        """
        fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(15, 12))
        
        # 1. Morphism count per relation (outgoing)
        outgoing_counts = np.sum(morphism_matrix, axis=1)
        ax1.hist(outgoing_counts, bins=20, alpha=0.7, color='skyblue', edgecolor='black')
        ax1.set_xlabel('Number of Outgoing Morphisms')
        ax1.set_ylabel('Number of Relations')
        ax1.set_title('Distribution of Outgoing Morphisms')
        ax1.grid(True, alpha=0.3)
        
        # 2. Morphism count per relation (incoming)
        incoming_counts = np.sum(morphism_matrix, axis=0)
        ax2.hist(incoming_counts, bins=20, alpha=0.7, color='lightcoral', edgecolor='black')
        ax2.set_xlabel('Number of Incoming Morphisms')
        ax2.set_ylabel('Number of Relations')
        ax2.set_title('Distribution of Incoming Morphisms')
        ax2.grid(True, alpha=0.3)
        
        # 3. Morphisms vs Dominating Number
        dom_nums = characteristics_df['dominating_number'].values
        valid_idx = ~pd.isna(dom_nums)
        if np.any(valid_idx):
            ax3.scatter(dom_nums[valid_idx], outgoing_counts[valid_idx], 
                       alpha=0.6, color='green')
            ax3.set_xlabel('Dominating Number')
            ax3.set_ylabel('Outgoing Morphisms')
            ax3.set_title('Outgoing Morphisms vs Dominating Number')
            ax3.grid(True, alpha=0.3)
        
        # 4. Relation density vs morphisms
        densities = characteristics_df['density'].values
        ax4.scatter(densities, outgoing_counts, alpha=0.6, color='purple')
        ax4.set_xlabel('Relation Density')
        ax4.set_ylabel('Outgoing Morphisms')
        ax4.set_title('Outgoing Morphisms vs Relation Density')
        ax4.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.show()


class TukeyAnalysisUtils:
    """Utilities for analyzing Tukey morphism results."""
    
    @staticmethod
    def find_bimorphic_relations(morphism_matrix: np.ndarray) -> List[Tuple[int, int]]:
        """
        Find pairs of relations that are bimorphic to each other.
        
        Args:
            morphism_matrix: Boolean matrix of morphisms
            
        Returns:
            List of tuples representing bimorphic pairs
        """
        bimorphic_pairs = []
        n = morphism_matrix.shape[0]
        
        for i in range(n):
            for j in range(i + 1, n):
                if morphism_matrix[i, j] and morphism_matrix[j, i]:
                    bimorphic_pairs.append((i, j))
        
        return bimorphic_pairs
    
    @staticmethod
    def find_morphism_chains(morphism_matrix: np.ndarray, max_length: int = 5) -> List[List[int]]:
        """
        Find chains of morphisms (transitive sequences).
        
        Args:
            morphism_matrix: Boolean matrix of morphisms
            max_length: Maximum chain length to search
            
        Returns:
            List of chains (each chain is a list of relation indices)
        """
        n = morphism_matrix.shape[0]
        chains = []
        
        def extend_chain(current_chain: List[int], used: set) -> None:
            if len(current_chain) >= max_length:
                return
            
            last_relation = current_chain[-1]
            
            # Find all relations that the last relation morphisms to
            for next_relation in range(n):
                if (morphism_matrix[last_relation, next_relation] and 
                    next_relation not in used and 
                    next_relation != last_relation):
                    
                    new_chain = current_chain + [next_relation]
                    chains.append(new_chain.copy())
                    
                    new_used = used.copy()
                    new_used.add(next_relation)
                    extend_chain(new_chain, new_used)
        
        # Start chains from each relation
        for start_relation in range(n):
            extend_chain([start_relation], {start_relation})
        
        # Filter out chains of length 1 and duplicates
        chains = [chain for chain in chains if len(chain) > 1]
        chains = list(set(tuple(chain) for chain in chains))
        
        return [list(chain) for chain in chains]
    
    @staticmethod
    def compute_morphism_closure(morphism_matrix: np.ndarray) -> np.ndarray:
        """
        Compute the transitive closure of the morphism relation.
        
        Args:
            morphism_matrix: Boolean matrix of morphisms
            
        Returns:
            Transitive closure matrix
        """
        n = morphism_matrix.shape[0]
        closure = morphism_matrix.copy()
        
        # Floyd-Warshall algorithm for transitive closure
        for k in range(n):
            for i in range(n):
                for j in range(n):
                    closure[i, j] = closure[i, j] or (closure[i, k] and closure[k, j])
        
        return closure
    
    @staticmethod
    def analyze_morphism_patterns(morphism_matrix: np.ndarray, 
                                characteristics_df: pd.DataFrame) -> Dict[str, Any]:
        """
        Analyze patterns in the morphism matrix.
        
        Args:
            morphism_matrix: Boolean matrix of morphisms
            characteristics_df: DataFrame with relation characteristics
            
        Returns:
            Dictionary with pattern analysis results
        """
        n = morphism_matrix.shape[0]
        
        # Basic statistics
        total_possible = n * n
        total_morphisms = np.sum(morphism_matrix)
        morphism_density = total_morphisms / total_possible
        
        # Reflexive morphisms (relation morphisms to itself)
        reflexive_count = np.sum(np.diag(morphism_matrix))
        
        # Symmetric pairs
        symmetric_pairs = []
        for i in range(n):
            for j in range(i + 1, n):
                if morphism_matrix[i, j] and morphism_matrix[j, i]:
                    symmetric_pairs.append((i, j))
        
        # Relations that morph to everything
        universal_sources = []
        for i in range(n):
            if np.all(morphism_matrix[i, :]):
                universal_sources.append(i)
        
        # Relations that everything morphs to
        universal_targets = []
        for j in range(n):
            if np.all(morphism_matrix[:, j]):
                universal_targets.append(j)
        
        # Isolated relations (no incoming or outgoing morphisms except possibly self)
        isolated = []
        for i in range(n):
            outgoing = np.sum(morphism_matrix[i, :]) - morphism_matrix[i, i]
            incoming = np.sum(morphism_matrix[:, i]) - morphism_matrix[i, i]
            if outgoing == 0 and incoming == 0:
                isolated.append(i)
        
        # Dominating number analysis
        dom_numbers = characteristics_df['dominating_number'].dropna()
        if not dom_numbers.empty:
            avg_dom_number = dom_numbers.mean()
            dom_number_std = dom_numbers.std()
        else:
            avg_dom_number = None
            dom_number_std = None
        
        return {
            'total_relations': n,
            'total_morphisms': int(total_morphisms),
            'morphism_density': float(morphism_density),
            'reflexive_morphisms': int(reflexive_count),
            'bimorphic_pairs': len(symmetric_pairs),
            'universal_sources': universal_sources,
            'universal_targets': universal_targets,
            'isolated_relations': isolated,
            'average_dominating_number': avg_dom_number,
            'dominating_number_std': dom_number_std,
            'morphism_matrix_rank': np.linalg.matrix_rank(morphism_matrix.astype(float))
        }


def generate_summary_report(analyzer, output_path: Optional[str] = None) -> str:
    """
    Generate a comprehensive summary report of the analysis.
    
    Args:
        analyzer: TukeyMorphismAnalyzer instance
        output_path: Path to save the report
        
    Returns:
        Report text
    """
    if analyzer.morphism_matrix is None or analyzer.characteristics_df is None:
        return "No analysis results available. Please run the analysis first."
    
    # Compute patterns
    patterns = TukeyAnalysisUtils.analyze_morphism_patterns(
        analyzer.morphism_matrix, analyzer.characteristics_df
    )
    
    # Generate report
    report_lines = [
        "# Tukey Morphism Analysis Report",
        "",
        f"**Analysis Date:** {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}",
        "",
        "## Overview",
        "",
        f"- **Total Relations:** {patterns['total_relations']:,}",
        f"- **Total Morphisms:** {patterns['total_morphisms']:,}",
        f"- **Morphism Density:** {patterns['morphism_density']:.4f} ({patterns['morphism_density']*100:.2f}%)",
        "",
        "## Morphism Statistics",
        "",
        f"- **Reflexive Morphisms:** {patterns['reflexive_morphisms']} ({patterns['reflexive_morphisms']/patterns['total_relations']*100:.1f}%)",
        f"- **Bimorphic Pairs:** {patterns['bimorphic_pairs']}",
        f"- **Universal Sources:** {len(patterns['universal_sources'])} relations",
        f"- **Universal Targets:** {len(patterns['universal_targets'])} relations",
        f"- **Isolated Relations:** {len(patterns['isolated_relations'])} relations",
        "",
        "## Dominating Numbers",
        "",
    ]
    
    # Dominating number distribution
    if 'dominating_number' in analyzer.characteristics_df.columns:
        dom_dist = analyzer.characteristics_df['dominating_number'].value_counts().sort_index()
        for dom_num, count in dom_dist.items():
            percentage = count / len(analyzer.characteristics_df) * 100
            report_lines.append(f"- **d = {dom_num}:** {count} relations ({percentage:.1f}%)")
        
        if patterns['average_dominating_number'] is not None:
            report_lines.extend([
                "",
                f"- **Average Dominating Number:** {patterns['average_dominating_number']:.2f}",
                f"- **Standard Deviation:** {patterns['dominating_number_std']:.2f}",
            ])
    
    # Size distribution
    report_lines.extend([
        "",
        "## Relation Sizes",
        ""
    ])
    
    size_dist = analyzer.characteristics_df.groupby(['rows', 'cols']).size().sort_values(ascending=False)
    for (rows, cols), count in size_dist.head(10).items():
        percentage = count / len(analyzer.characteristics_df) * 100
        report_lines.append(f"- **{rows}×{cols}:** {count} relations ({percentage:.1f}%)")
    
    # Special relations
    if patterns['universal_sources']:
        report_lines.extend([
            "",
            "## Special Relations",
            "",
            f"**Universal Sources (morph to all relations):** {patterns['universal_sources']}",
        ])
    
    if patterns['universal_targets']:
        report_lines.append(f"**Universal Targets (all relations morph to these):** {patterns['universal_targets']}")
    
    report_text = "\n".join(report_lines)
    
    if output_path:
        with open(output_path, 'w') as f:
            f.write(report_text)
    
    return report_text