#!/usr/bin/env python3
"""
Demonstration of visualization capabilities.
"""

import numpy as np
from tukey_morphisms import TukeyMorphismAnalyzer
from utils import TukeyVisualizationUtils

def main():
    # Create sample data
    analyzer = TukeyMorphismAnalyzer()
    
    # Generate small set of relations
    relations = analyzer.generate_finite_relations([1, 2, 3], [1, 2, 3])
    skeleton_relations = analyzer.generate_skeleton_relations(relations)
    morphism_matrix = analyzer.compute_morphism_matrix(skeleton_relations)
    characteristics = analyzer.compute_characteristics(skeleton_relations)
    
    # Create all visualizations
    TukeyVisualizationUtils.plot_morphism_matrix(morphism_matrix)
    TukeyVisualizationUtils.plot_dominating_number_distribution(characteristics)
    TukeyVisualizationUtils.plot_relation_sizes(characteristics)
    TukeyVisualizationUtils.plot_morphism_statistics(morphism_matrix, characteristics)

if __name__ == "__main__":
    main()