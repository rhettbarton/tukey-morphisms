#!/usr/bin/env python3
"""
Large-scale analysis example for Tukey morphisms.

WARNING: This script can generate millions of relations and consume 
significant memory and computation time. Use with caution!

Recommended system requirements:
- 16GB+ RAM for 5x5 analysis
- 64GB+ RAM for 6x6 analysis  
- Multiple CPU cores for parallel processing
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
import sys
import os
import time
import psutil
import warnings
from typing import List, Dict, Any

# Add parent directory to path to import modules
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tukey_morphisms import TukeyMorphismAnalyzer
from utils import TukeyVisualizationUtils, TukeyAnalysisUtils, generate_summary_report

def check_system_resources():
    """Check if system has sufficient resources for large-scale analysis."""
    # Get system info
    memory_gb = psutil.virtual_memory().total / (1024**3)
    cpu_count = psutil.cpu_count()
    
    print(f"System Resources:")
    print(f"  Total Memory: {memory_gb:.1f} GB")
    print(f"  CPU Cores: {cpu_count}")
    
    # Recommendations
    if memory_gb < 8:
        warnings.warn("Less than 8GB RAM detected. Consider using smaller relation sizes.")
    
    if memory_gb >= 16:
        print("  ✓ Sufficient memory for 5x5 analysis")
    if memory_gb >= 64:
        print("  ✓ Sufficient memory for 6x6 analysis")
    
    return memory_gb, cpu_count

def estimate_computational_cost(u_sizes: List[int], v_sizes: List[int]) -> Dict[str, Any]:
    """Estimate computational requirements for given sizes."""
    analyzer = TukeyMorphismAnalyzer()
    
    # Estimate relation count
    total_relations = analyzer.count_graph_generation(u_sizes, v_sizes)
    
    # Rough estimates (based on empirical observations)
    # These are very approximate and depend heavily on system specs
    estimated_skeleton_relations = min(1000, total_relations // 100)  # Rough estimate
    morphism_pairs = estimated_skeleton_relations ** 2
    
    # Memory estimates (very rough)
    relation_memory_mb = total_relations * 0.001  # ~1KB per relation average
    morphism_matrix_mb = (estimated_skeleton_relations ** 2) * 0.001  # Boolean matrix
    total_memory_mb = relation_memory_mb + morphism_matrix_mb + 1000  # +1GB overhead
    
    # Time estimates (very rough, based on single-threaded performance)
    generation_minutes = total_relations / 50000  # ~50K relations per minute
    morphism_minutes = morphism_pairs / 10000     # ~10K pairs per minute
    total_minutes = generation_minutes + morphism_minutes
    
    return {
        'total_relations': total_relations,
        'estimated_skeleton_relations': estimated_skeleton_relations,
        'morphism_pairs': morphism_pairs,
        'estimated_memory_mb': total_memory_mb,
        'estimated_time_minutes': total_minutes,
        'estimated_time_hours': total_minutes / 60
    }

def interactive_size_selection():
    """Interactive selection of relation sizes with cost estimation."""
    print("\n=== Relation Size Selection ===")
    print("Select the maximum sizes for your analysis.")
    print("Recommended ranges:")
    print("  - Quick test: 1-3")
    print("  - Small analysis: 1-4")  
    print("  - Medium analysis: 1-5 (requires 16GB+ RAM)")
    print("  - Large analysis: 1-6 (requires 64GB+ RAM, HPC recommended)")
    
    while True:
        try:
            max_size = int(input(f"\nEnter maximum size (1-6): "))
            if 1 <= max_size <= 6:
                break
            else:
                print("Please enter a number between 1 and 6")
        except ValueError:
            print("Please enter a valid number")
    
    # Create size ranges
    u_sizes = list(range(1, max_size + 1))
    v_sizes = list(range(1, max_size + 1))
    
    print(f"\nSelected sizes: {u_sizes} × {v_sizes}")
    
    # Show cost estimation
    print("\nEstimating computational requirements...")
    cost_estimate = estimate_computational_cost(u_sizes, v_sizes)
    
    print(f"\nEstimated Requirements:")
    print(f"  Relations to generate: {cost_estimate['total_relations']:,}")
    print(f"  Skeleton relations: ~{cost_estimate['estimated_skeleton_relations']:,}")
    print(f"  Morphism pairs to check: ~{cost_estimate['morphism_pairs']:,}")
    print(f"  Memory needed: ~{cost_estimate['estimated_memory_mb']:.0f} MB")
    print(f"  Estimated time: ~{cost_estimate['estimated_time_hours']:.1f} hours")
    
    # Warnings for large analyses
    if cost_estimate['total_relations'] > 100000:
        print(f"\n⚠️  WARNING: This is a large analysis!")
        print(f"   Consider using parallel processing and saving intermediate results.")
        
    if cost_estimate['estimated_memory_mb'] > 8000:  # 8GB
        print(f"⚠️  WARNING: High memory usage expected!")
        print(f"   Ensure sufficient RAM is available.")
    
    # Confirmation
    if cost_estimate['total_relations'] > 50000:
        confirm = input(f"\nProceed with this analysis? (y/N): ").lower().strip()
        if confirm != 'y':
            print("Analysis cancelled.")
            return None, None
    
    return u_sizes, v_sizes

def run_large_scale_analysis(u_sizes: List[int], v_sizes: List[int], 
                           use_parallel: bool = True, 
                           save_intermediate: bool = True):
    """Run the large-scale analysis with progress monitoring."""
    
    # Setup output directory
    max_size = max(max(u_sizes), max(v_sizes))
    output_dir = Path(f"output/large_scale_{max_size}x{max_size}")
    
    print(f"\n=== Starting Large-Scale Analysis ===")
    print(f"Output directory: {output_dir}")
    
    # Initialize analyzer
    analyzer = TukeyMorphismAnalyzer(max_size=max_size, output_dir=str(output_dir))
    
    # Monitor memory usage
    process = psutil.Process()
    initial_memory = process.memory_info().rss / 1024**2  # MB
    
    start_time = time.time()
    
    try:
        # Run analysis with progress monitoring
        results = analyzer.analyze_relations(
            u_sizes, v_sizes, 
            use_parallel=use_parallel, 
            save_results=save_intermediate
        )
        
        end_time = time.time()
        final_memory = process.memory_info().rss / 1024**2  # MB
        
        # Report results
        elapsed_hours = (end_time - start_time) / 3600
        memory_used = final_memory - initial_memory
        
        print(f"\n=== Analysis Complete ===")
        print(f"Total time: {elapsed_hours:.2f} hours")
        print(f"Memory used: {memory_used:.0f} MB")
        print(f"Peak memory: {final_memory:.0f} MB")
        print(f"Relations generated: {results['total_relations']:,}")
        print(f"Skeleton relations: {results['skeleton_relations']:,}")
        print(f"Morphisms found: {results['morphism_count']:,}")
        print(f"Morphism density: {results['morphism_percentage']:.3f}%")
        
        return analyzer, results
        
    except MemoryError:
        print(f"\n❌ Memory Error: Insufficient memory for this analysis size.")
        print(f"Consider:")
        print(f"  - Using smaller relation sizes")
        print(f"  - Running on a machine with more RAM") 
        print(f"  - Processing relations in smaller batches")
        return None, None
        
    except KeyboardInterrupt:
        print(f"\n🛑 Analysis interrupted by user")
        elapsed_time = time.time() - start_time
        print(f"Partial analysis time: {elapsed_time/3600:.2f} hours")
        
        # Try to save partial results
        if save_intermediate:
            print("Attempting to save partial results...")
            try:
                analyzer.save_results(prefix="partial_results")
                print("Partial results saved.")
            except:
                print("Could not save partial results.")
        
        return analyzer, None

def advanced_analysis(analyzer: TukeyMorphismAnalyzer):
    """Perform advanced analysis on the results."""
    print(f"\n=== Advanced Analysis ===")
    
    if analyzer.morphism_matrix is None or analyzer.characteristics_df is None:
        print("No results available for advanced analysis.")
        return
    
    # 1. Find bimorphic relations
    print("Finding bimorphic relations...")
    bimorphic_pairs = TukeyAnalysisUtils.find_bimorphic_relations(analyzer.morphism_matrix)
    print(f"Found {len(bimorphic_pairs)} bimorphic pairs")
    
    # 2. Find morphism chains
    print("Finding morphism chains...")
    chains = TukeyAnalysisUtils.find_morphism_chains(analyzer.morphism_matrix, max_length=4)
    long_chains = [chain for chain in chains if len(chain) >= 3]
    print(f"Found {len(long_chains)} chains of length ≥ 3")
    
    # 3. Analyze patterns
    print("Analyzing morphism patterns...")
    patterns = TukeyAnalysisUtils.analyze_morphism_patterns(
        analyzer.morphism_matrix, analyzer.characteristics_df
    )
    
    # 4. Special relation analysis
    print(f"\nSpecial Relations:")
    print(f"  Universal sources: {len(patterns['universal_sources'])}")
    print(f"  Universal targets: {len(patterns['universal_targets'])}")
    print(f"  Isolated relations: {len(patterns['isolated_relations'])}")
    
    # 5. Dominating number analysis
    dom_dist = analyzer.characteristics_df['dominating_number'].value_counts().sort_index()
    print(f"\nDominating Number Distribution:")
    for dom_num, count in dom_dist.items():
        percentage = count / len(analyzer.characteristics_df) * 100
        print(f"  d = {dom_num}: {count:,} relations ({percentage:.1f}%)")
    
    # 6. Find interesting examples
    print(f"\nInteresting Examples:")
    
    # Self-dual relations
    self_dual_relations = []
    for i, relation in enumerate(analyzer.skeleton_relations):
        dual = analyzer.dual_relation(relation)
        if analyzer.morphism_exists(relation, dual) and analyzer.morphism_exists(dual, relation):
            self_dual_relations.append(i)
    
    print(f"  Self-dual relations: {len(self_dual_relations)}")
    
    # Relations with high dominating numbers
    max_dom = analyzer.characteristics_df['dominating_number'].max()
    high_dom_relations = analyzer.characteristics_df[
        analyzer.characteristics_df['dominating_number'] == max_dom
    ]
    print(f"  Relations with max dominating number ({max_dom}): {len(high_dom_relations)}")
    
    return patterns

def create_comprehensive_visualizations(analyzer: TukeyMorphismAnalyzer):
    """Create comprehensive visualizations for large-scale results."""
    print(f"\n=== Creating Visualizations ===")
    
    if analyzer.morphism_matrix is None or analyzer.characteristics_df is None:
        print("No results available for visualization.")
        return
    
    plots_dir = Path(analyzer.output_dir) / "plots"
    plots_dir.mkdir(exist_ok=True)
    
    print("Creating plots...")
    
    # 1. Morphism matrix heatmap (sampled if too large)
    n = analyzer.morphism_matrix.shape[0]
    if n > 500:  # Sample large matrices for visualization
        print(f"Large matrix ({n}×{n}), sampling for visualization...")
        sample_size = min(500, n)
        indices = np.random.choice(n, sample_size, replace=False)
        sampled_matrix = analyzer.morphism_matrix[np.ix_(indices, indices)]
        title = f"Morphism Matrix (Sample of {sample_size}/{n})"
    else:
        sampled_matrix = analyzer.morphism_matrix
        title = "Morphism Matrix"
    
    TukeyVisualizationUtils.plot_morphism_matrix(
        sampled_matrix,
        save_path=str(plots_dir / "morphism_matrix.png"),
        title=title
    )
    plt.close()
    
    # 2. Dominating number distributions
    TukeyVisualizationUtils.plot_dominating_number_distribution(
        analyzer.characteristics_df,
        save_path=str(plots_dir / "dominating_numbers.png")
    )
    plt.close()
    
    # 3. Relation sizes
    TukeyVisualizationUtils.plot_relation_sizes(
        analyzer.characteristics_df,
        save_path=str(plots_dir / "relation_sizes.png")  
    )
    plt.close()
    
    # 4. Morphism statistics
    TukeyVisualizationUtils.plot_morphism_statistics(
        analyzer.morphism_matrix,
        analyzer.characteristics_df,
        save_path=str(plots_dir / "morphism_statistics.png")
    )
    plt.close()
    
    # 5. Additional large-scale specific plots
    
    # Morphism density by relation size
    plt.figure(figsize=(12, 8))
    size_groups = analyzer.characteristics_df.groupby(['rows', 'cols'])
    morphism_densities = []
    size_labels = []
    
    for (rows, cols), group in size_groups:
        indices = group.index.values
        submatrix = analyzer.morphism_matrix[np.ix_(indices, indices)]
        density = np.mean(submatrix)
        morphism_densities.append(density)
        size_labels.append(f"{rows}×{cols}")
    
    plt.bar(range(len(morphism_densities)), morphism_densities)
    plt.xlabel('Relation Size')
    plt.ylabel('Morphism Density')
    plt.title('Morphism Density by Relation Size')
    plt.xticks(range(len(size_labels)), size_labels, rotation=45)
    plt.tight_layout()
    plt.savefig(plots_dir / "morphism_density_by_size.png", dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"Visualizations saved to: {plots_dir}")

def main():
    """Main function for large-scale analysis."""
    print("Tukey Morphisms - Large Scale Analysis")
    print("=" * 50)
    
    # Check system resources
    memory_gb, cpu_count = check_system_resources()
    
    # Interactive size selection
    u_sizes, v_sizes = interactive_size_selection()
    
    if u_sizes is None:
        return
    
    # Run analysis
    analyzer, results = run_large_scale_analysis(
        u_sizes, v_sizes, 
        use_parallel=(cpu_count > 1),
        save_intermediate=True
    )
    
    if analyzer is None or results is None:
        print("Analysis failed or was cancelled.")
        return
    
    # Advanced analysis
    patterns = advanced_analysis(analyzer)
    
    # Create visualizations
    create_comprehensive_visualizations(analyzer)
    
    # Generate comprehensive report
    print(f"\n=== Generating Report ===")
    report_path = Path(analyzer.output_dir) / "comprehensive_report.md"
    report_text = generate_summary_report(analyzer, str(report_path))
    
    # Add performance metrics to report
    with open(report_path, 'a') as f:
        f.write(f"\n\n## Performance Metrics\n\n")
        f.write(f"- **System Memory**: {memory_gb:.1f} GB\n")
        f.write(f"- **CPU Cores**: {cpu_count}\n")
        if results:
            f.write(f"- **Relations Generated**: {results['total_relations']:,}\n")
            f.write(f"- **Skeleton Relations**: {results['skeleton_relations']:,}\n")
    
    print(f"Comprehensive analysis complete!")
    print(f"Results saved to: {analyzer.output_dir}")
    print(f"Report: {report_path}")
    print(f"Plots: {analyzer.output_dir}/plots/")
    
    # Final summary
    if results:
        print(f"\n=== Final Summary ===")
        print(f"Generated {results['total_relations']:,} total relations")
        print(f"Found {results['skeleton_relations']:,} unique skeleton forms")
        print(f"Discovered {results['morphism_count']:,} morphisms")
        print(f"Morphism density: {results['morphism_percentage']:.3f}%")

if __name__ == "__main__":
    main()