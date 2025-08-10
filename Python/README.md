# Tukey Morphisms Between Finite Relations

A Python package for analyzing Tukey morphisms between finite binary relations. This is a modernized and optimized version of the R code from Rhett Barton's thesis research.

## Overview

This package provides tools for:
- Generating finite binary relations
- Computing skeleton bimorphic forms
- Determining Tukey morphism existence between relations
- Analyzing morphism patterns and characteristics
- Visualizing results

## Installation

### Requirements

```bash
pip install numpy pandas matplotlib seaborn networkx scipy
```

### Optional (for parallel processing)
```bash
pip install multiprocessing-logging
```

## Quick Start

```python
from tukey_morphisms import TukeyMorphismAnalyzer

# Create analyzer
analyzer = TukeyMorphismAnalyzer(max_size=4, output_dir="results")

# Analyze relations up to 3x3
u_sizes = [1, 2, 3]  # Sizes for A- (rows)
v_sizes = [1, 2, 3]  # Sizes for A+ (columns)

# Run complete analysis
results = analyzer.analyze_relations(u_sizes, v_sizes, use_parallel=True)

# View results
print(f"Found {results['skeleton_relations']} unique skeleton relations")
print(f"Morphism density: {results['morphism_percentage']:.2f}%")
```

## Project Structure

```
tukey-morphisms/
├── tukey_morphisms.py          # Main analysis class
├── utils.py                    # Visualization and analysis utilities
├── examples/                   # Example scripts
│   ├── basic_analysis.py       # Basic usage example
│   ├── large_scale_analysis.py # Large-scale analysis example
│   └── visualization_demo.py   # Visualization examples
├── tests/                      # Unit tests
│   ├── test_morphisms.py       # Test morphism detection
│   ├── test_relations.py       # Test relation generation
│   └── test_utils.py          # Test utilities
├── output/                     # Default output directory
│   ├── graphs/                # Generated relation graphs
│   └── reports/               # Analysis reports
└── README.md                  # This file
```

## Core Concepts

### Binary Relations
A finite binary relation is represented as a binary matrix where:
- Rows represent elements of A⁻ 
- Columns represent elements of A⁺
- Entry (i,j) = 1 if element i is related to element j

### Tukey Morphisms
A Tukey morphism from relation A to relation B consists of:
- φ⁻: A⁻ → B⁻ (function on the "minus" sets)
- φ⁺: B⁺ → A⁺ (function on the "plus" sets)

Such that: if a ∈ A⁻ is related to b ∈ A⁺, then φ⁻(a) ∈ B⁻ is related to φ⁺(b) ∈ B⁺.

### Dominating Numbers
The dominating number d(A) of a relation A is the minimum number of elements from A⁺ needed to "dominate" (relate to) every element in A⁻.

### Skeleton Bimorphic Form
The skeleton bimorphic form is a canonical reduced form of a relation obtained by:
1. Removing non-maximal points from A⁺
2. Removing non-minimal points from A⁻  
3. Removing duplicate rows and columns

## Key Features

### Efficient Algorithms
- **Caching**: Dominating number calculations are cached using `@lru_cache`
- **Parallel Processing**: Morphism matrix computation supports multiprocessing
- **Memory Optimization**: Large relation sets are processed in batches
- **Early Termination**: Quick morphism checks avoid expensive computations

### Comprehensive Analysis
- **Relation Generation**: Creates all possible finite relations up to specified sizes
- **Morphism Detection**: Determines morphism existence using theoretical results and explicit checking
- **Pattern Analysis**: Identifies bimorphic pairs, morphism chains, and special relations
- **Statistical Summaries**: Provides detailed statistics about morphisms and dominating numbers

### Visualization Tools
- **Relation Graphs**: Bipartite graph representations of relations
- **Morphism Matrix**: Heatmap visualization of morphism existence
- **Statistical Plots**: Distributions of dominating numbers, relation sizes, etc.
- **Pattern Visualization**: Morphism chains and bimorphic classes

## Theoretical Background

This implementation is based on:

> Barton, Rhett, "Tukey Morphisms Between Finite Binary Relations" (2021). Boise State University Theses and Dissertations. 1868.
> https://doi.org/10.18122/td.1868.boisestate

### Key Theoretical Results

1. **Dominating Number Preservation**: If A → B (A morphisms to B), then d(A) ≥ d(B) and d(A^dual) ≤ d(B^dual)

2. **Two-Ladder Theorem**: All relations with d(A) = d(A^dual) = 2 are bimorphic to the 2×2 identity matrix

3. **Ladder Relations**: Complete morphism characterization for ladder relations (where d(A) = |A⁺| = |A⁻|)

4. **Dual Closure**: A → B if and only if B^dual → A^dual

## Performance Notes

### Computational Complexity
- **Relation Generation**: O(2^(|A⁺|) choose |A⁻|) relations per size
- **Morphism Checking**: O(|A⁻|^|B⁻| × |B⁺|^|A⁺|) in worst case
- **Skeleton Reduction**: O(|A⁻|² × |A⁺|²) per relation

### Recommended Limits
- **5×5 relations**: ~325K total relations, manageable on most machines
- **6×6 relations**: ~109M total relations, requires HPC resources
- **Memory usage**: Approximately 1GB per 100K relations

### Optimization Strategies
1. **Use parallel processing** for morphism matrix computation
2. **Generate relations in batches** for large sizes
3. **Cache intermediate results** using built-in caching
4. **Use theoretical shortcuts** to avoid explicit morphism checking

## Examples

### Basic Usage

```python
# Create small example
analyzer = TukeyMorphismAnalyzer()

# Generate a few specific relations
relations = [
    np.array([[1, 0], [0, 1]]),  # 2-ladder
    np.array([[1, 1]]),          # Complete relation
    np.array([[1], [1]])         # Another complete relation
]

# Check for morphisms
morphism_exists = analyzer.morphism_exists(relations[0], relations[1])
print(f"2-ladder → complete: {morphism_exists}")
```

### Large-Scale Analysis

```python
# For larger analysis (be careful with memory!)
analyzer = TukeyMorphismAnalyzer(max_size=5, output_dir="large_analysis")

# Analyze up to 4×4 relations
results = analyzer.analyze_relations([1,2,3,4], [1,2,3,4], 
                                   use_parallel=True, 
                                   save_results=True)

# Generate comprehensive report
from utils import generate_summary_report
report = generate_summary_report(analyzer, "large_analysis/report.md")
```

### Visualization

```python
from utils import TukeyVisualizationUtils

# Plot morphism matrix
TukeyVisualizationUtils.plot_morphism_matrix(
    analyzer.morphism_matrix, 
    save_path="morphism_heatmap.png"
)

# Plot dominating number distribution  
TukeyVisualizationUtils.plot_dominating_number_distribution(
    analyzer.characteristics_df,
    save_path="dominating_numbers.png"
)
```

## Testing

Run the test suite:

```bash
python -m pytest tests/ -v
```

## Contributing

1. Fork the repository
2. Create a feature branch: `git checkout -b feature-name`
3. Make changes and add tests
4. Run tests: `python -m pytest`
5. Submit a pull request

## License

This project is licensed under the MIT License - see the LICENSE file for details.

## Citation

If you use this software in your research, please cite:

```bibtex
@software{tukey_morphisms_python,
  title={Tukey Morphisms Between Finite Relations - Python Implementation},
  author={[Your Name]},
  year={2025},
  url={https://github.com/yourusername/tukey-morphisms}
}
```

And the original research:

```bibtex
@phdthesis{barton2021tukey,
  title={Tukey Morphisms Between Finite Binary Relations},
  author={Barton, Rhett},
  year={2021},
  school={Boise State University},
  url={https://doi.org/10.18122/td.1868.boisestate}
}
```

## Troubleshooting

### Common Issues

**Memory Error during relation generation:**
```python
# Solution: Use smaller sizes or process in batches
analyzer = TukeyMorphismAnalyzer(max_size=4)  # Reduce from 5 or 6
results = analyzer.analyze_relations([1,2,3], [1,2,3])  # Smaller ranges
```

**Slow morphism matrix computation:**
```python
# Solution: Enable parallel processing
results = analyzer.analyze_relations(u_sizes, v_sizes, use_parallel=True)
```

**ImportError for optional dependencies:**
```bash
# Install missing packages
pip install matplotlib seaborn networkx
```

### Performance Tips

1. **Start small**: Test with 3×3 relations before scaling up
2. **Use caching**: The analyzer automatically caches dominating numbers
3. **Save intermediate results**: Enable `save_results=True` for long computations
4. **Monitor memory**: Large analyses can require 8GB+ RAM

### Debugging

Enable detailed logging:
```python
import logging
logging.basicConfig(level=logging.DEBUG)

analyzer = TukeyMorphismAnalyzer()
# Now you'll see detailed progress information
```

## API Reference

### TukeyMorphismAnalyzer

Main class for morphism analysis.

#### Methods

**`__init__(max_size=5, output_dir="output")`**
- `max_size`: Maximum dimension for relations
- `output_dir`: Directory for saving results

**`generate_finite_relations(u_sizes, v_sizes)`**
- Generate all relations with specified dimensions
- Returns: List of numpy arrays

**`skeleton_bimorphic_form(matrix)`**  
- Reduce relation to skeleton form
- Returns: Reduced numpy array

**`dominating_number(matrix)`**
- Calculate dominating number
- Returns: Integer or None

**`morphism_exists(A, B)`**
- Check if morphism A → B exists  
- Returns: Boolean

**`analyze_relations(u_sizes, v_sizes, use_parallel=False, save_results=True)`**
- Complete analysis pipeline
- Returns: Dictionary with results

**`save_results(prefix="tukey_morphisms")`**
- Save all computed results to files

**`load_results(prefix="tukey_morphisms")`**  
- Load previously computed results

### TukeyVisualizationUtils

Static methods for creating plots.

**`plot_morphism_matrix(morphism_matrix, save_path=None, title="Tukey Morphism Matrix")`**
- Create heatmap of morphism matrix

**`plot_dominating_number_distribution(characteristics_df, save_path=None)`**
- Plot distribution of dominating numbers

**`plot_relation_sizes(characteristics_df, save_path=None)`**
- Plot distribution of relation dimensions

**`plot_morphism_statistics(morphism_matrix, characteristics_df, save_path=None)`**
- Create comprehensive morphism statistics plots

### TukeyAnalysisUtils

Static methods for analyzing results.

**`find_bimorphic_relations(morphism_matrix)`**
- Find pairs of bimorphic relations
- Returns: List of tuples

**`find_morphism_chains(morphism_matrix, max_length=5)`**
- Find chains of morphisms
- Returns: List of lists

**`compute_morphism_closure(morphism_matrix)`**
- Compute transitive closure
- Returns: Boolean matrix

**`analyze_morphism_patterns(morphism_matrix, characteristics_df)`**
- Comprehensive pattern analysis
- Returns: Dictionary with statistics