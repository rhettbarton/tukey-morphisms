#!/usr/bin/env python3
"""
Unit tests for Tukey morphism analysis.

Tests the core functionality of the TukeyMorphismAnalyzer class.
"""

import unittest
import numpy as np
import tempfile
import shutil
from pathlib import Path
import sys
import os

# Add parent directory to path to import modules
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tukey_morphisms import TukeyMorphismAnalyzer
from utils import TukeyAnalysisUtils

class TestTukeyMorphismAnalyzer(unittest.TestCase):
    """Test cases for TukeyMorphismAnalyzer."""
    
    def setUp(self):
        """Set up test fixtures."""
        self.temp_dir = tempfile.mkdtemp()
        self.analyzer = TukeyMorphismAnalyzer(max_size=4, output_dir=self.temp_dir)
        
        # Common test relations
        self.relations = {
            'empty_1x1': np.array([[0]]),
            'single_point': np.array([[1]]),
            'two_ladder': np.array([[1, 0], [0, 1]]),
            'complete_2x2': np.array([[1, 1], [1, 1]]),
            'complement_ladder': np.array([[0, 1], [1, 0]]),
            'empty_2x2': np.array([[0, 0], [0, 0]]),
            'single_edge': np.array([[1, 0], [0, 0]]),
            'three_ladder': np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
            'complete_1x3': np.array([[1, 1, 1]])
        }
    
    def tearDown(self):
        """Clean up test fixtures."""
        shutil.rmtree(self.temp_dir)
    
    def test_dual_relation(self):
        """Test dual relation computation."""
        # Test 2x2 ladder
        ladder = self.relations['two_ladder']
        dual_ladder = self.analyzer.dual_relation(ladder)
        expected_dual = np.array([[0, 1], [1, 0]])
        np.testing.assert_array_equal(dual_ladder, expected_dual)
        
        # Test complete relation
        complete = self.relations['complete_2x2']
        dual_complete = self.analyzer.dual_relation(complete)
        expected_dual_complete = np.array([[0, 0], [0, 0]])
        np.testing.assert_array_equal(dual_complete, expected_dual_complete)
        
        # Test single point
        single = self.relations['single_point']
        dual_single = self.analyzer.dual_relation(single)
        expected_dual_single = np.array([[0]])
        np.testing.assert_array_equal(dual_single, expected_dual_single)
    
    def test_dominating_number(self):
        """Test dominating number calculation."""
        # Test cases with known dominating numbers
        test_cases = [
            ('single_point', 1),
            ('two_ladder', 2),
            ('complete_2x2', 1),
            ('complete_1x3', 1),
            ('three_ladder', 3),
            ('empty_2x2', None),  # No dominating family
            ('empty_1x1', None)   # No dominating family
        ]
        
        for relation_name, expected_dom_num in test_cases:
            with self.subTest(relation=relation_name):
                relation = self.relations[relation_name]
                dom_num = self.analyzer.dominating_number(relation)
                self.assertEqual(dom_num, expected_dom_num, 
                               f"Dominating number for {relation_name} should be {expected_dom_num}, got {dom_num}")
    
    def test_remove_twins(self):
        """Test removal of duplicate rows and columns."""
        # Create matrix with duplicate rows and columns
        matrix_with_twins = np.array([
            [1, 0, 1, 0],
            [1, 0, 1, 0],  # Duplicate of row 1
            [0, 1, 0, 1],
            [1, 0, 1, 0]   # Another duplicate of row 1
        ])
        
        result = self.analyzer.remove_twins(matrix_with_twins)
        
        # Should have only 2 unique rows and columns
        self.assertEqual(result.shape[0], 2)
        self.assertTrue(result.shape[1] <= 4)  # May have fewer columns if duplicates exist
        
        # Check that no duplicate rows remain
        for i in range(result.shape[0]):
            for j in range(i + 1, result.shape[0]):
                self.assertFalse(np.array_equal(result[i, :], result[j, :]))
    
    def test_maximal_minimal_points(self):
        """Test identification of maximal and minimal points."""
        # Test matrix where column 0 dominates column 1
        test_matrix = np.array([
            [1, 0],
            [1, 1],
            [1, 0]
        ])
        
        # Column 0 should be maximal, column 1 should not
        maximal_cols = self.analyzer.maximal_points_from_matrix(test_matrix, "cols")
        expected_maximal = np.array([True, False])
        np.testing.assert_array_equal(maximal_cols, expected_maximal)
        
        # For rows, check minimal points
        # Row 1 dominates rows 0 and 2
        minimal_rows = self.analyzer.minimal_points_from_matrix(test_matrix, "rows")
        expected_minimal = np.array([True, False, True])
        np.testing.assert_array_equal(minimal_rows, expected_minimal)
    
    def test_skeleton_bimorphic_form(self):
        """Test skeleton bimorphic form reduction."""
        # Test with a matrix that has non-maximal/non-minimal points
        redundant_matrix = np.array([
            [1, 0, 1],
            [1, 1, 1],  # This row dominates row 0
            [0, 0, 1]
        ])
        
        skeleton = self.analyzer.skeleton_bimorphic_form(redundant_matrix)
        
        # Should be reduced in size
        self.assertTrue(skeleton.shape[0] <= redundant_matrix.shape[0])
        self.assertTrue(skeleton.shape[1] <= redundant_matrix.shape[1])
        
        # Test with identity matrix (should remain unchanged)
        identity = np.eye(3, dtype=int)
        skeleton_identity = self.analyzer.skeleton_bimorphic_form(identity)
        np.testing.assert_array_equal(skeleton_identity, identity)
    
    def test_canonical_form(self):
        """Test canonical form computation."""
        # Test with perfect matching (should become identity)
        perfect_matching = np.array([[0, 1], [1, 0]])
        canonical = self.analyzer.canonical_form(perfect_matching)
        expected = np.eye(2, dtype=int)
        np.testing.assert_array_equal(canonical, expected)
        
        # Test with near-perfect matching (should become complement of identity)
        near_perfect = np.array([[0, 1], [1, 0]])  # This is actually perfect
        # Let's use a true near-perfect matching
        near_perfect = np.array([[1, 0], [0, 1]])  # Identity
        canonical = self.analyzer.canonical_form(near_perfect)
        # For identity, it should remain identity
        np.testing.assert_array_equal(canonical, near_perfect)
    
    def test_morphism_exists_basic_cases(self):
        """Test basic morphism existence cases."""
        # Test identity morphism
        ladder = self.relations['two_ladder']
        self.assertTrue(self.analyzer.morphism_exists(ladder, ladder))
        
        # Test morphism from empty relation (should morph to everything)
        empty = self.relations['empty_2x2']
        complete = self.relations['complete_2x2']
        self.assertTrue(self.analyzer.morphism_exists(empty, complete))
        
        # Test morphism to universal target (dominating number 1)
        single_point = self.relations['single_point']
        self.assertTrue(self.analyzer.morphism_exists(ladder, single_point))
        
        # Test violation of dominating number condition
        # complete_2x2 has d=1, two_ladder has d=2, so complete_2x2 should not morph to two_ladder
        complete = self.relations['complete_2x2']
        ladder = self.relations['two_ladder']
        self.assertFalse(self.analyzer.morphism_exists(complete, ladder))
    
    def test_morphism_exists_two_ladder_special_case(self):
        """Test the special case of two-ladder morphisms."""
        ladder = self.relations['two_ladder']
        complement = self.relations['complement_ladder']
        
        # Both have d = d_dual = 2, so should be bimorphic
        self.assertTrue(self.analyzer.morphism_exists(ladder, complement))
        self.assertTrue(self.analyzer.morphism_exists(complement, ladder))
    
    def test_generate_finite_relations(self):
        """Test finite relation generation."""
        # Generate small set of relations
        u_sizes = [1, 2]
        v_sizes = [1, 2]
        
        relations = self.analyzer.generate_finite_relations(u_sizes, v_sizes)
        
        # Should generate at least a few relations
        self.assertGreater(len(relations), 0)
        
        # Check that all relations are binary matrices
        for relation in relations:
            self.assertTrue(np.all((relation == 0) | (relation == 1)))
        
        # Check that the empty relation is included
        has_empty = any(np.all(relation == 0) for relation in relations)
        self.assertTrue(has_empty)
    
    def test_count_graph_generation(self):
        """Test graph generation counting."""
        # Test with known small case
        count = self.analyzer.count_graph_generation([1], [1])
        # Should be 2 (empty + single point)
        self.assertEqual(count, 2)
        
        # Test with slightly larger case
        count = self.analyzer.count_graph_generation([1, 2], [1])
        # Should be more than 2
        self.assertGreater(count, 2)
    
    def test_generate_skeleton_relations(self):
        """Test skeleton relation generation."""
        # Create some test relations
        test_relations = [
            self.relations['two_ladder'],
            self.relations['complement_ladder'],
            self.relations['complete_2x2'],
            # Add a duplicate to test uniqueness
            self.relations['two_ladder']
        ]
        
        skeleton_relations = self.analyzer.generate_skeleton_relations(test_relations)
        
        # Should have fewer or equal number of unique skeletons
        self.assertLessEqual(len(skeleton_relations), len(test_relations))
        
        # All should be in canonical form
        for skeleton in skeleton_relations:
            canonical = self.analyzer.canonical_form(skeleton)
            np.testing.assert_array_equal(skeleton, canonical)
    
    def test_compute_morphism_matrix(self):
        """Test morphism matrix computation."""
        # Use a small set of known relations
        test_relations = [
            self.relations['single_point'],
            self.relations['two_ladder'],
            self.relations['complete_2x2']
        ]
        
        morphism_matrix = self.analyzer.compute_morphism_matrix(test_relations)
        
        # Should be square matrix
        self.assertEqual(morphism_matrix.shape[0], morphism_matrix.shape[1])
        self.assertEqual(morphism_matrix.shape[0], len(test_relations))
        
        # Should be boolean matrix
        self.assertTrue(morphism_matrix.dtype == bool)
        
        # Diagonal should be True (reflexivity)
        self.assertTrue(np.all(np.diag(morphism_matrix)))
        
        # Known morphisms should be True
        # complete_2x2 (index 2) should morph to single_point (index 0)
        self.assertTrue(morphism_matrix[2, 0])
    
    def test_compute_characteristics(self):
        """Test characteristics computation."""
        test_relations = [
            self.relations['single_point'],
            self.relations['two_ladder'],
            self.relations['complete_2x2']
        ]
        
        characteristics_df = self.analyzer.compute_characteristics(test_relations)
        
        # Should have correct number of rows
        self.assertEqual(len(characteristics_df), len(test_relations))
        
        # Should have expected columns
        expected_columns = ['index', 'rows', 'cols', 'dominating_number', 
                          'dual_dominating_number', 'is_symmetric', 'density']
        for col in expected_columns:
            self.assertIn(col, characteristics_df.columns)
        
        # Check specific values
        # single_point should have dominating number 1
        single_point_row = characteristics_df[characteristics_df['index'] == 0]
        self.assertEqual(single_point_row['dominating_number'].iloc[0], 1)


class TestTukeyAnalysisUtils(unittest.TestCase):
    """Test cases for TukeyAnalysisUtils."""
    
    def test_find_bimorphic_relations(self):
        """Test finding bimorphic relations."""
        # Create test morphism matrix
        # Relations 0 and 1 are bimorphic, 2 is universal target
        morphism_matrix = np.array([
            [True,  True,  False],  # 0 -> 0, 0 -> 1
            [True,  True,  False],  # 1 -> 0, 1 -> 1  
            [True,  True,  True ]   # 2 -> all
        ])
        
        bimorphic_pairs = TukeyAnalysisUtils.find_bimorphic_relations(morphism_matrix)
        
        # Should find the bimorphic pair (0, 1)
        self.assertEqual(len(bimorphic_pairs), 1)
        self.assertIn((0, 1), bimorphic_pairs)
    
    def test_compute_morphism_closure(self):
        """Test transitive closure computation."""
        # Create test matrix: 0 -> 1 -> 2
        morphism_matrix = np.array([
            [True,  True,  False],
            [False, True,  True ],
            [False, False, True ]
        ])
        
        closure = TukeyAnalysisUtils.compute_morphism_closure(morphism_matrix)
        
        # After closure: 0 should morph to 2 via transitivity
        self.assertTrue(closure[0, 2])
        
        # Original morphisms should be preserved
        self.assertTrue(closure[0, 1])
        self.assertTrue(closure[1, 2])
    
    def test_analyze_morphism_patterns(self):
        """Test morphism pattern analysis."""
        # Create test data
        morphism_matrix = np.array([
            [True,  True,  False],
            [True,  True,  True ],
            [False, False, True ]
        ])
        
        import pandas as pd
        characteristics_df = pd.DataFrame({
            'dominating_number': [1, 2, 1],
            'dual_dominating_number': [1, 2, 2],
            'rows': [1, 2, 1],
            'cols': [1, 2, 2]
        })
        
        patterns = TukeyAnalysisUtils.analyze_morphism_patterns(
            morphism_matrix, characteristics_df
        )
        
        # Check basic statistics
        self.assertEqual(patterns['total_relations'], 3)
        self.assertEqual(patterns['total_morphisms'], 6)
        self.assertEqual(patterns['reflexive_morphisms'], 3)
        self.assertEqual(patterns['bimorphic_pairs'], 1)  # Relations 0 and 1


def run_tests():
    """Run all tests."""
    # Create test suite
    loader = unittest.TestLoader()
    suite = unittest.TestSuite()
    
    # Add test classes
    suite.addTests(loader.loadTestsFromTestCase(TestTukeyMorphismAnalyzer))
    suite.addTests(loader.loadTestsFromTestCase(TestTukeyAnalysisUtils))
    
    # Run tests
    runner = unittest.TextTestRunner(verbosity=2)
    result = runner.run(suite)
    
    return result.wasSuccessful()


if __name__ == '__main__':
    success = run_tests()
    sys.exit(0 if success else 1)