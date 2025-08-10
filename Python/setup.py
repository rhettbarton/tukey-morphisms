#!/usr/bin/env python3
"""
Setup script for the Tukey Morphisms package.
"""

from setuptools import setup, find_packages
import os
from pathlib import Path

# Read README for long description
this_directory = Path(__file__).parent
long_description = (this_directory / "README.md").read_text()

# Read requirements
requirements = [
    "numpy>=1.19.0",
    "pandas>=1.3.0",
    "matplotlib>=3.3.0",
    "seaborn>=0.11.0",
    "networkx>=2.5",
    "scipy>=1.7.0"
]

setup(
    name="tukey-morphisms",
    version="1.0.0",
    author="Your Name",
    author_email="your.email@example.com",
    description="Analysis of Tukey morphisms between finite binary relations",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/yourusername/tukey-morphisms",
    packages=find_packages(),
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Mathematics",
        "License :: OSI Approved :: MIT License",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
    ],
    python_requires=">=3.8",
    install_requires=requirements,
    extras_require={
        "dev": [
            "pytest>=6.0",
            "pytest-cov>=2.0",
            "black>=21.0",
            "flake8>=3.8",
            "mypy>=0.812",
        ],
        "docs": [
            "sphinx>=4.0",
            "sphinx-rtd-theme>=0.5",
        ],
    },
    entry_points={
        "console_scripts": [
            "tukey-analyze=tukey_morphisms:main",
        ],
    },
    include_package_data=True,
    package_data={
        "tukey_morphisms": ["*.md", "examples/*.py"],
    },
)