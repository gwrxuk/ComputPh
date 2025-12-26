"""
Computational Biology & AI-Driven Drug Design Platform
=======================================================

A comprehensive platform for:
- Computational and AI-Driven Drug Design
- Structure Biology and Protein Structure Prediction
- Antibody Engineering
- Protein Drug Design
"""

__version__ = "1.0.0"
__author__ = "CompBio Team"

from . import drug_design
from . import structure_biology
from . import antibody_engineering
from . import protein_design
from . import utils

__all__ = [
    "drug_design",
    "structure_biology", 
    "antibody_engineering",
    "protein_design",
    "utils",
]

