"""
Antibody Engineering Module
===========================

Tools for antibody design and engineering including:
- Antibody numbering and annotation
- CDR identification and analysis
- Humanization
- Structure prediction
- Developability assessment
"""

from .antibody_analysis import AntibodyAnalyzer
from .cdr_engineering import CDRDesigner
from .humanization import Humanizer
from .developability import DevelopabilityAssessor

__all__ = [
    "AntibodyAnalyzer",
    "CDRDesigner",
    "Humanizer",
    "DevelopabilityAssessor",
]

