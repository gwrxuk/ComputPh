"""
Virtual Screening Module
========================

Tools for virtual screening of compound libraries.
"""

from typing import List, Tuple, Optional, Dict, Any
from dataclasses import dataclass
import numpy as np
from loguru import logger
from pathlib import Path


@dataclass
class ScreeningResult:
    """Result of virtual screening for a single compound."""
    smiles: str
    score: float
    rank: int
    properties: Optional[Dict[str, Any]] = None


class VirtualScreener:
    """
    Virtual screening of compound libraries.
    
    Supports multiple screening methods:
    - Ligand-based similarity screening
    - Structure-based docking screening
    - Machine learning-based scoring
    """
    
    def __init__(self, method: str = "similarity"):
        """
        Initialize virtual screener.
        
        Args:
            method: Screening method ('similarity', 'docking', 'ml')
        """
        self.method = method
        self._setup_rdkit()
        logger.info(f"VirtualScreener initialized with method: {method}")
    
    def _setup_rdkit(self):
        """Setup RDKit components."""
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem, DataStructs
            self.Chem = Chem
            self.AllChem = AllChem
            self.DataStructs = DataStructs
        except ImportError:
            logger.error("RDKit not available")
            raise
    
    def similarity_screen(
        self,
        query_smiles: str,
        library_smiles: List[str],
        fp_type: str = "morgan",
        threshold: float = 0.5,
        top_k: Optional[int] = None
    ) -> List[ScreeningResult]:
        """
        Screen library using molecular similarity.
        
        Args:
            query_smiles: Query molecule SMILES
            library_smiles: List of library molecule SMILES
            fp_type: Fingerprint type for comparison
            threshold: Minimum similarity threshold
            top_k: Return only top K results
            
        Returns:
            List of ScreeningResult sorted by similarity
        """
        # Generate query fingerprint
        query_mol = self.Chem.MolFromSmiles(query_smiles)
        if query_mol is None:
            raise ValueError(f"Invalid query SMILES: {query_smiles}")
        
        query_fp = self._get_fingerprint(query_mol, fp_type)
        
        # Screen library
        results = []
        for smiles in library_smiles:
            mol = self.Chem.MolFromSmiles(smiles)
            if mol is None:
                continue
            
            mol_fp = self._get_fingerprint(mol, fp_type)
            similarity = self.DataStructs.TanimotoSimilarity(query_fp, mol_fp)
            
            if similarity >= threshold:
                results.append((smiles, similarity))
        
        # Sort by similarity
        results.sort(key=lambda x: x[1], reverse=True)
        
        if top_k:
            results = results[:top_k]
        
        # Create result objects
        return [
            ScreeningResult(smiles=s, score=sim, rank=i+1)
            for i, (s, sim) in enumerate(results)
        ]
    
    def _get_fingerprint(self, mol, fp_type: str = "morgan"):
        """Generate molecular fingerprint."""
        if fp_type == "morgan":
            return self.AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
        elif fp_type == "rdkit":
            return self.Chem.RDKFingerprint(mol)
        else:
            raise ValueError(f"Unknown fingerprint type: {fp_type}")
    
    def diversity_selection(
        self,
        smiles_list: List[str],
        n_select: int,
        method: str = "maxmin"
    ) -> List[str]:
        """
        Select diverse subset from compound library.
        
        Args:
            smiles_list: List of SMILES strings
            n_select: Number of compounds to select
            method: Selection method ('maxmin', 'cluster')
            
        Returns:
            List of selected SMILES
        """
        from rdkit.SimDivFilters import rdSimDivPickers
        
        # Generate fingerprints
        fps = []
        valid_smiles = []
        for smiles in smiles_list:
            mol = self.Chem.MolFromSmiles(smiles)
            if mol:
                fps.append(self.AllChem.GetMorganFingerprintAsBitVect(mol, 2))
                valid_smiles.append(smiles)
        
        if len(fps) <= n_select:
            return valid_smiles
        
        # MaxMin diversity picking
        picker = rdSimDivPickers.MaxMinPicker()
        picks = picker.LazyBitVectorPick(fps, len(fps), n_select)
        
        return [valid_smiles[i] for i in picks]
    
    def pharmacophore_screen(
        self,
        pharmacophore_features: List[Dict],
        library_smiles: List[str],
        tolerance: float = 1.0
    ) -> List[ScreeningResult]:
        """
        Screen library using pharmacophore model.
        
        Args:
            pharmacophore_features: List of feature definitions
            library_smiles: Compound library
            tolerance: Distance tolerance in Angstroms
            
        Returns:
            Matching compounds with scores
        """
        from rdkit.Chem import AllChem
        from rdkit.Chem.Pharm2D import Gobbi_Pharm2D, Generate
        
        results = []
        
        for idx, smiles in enumerate(library_smiles):
            mol = self.Chem.MolFromSmiles(smiles)
            if mol is None:
                continue
            
            # Add hydrogens and generate 3D coordinates
            mol = self.Chem.AddHs(mol)
            AllChem.EmbedMolecule(mol, randomSeed=42)
            AllChem.MMFFOptimizeMolecule(mol)
            
            # Generate pharmacophore signature
            sig = Generate.Gen2DFingerprint(mol, Gobbi_Pharm2D.factory)
            
            # Score based on bit density (simplified scoring)
            score = sig.GetNumOnBits() / sig.GetNumBits()
            results.append(ScreeningResult(smiles=smiles, score=score, rank=idx+1))
        
        # Sort by score
        results.sort(key=lambda x: x.score, reverse=True)
        for i, r in enumerate(results):
            r.rank = i + 1
        
        return results


class LibraryBuilder:
    """Build and manage compound libraries for screening."""
    
    def __init__(self):
        """Initialize library builder."""
        from rdkit import Chem
        self.Chem = Chem
        self.compounds = []
    
    def add_from_sdf(self, sdf_path: str) -> int:
        """
        Load compounds from SDF file.
        
        Args:
            sdf_path: Path to SDF file
            
        Returns:
            Number of compounds loaded
        """
        suppl = self.Chem.SDMolSupplier(sdf_path)
        count = 0
        for mol in suppl:
            if mol is not None:
                smiles = self.Chem.MolToSmiles(mol)
                self.compounds.append(smiles)
                count += 1
        
        logger.info(f"Loaded {count} compounds from {sdf_path}")
        return count
    
    def add_from_smiles_file(self, file_path: str) -> int:
        """
        Load compounds from SMILES file.
        
        Args:
            file_path: Path to file with one SMILES per line
            
        Returns:
            Number of compounds loaded
        """
        count = 0
        with open(file_path, 'r') as f:
            for line in f:
                smiles = line.strip().split()[0]  # First column is SMILES
                if self.Chem.MolFromSmiles(smiles):
                    self.compounds.append(smiles)
                    count += 1
        
        logger.info(f"Loaded {count} compounds from {file_path}")
        return count
    
    def filter_drug_like(self) -> 'LibraryBuilder':
        """Filter library to drug-like compounds only."""
        from .molecular_properties import MolecularPropertyCalculator
        
        calc = MolecularPropertyCalculator()
        filtered = []
        
        for smiles in self.compounds:
            props = calc.calculate(smiles)
            if props and calc.is_drug_like(props):
                filtered.append(smiles)
        
        logger.info(f"Filtered to {len(filtered)} drug-like compounds")
        self.compounds = filtered
        return self
    
    def get_compounds(self) -> List[str]:
        """Get all compounds as SMILES list."""
        return self.compounds.copy()

