"""
Molecular Property Calculator
=============================

Calculate molecular descriptors and properties for drug design.
"""

from typing import Dict, List, Optional, Union
import numpy as np
from dataclasses import dataclass
from loguru import logger


@dataclass
class MolecularProperties:
    """Container for molecular properties."""
    smiles: str
    molecular_weight: float
    logp: float
    hbd: int  # H-bond donors
    hba: int  # H-bond acceptors
    tpsa: float  # Topological polar surface area
    rotatable_bonds: int
    num_rings: int
    num_aromatic_rings: int
    qed: float  # Drug-likeness score
    lipinski_violations: int


class MolecularPropertyCalculator:
    """
    Calculate molecular properties and descriptors.
    
    Uses RDKit for molecular property calculations and supports
    Lipinski's Rule of Five analysis and QED drug-likeness scoring.
    """
    
    def __init__(self):
        """Initialize the property calculator."""
        try:
            from rdkit import Chem
            from rdkit.Chem import Descriptors, Lipinski, QED
            self.Chem = Chem
            self.Descriptors = Descriptors
            self.Lipinski = Lipinski
            self.QED = QED
            logger.info("MolecularPropertyCalculator initialized successfully")
        except ImportError:
            logger.error("RDKit not available. Install with: pip install rdkit")
            raise
    
    def calculate(self, smiles: str) -> Optional[MolecularProperties]:
        """
        Calculate properties for a molecule from SMILES.
        
        Args:
            smiles: SMILES string representation of the molecule
            
        Returns:
            MolecularProperties object or None if parsing fails
        """
        mol = self.Chem.MolFromSmiles(smiles)
        if mol is None:
            logger.warning(f"Failed to parse SMILES: {smiles}")
            return None
        
        # Calculate properties
        mw = self.Descriptors.MolWt(mol)
        logp = self.Descriptors.MolLogP(mol)
        hbd = self.Lipinski.NumHDonors(mol)
        hba = self.Lipinski.NumHAcceptors(mol)
        tpsa = self.Descriptors.TPSA(mol)
        rot_bonds = self.Lipinski.NumRotatableBonds(mol)
        num_rings = self.Descriptors.RingCount(mol)
        num_aromatic = self.Descriptors.NumAromaticRings(mol)
        qed = self.QED.qed(mol)
        
        # Lipinski violations
        violations = self._count_lipinski_violations(mw, logp, hbd, hba)
        
        return MolecularProperties(
            smiles=smiles,
            molecular_weight=mw,
            logp=logp,
            hbd=hbd,
            hba=hba,
            tpsa=tpsa,
            rotatable_bonds=rot_bonds,
            num_rings=num_rings,
            num_aromatic_rings=num_aromatic,
            qed=qed,
            lipinski_violations=violations
        )
    
    def _count_lipinski_violations(
        self, mw: float, logp: float, hbd: int, hba: int
    ) -> int:
        """Count Lipinski's Rule of Five violations."""
        violations = 0
        if mw > 500:
            violations += 1
        if logp > 5:
            violations += 1
        if hbd > 5:
            violations += 1
        if hba > 10:
            violations += 1
        return violations
    
    def batch_calculate(
        self, smiles_list: List[str]
    ) -> List[Optional[MolecularProperties]]:
        """
        Calculate properties for a batch of molecules.
        
        Args:
            smiles_list: List of SMILES strings
            
        Returns:
            List of MolecularProperties objects
        """
        return [self.calculate(s) for s in smiles_list]
    
    def is_drug_like(
        self, 
        props: MolecularProperties, 
        max_violations: int = 1
    ) -> bool:
        """
        Check if molecule is drug-like based on Lipinski's rules.
        
        Args:
            props: MolecularProperties object
            max_violations: Maximum allowed violations (default: 1)
            
        Returns:
            True if drug-like, False otherwise
        """
        return props.lipinski_violations <= max_violations
    
    def calculate_descriptors_2d(self, smiles: str) -> Optional[Dict[str, float]]:
        """
        Calculate extended 2D descriptors for a molecule.
        
        Args:
            smiles: SMILES string
            
        Returns:
            Dictionary of descriptor names and values
        """
        mol = self.Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        
        descriptors = {}
        for name, func in self.Descriptors.descList:
            try:
                descriptors[name] = func(mol)
            except Exception:
                descriptors[name] = None
        
        return descriptors
    
    def calculate_fingerprint(
        self, 
        smiles: str, 
        fp_type: str = "morgan",
        radius: int = 2,
        n_bits: int = 2048
    ) -> Optional[np.ndarray]:
        """
        Calculate molecular fingerprint.
        
        Args:
            smiles: SMILES string
            fp_type: Fingerprint type ('morgan', 'maccs', 'rdkit')
            radius: Radius for Morgan fingerprint
            n_bits: Number of bits in fingerprint
            
        Returns:
            Numpy array of fingerprint bits
        """
        from rdkit.Chem import AllChem, MACCSkeys
        
        mol = self.Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        
        if fp_type == "morgan":
            fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
        elif fp_type == "maccs":
            fp = MACCSkeys.GenMACCSKeys(mol)
        elif fp_type == "rdkit":
            fp = self.Chem.RDKFingerprint(mol, fpSize=n_bits)
        else:
            raise ValueError(f"Unknown fingerprint type: {fp_type}")
        
        return np.array(fp)

