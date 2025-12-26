"""
ADMET Prediction Module
=======================

Predict Absorption, Distribution, Metabolism, Excretion, and Toxicity properties.
"""

from typing import Dict, List, Optional, Any
from dataclasses import dataclass
import numpy as np
from loguru import logger


@dataclass
class ADMETProfile:
    """ADMET prediction results."""
    smiles: str
    # Absorption
    caco2_permeability: Optional[float] = None
    hia: Optional[float] = None  # Human Intestinal Absorption
    bioavailability: Optional[float] = None
    pgp_substrate: Optional[bool] = None
    
    # Distribution
    vdss: Optional[float] = None  # Volume of distribution
    bbb_permeability: Optional[float] = None
    ppb: Optional[float] = None  # Plasma protein binding
    
    # Metabolism
    cyp_inhibition: Optional[Dict[str, bool]] = None
    cyp_substrate: Optional[Dict[str, bool]] = None
    
    # Excretion
    clearance: Optional[float] = None
    half_life: Optional[float] = None
    
    # Toxicity
    ames_mutagenicity: Optional[bool] = None
    herg_inhibition: Optional[float] = None
    hepatotoxicity: Optional[bool] = None
    ld50: Optional[float] = None


class ADMETPredictor:
    """
    ADMET property predictor using machine learning models.
    
    Predicts drug-like properties including absorption, distribution,
    metabolism, excretion, and toxicity endpoints.
    """
    
    def __init__(self, model_dir: Optional[str] = None):
        """
        Initialize ADMET predictor.
        
        Args:
            model_dir: Directory containing trained models
        """
        self.model_dir = model_dir
        self._setup_rdkit()
        self.models = {}
        logger.info("ADMETPredictor initialized")
    
    def _setup_rdkit(self):
        """Setup RDKit for descriptor calculation."""
        try:
            from rdkit import Chem
            from rdkit.Chem import Descriptors, AllChem
            self.Chem = Chem
            self.Descriptors = Descriptors
            self.AllChem = AllChem
        except ImportError:
            logger.error("RDKit not available")
            raise
    
    def predict(self, smiles: str) -> ADMETProfile:
        """
        Predict ADMET properties for a molecule.
        
        Args:
            smiles: SMILES string
            
        Returns:
            ADMETProfile with predictions
        """
        mol = self.Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"Invalid SMILES: {smiles}")
        
        # Calculate descriptors
        descriptors = self._calculate_descriptors(mol)
        
        # Make predictions using heuristics or ML models
        profile = ADMETProfile(smiles=smiles)
        
        # Absorption predictions
        profile.caco2_permeability = self._predict_caco2(descriptors)
        profile.hia = self._predict_hia(descriptors)
        profile.bioavailability = self._predict_bioavailability(descriptors)
        profile.pgp_substrate = self._predict_pgp_substrate(descriptors)
        
        # Distribution predictions
        profile.bbb_permeability = self._predict_bbb(descriptors)
        profile.ppb = self._predict_ppb(descriptors)
        
        # Metabolism predictions
        profile.cyp_inhibition = self._predict_cyp_inhibition(mol)
        
        # Toxicity predictions
        profile.ames_mutagenicity = self._predict_ames(mol)
        profile.herg_inhibition = self._predict_herg(descriptors)
        profile.hepatotoxicity = self._predict_hepatotoxicity(mol)
        
        return profile
    
    def _calculate_descriptors(self, mol) -> Dict[str, float]:
        """Calculate molecular descriptors."""
        return {
            'mw': self.Descriptors.MolWt(mol),
            'logp': self.Descriptors.MolLogP(mol),
            'tpsa': self.Descriptors.TPSA(mol),
            'hbd': self.Descriptors.NumHDonors(mol),
            'hba': self.Descriptors.NumHAcceptors(mol),
            'rotatable_bonds': self.Descriptors.NumRotatableBonds(mol),
            'num_rings': self.Descriptors.RingCount(mol),
            'num_aromatic_rings': self.Descriptors.NumAromaticRings(mol),
            'num_heavy_atoms': self.Descriptors.HeavyAtomCount(mol),
            'fraction_sp3': self.Descriptors.FractionCSP3(mol),
        }
    
    def _predict_caco2(self, desc: Dict[str, float]) -> float:
        """Predict Caco-2 permeability (log cm/s)."""
        # Simplified model based on lipophilicity and PSA
        logp = desc['logp']
        tpsa = desc['tpsa']
        
        # Higher lipophilicity and lower PSA = better permeability
        perm = -5.0 + 0.3 * logp - 0.01 * tpsa
        return np.clip(perm, -8.0, -4.0)
    
    def _predict_hia(self, desc: Dict[str, float]) -> float:
        """Predict human intestinal absorption (%)."""
        # Based on molecular weight and TPSA
        mw = desc['mw']
        tpsa = desc['tpsa']
        
        if mw > 500 or tpsa > 140:
            return 50.0
        elif tpsa < 80:
            return 90.0
        else:
            return 70.0
    
    def _predict_bioavailability(self, desc: Dict[str, float]) -> float:
        """Predict oral bioavailability (F%)."""
        # Simplified rule-based prediction
        mw = desc['mw']
        logp = desc['logp']
        hbd = desc['hbd']
        rotatable = desc['rotatable_bonds']
        
        score = 100.0
        
        if mw > 500:
            score -= 20
        if logp > 5 or logp < 0:
            score -= 15
        if hbd > 5:
            score -= 15
        if rotatable > 10:
            score -= 20
        
        return np.clip(score, 10, 100)
    
    def _predict_pgp_substrate(self, desc: Dict[str, float]) -> bool:
        """Predict if molecule is P-gp substrate."""
        # Higher MW and more H-bond donors tend to be P-gp substrates
        mw = desc['mw']
        hbd = desc['hbd']
        return mw > 400 and hbd >= 2
    
    def _predict_bbb(self, desc: Dict[str, float]) -> float:
        """Predict blood-brain barrier permeability (logBB)."""
        logp = desc['logp']
        tpsa = desc['tpsa']
        
        # Clark's equation approximation
        logbb = 0.152 * logp - 0.0148 * tpsa + 0.139
        return logbb
    
    def _predict_ppb(self, desc: Dict[str, float]) -> float:
        """Predict plasma protein binding (%)."""
        logp = desc['logp']
        
        # More lipophilic = higher PPB
        ppb = 50 + 10 * logp
        return np.clip(ppb, 20, 99)
    
    def _predict_cyp_inhibition(self, mol) -> Dict[str, bool]:
        """Predict CYP450 inhibition."""
        # Simplified heuristics
        mw = self.Descriptors.MolWt(mol)
        logp = self.Descriptors.MolLogP(mol)
        
        high_risk = mw > 350 and logp > 3
        
        return {
            'CYP1A2': high_risk,
            'CYP2C9': high_risk,
            'CYP2C19': high_risk,
            'CYP2D6': high_risk and self._has_basic_nitrogen(mol),
            'CYP3A4': mw > 400
        }
    
    def _has_basic_nitrogen(self, mol) -> bool:
        """Check for basic nitrogen atoms."""
        for atom in mol.GetAtoms():
            if atom.GetSymbol() == 'N':
                if atom.GetFormalCharge() > 0:
                    return True
                if not atom.GetIsAromatic() and atom.GetTotalNumHs() >= 2:
                    return True
        return False
    
    def _predict_ames(self, mol) -> bool:
        """Predict Ames mutagenicity."""
        # Check for known mutagenic groups
        mutagenic_patterns = [
            '[N+](=O)[O-]',  # Nitro group
            '[N]=[N]',  # Azo group
            'Br',  # Bromine
        ]
        
        smiles = self.Chem.MolToSmiles(mol)
        for pattern in mutagenic_patterns:
            if pattern in smiles:
                return True
        return False
    
    def _predict_herg(self, desc: Dict[str, float]) -> float:
        """Predict hERG inhibition (pIC50)."""
        logp = desc['logp']
        mw = desc['mw']
        
        # Higher lipophilicity and MW = higher hERG risk
        pic50 = 3.5 + 0.3 * logp + 0.002 * mw
        return pic50
    
    def _predict_hepatotoxicity(self, mol) -> bool:
        """Predict hepatotoxicity risk."""
        mw = self.Descriptors.MolWt(mol)
        logp = self.Descriptors.MolLogP(mol)
        
        # Simplified rule
        return mw > 500 or logp > 4
    
    def batch_predict(self, smiles_list: List[str]) -> List[ADMETProfile]:
        """
        Predict ADMET for multiple molecules.
        
        Args:
            smiles_list: List of SMILES strings
            
        Returns:
            List of ADMETProfile objects
        """
        results = []
        for smiles in smiles_list:
            try:
                profile = self.predict(smiles)
                results.append(profile)
            except Exception as e:
                logger.warning(f"Failed to predict for {smiles}: {e}")
                results.append(ADMETProfile(smiles=smiles))
        return results
    
    def check_safety_alerts(self, profile: ADMETProfile) -> List[str]:
        """
        Check for safety alerts in ADMET profile.
        
        Args:
            profile: ADMETProfile object
            
        Returns:
            List of alert messages
        """
        alerts = []
        
        if profile.ames_mutagenicity:
            alerts.append("⚠️ Ames positive - mutagenicity risk")
        
        if profile.herg_inhibition and profile.herg_inhibition > 6.0:
            alerts.append("⚠️ High hERG inhibition - cardiotoxicity risk")
        
        if profile.hepatotoxicity:
            alerts.append("⚠️ Hepatotoxicity risk detected")
        
        if profile.bioavailability and profile.bioavailability < 30:
            alerts.append("⚠️ Low oral bioavailability (<30%)")
        
        if profile.pgp_substrate:
            alerts.append("ℹ️ P-gp substrate - may affect oral absorption")
        
        return alerts

