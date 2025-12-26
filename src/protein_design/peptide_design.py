"""
Peptide Design Module
=====================

Tools for therapeutic peptide design.
"""

from typing import List, Dict, Optional, Tuple
from dataclasses import dataclass
import numpy as np
from loguru import logger


@dataclass
class DesignedPeptide:
    """Designed peptide with properties."""
    sequence: str
    length: int
    molecular_weight: float
    net_charge: float
    hydrophobicity: float
    stability_score: float
    cell_penetrating: bool
    antimicrobial_score: float


class PeptideDesigner:
    """
    Design therapeutic peptides.
    
    Features:
    - Cell-penetrating peptide design
    - Antimicrobial peptide design
    - Cyclization strategies
    - Stability optimization
    """
    
    def __init__(self):
        """Initialize peptide designer."""
        self._amino_acid_properties = self._load_aa_properties()
        logger.info("PeptideDesigner initialized")
    
    def _load_aa_properties(self) -> Dict[str, Dict]:
        """Load amino acid physicochemical properties."""
        return {
            'A': {'mw': 89.1, 'charge': 0, 'hydrophobicity': 1.8},
            'C': {'mw': 121.2, 'charge': 0, 'hydrophobicity': 2.5},
            'D': {'mw': 133.1, 'charge': -1, 'hydrophobicity': -3.5},
            'E': {'mw': 147.1, 'charge': -1, 'hydrophobicity': -3.5},
            'F': {'mw': 165.2, 'charge': 0, 'hydrophobicity': 2.8},
            'G': {'mw': 75.1, 'charge': 0, 'hydrophobicity': -0.4},
            'H': {'mw': 155.2, 'charge': 0.5, 'hydrophobicity': -3.2},
            'I': {'mw': 131.2, 'charge': 0, 'hydrophobicity': 4.5},
            'K': {'mw': 146.2, 'charge': 1, 'hydrophobicity': -3.9},
            'L': {'mw': 131.2, 'charge': 0, 'hydrophobicity': 3.8},
            'M': {'mw': 149.2, 'charge': 0, 'hydrophobicity': 1.9},
            'N': {'mw': 132.1, 'charge': 0, 'hydrophobicity': -3.5},
            'P': {'mw': 115.1, 'charge': 0, 'hydrophobicity': -1.6},
            'Q': {'mw': 146.2, 'charge': 0, 'hydrophobicity': -3.5},
            'R': {'mw': 174.2, 'charge': 1, 'hydrophobicity': -4.5},
            'S': {'mw': 105.1, 'charge': 0, 'hydrophobicity': -0.8},
            'T': {'mw': 119.1, 'charge': 0, 'hydrophobicity': -0.7},
            'V': {'mw': 117.1, 'charge': 0, 'hydrophobicity': 4.2},
            'W': {'mw': 204.2, 'charge': 0, 'hydrophobicity': -0.9},
            'Y': {'mw': 181.2, 'charge': 0, 'hydrophobicity': -1.3},
        }
    
    def calculate_properties(self, sequence: str) -> DesignedPeptide:
        """
        Calculate peptide properties.
        
        Args:
            sequence: Peptide sequence
            
        Returns:
            DesignedPeptide with calculated properties
        """
        props = self._amino_acid_properties
        
        # Calculate properties
        mw = sum(props.get(aa, {}).get('mw', 0) for aa in sequence)
        mw -= (len(sequence) - 1) * 18.0  # Subtract water for peptide bonds
        
        charge = sum(props.get(aa, {}).get('charge', 0) for aa in sequence)
        
        hydro = sum(props.get(aa, {}).get('hydrophobicity', 0) for aa in sequence)
        hydro /= max(len(sequence), 1)
        
        # Estimate stability
        stability = self._estimate_stability(sequence)
        
        # Check cell-penetrating potential
        cpp = self._is_cell_penetrating(sequence)
        
        # Antimicrobial score
        amp = self._predict_antimicrobial(sequence)
        
        return DesignedPeptide(
            sequence=sequence,
            length=len(sequence),
            molecular_weight=mw,
            net_charge=charge,
            hydrophobicity=hydro,
            stability_score=stability,
            cell_penetrating=cpp,
            antimicrobial_score=amp
        )
    
    def _estimate_stability(self, sequence: str) -> float:
        """Estimate peptide stability."""
        score = 1.0
        
        # Penalize degradation-prone motifs
        if 'NG' in sequence or 'DG' in sequence:
            score -= 0.2
        
        if 'M' in sequence:
            score -= 0.1  # Oxidation
        
        if 'C' in sequence and sequence.count('C') == 1:
            score -= 0.1  # Unpaired cysteine
        
        # Reward stabilizing features
        if sequence.count('P') >= 2:
            score += 0.1  # Proline rigidity
        
        return max(0, min(score, 1.0))
    
    def _is_cell_penetrating(self, sequence: str) -> bool:
        """Check cell-penetrating potential."""
        # High positive charge and amphipathic character
        charge = sum(1 for aa in sequence if aa in 'RK')
        aromatic = sum(1 for aa in sequence if aa in 'WFY')
        
        charge_ratio = charge / max(len(sequence), 1)
        aromatic_ratio = aromatic / max(len(sequence), 1)
        
        return charge_ratio > 0.3 and aromatic_ratio > 0.1
    
    def _predict_antimicrobial(self, sequence: str) -> float:
        """Predict antimicrobial activity."""
        # Cationic and amphipathic
        charge = sum(1 for aa in sequence if aa in 'RK')
        hydrophobic = sum(1 for aa in sequence if aa in 'AILV')
        
        charge_ratio = charge / max(len(sequence), 1)
        hydro_ratio = hydrophobic / max(len(sequence), 1)
        
        # AMP score based on charge and hydrophobicity balance
        if charge_ratio > 0.2 and 0.3 < hydro_ratio < 0.6:
            return 0.8
        elif charge_ratio > 0.15:
            return 0.5
        return 0.2
    
    def design_cpp(
        self,
        length: int = 12,
        cargo_compatible: bool = True,
        n_designs: int = 50
    ) -> List[DesignedPeptide]:
        """
        Design cell-penetrating peptides.
        
        Args:
            length: Target peptide length
            cargo_compatible: Design for cargo attachment
            n_designs: Number of designs to generate
            
        Returns:
            List of designed CPPs
        """
        logger.info(f"Designing {n_designs} CPPs of length {length}")
        
        # CPP-favored residues
        cpp_residues = 'RRKWFRRK'  # Arg-rich with aromatics
        
        designs = []
        for _ in range(n_designs):
            # Generate sequence
            seq = ''.join(np.random.choice(list(cpp_residues)) for _ in range(length))
            
            # Add cysteine for cargo if needed
            if cargo_compatible:
                pos = np.random.randint(0, length)
                seq = seq[:pos] + 'C' + seq[pos+1:]
            
            peptide = self.calculate_properties(seq)
            
            if peptide.cell_penetrating:
                designs.append(peptide)
        
        designs.sort(key=lambda p: p.net_charge, reverse=True)
        return designs
    
    def design_antimicrobial(
        self,
        length: int = 15,
        target: str = "gram_negative",
        n_designs: int = 50
    ) -> List[DesignedPeptide]:
        """
        Design antimicrobial peptides.
        
        Args:
            length: Target length
            target: Target organism type
            n_designs: Number of designs
            
        Returns:
            List of designed AMPs
        """
        logger.info(f"Designing AMPs for {target}")
        
        # AMP-favored residues
        if target == "gram_negative":
            amp_residues = 'KKRRLLAAVVFF'
        else:
            amp_residues = 'KKRRLLWWFF'
        
        designs = []
        for _ in range(n_designs * 2):
            seq = ''.join(np.random.choice(list(amp_residues)) for _ in range(length))
            peptide = self.calculate_properties(seq)
            
            if peptide.antimicrobial_score > 0.5:
                designs.append(peptide)
            
            if len(designs) >= n_designs:
                break
        
        designs.sort(key=lambda p: p.antimicrobial_score, reverse=True)
        return designs
    
    def cyclize_peptide(
        self,
        sequence: str,
        method: str = "head_to_tail"
    ) -> str:
        """
        Design cyclization strategy.
        
        Args:
            sequence: Linear peptide sequence
            method: Cyclization method
            
        Returns:
            Modified sequence with cyclization features
        """
        if method == "head_to_tail":
            # Standard backbone cyclization
            return f"cyclo({sequence})"
        elif method == "disulfide":
            # Add cysteines at termini
            return f"C{sequence}C"
        elif method == "thioether":
            return f"C{sequence}"
        
        return sequence
    
    def optimize_stability(
        self,
        sequence: str,
        strategy: str = "d_amino_acids"
    ) -> str:
        """
        Optimize peptide stability.
        
        Args:
            sequence: Input sequence
            strategy: Stabilization strategy
            
        Returns:
            Modified sequence
        """
        if strategy == "d_amino_acids":
            # Lowercase indicates D-amino acid
            return sequence.lower()
        elif strategy == "n_methylation":
            # Add N-methylation markers
            return 'NMe-' + '-NMe-'.join(sequence)
        elif strategy == "retro_inverso":
            # Reverse and use D-amino acids
            return sequence[::-1].lower()
        
        return sequence


class PeptideMacrocycle:
    """Design peptide macrocycles."""
    
    def __init__(self):
        """Initialize macrocycle designer."""
        logger.info("PeptideMacrocycle designer initialized")
    
    def design_macrocycle(
        self,
        target_size: int = 8,
        scaffold: str = "cyclic_peptide",
        n_designs: int = 20
    ) -> List[Dict]:
        """
        Design peptide macrocycles.
        
        Args:
            target_size: Ring size
            scaffold: Scaffold type
            n_designs: Number of designs
            
        Returns:
            List of macrocycle designs
        """
        designs = []
        
        # Macrocycle-compatible residues
        macro_aas = 'AVLIPFYWNQSTG'  # Avoid charged, favor turn-forming
        
        for i in range(n_designs):
            # Generate sequence
            seq = ''.join(np.random.choice(list(macro_aas)) for _ in range(target_size))
            
            # Ensure turn-forming residue
            if 'P' not in seq and 'G' not in seq:
                pos = target_size // 2
                seq = seq[:pos] + 'P' + seq[pos+1:]
            
            designs.append({
                'sequence': seq,
                'scaffold': scaffold,
                'ring_size': target_size,
                'predicted_oral_bioavailability': np.random.uniform(0.1, 0.5)
            })
        
        return designs

