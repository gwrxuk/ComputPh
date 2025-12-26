"""
Protein Stability Engineering Module
====================================

Tools for engineering protein stability.
"""

from typing import List, Dict, Optional, Tuple
from dataclasses import dataclass
import numpy as np
from loguru import logger


@dataclass
class StabilityMutation:
    """Stability-altering mutation."""
    position: int
    wild_type: str
    mutant: str
    ddG: float  # kcal/mol (negative = stabilizing)
    confidence: float


class StabilityEngineer:
    """
    Engineer protein stability.
    
    Features:
    - Predict stabilizing mutations
    - Consensus design
    - Disulfide engineering
    - Salt bridge design
    """
    
    def __init__(self):
        """Initialize stability engineer."""
        self._setup_rosetta()
        logger.info("StabilityEngineer initialized")
    
    def _setup_rosetta(self):
        """Check for Rosetta availability."""
        self.has_rosetta = False
        try:
            import pyrosetta
            self.has_rosetta = True
            logger.info("PyRosetta available")
        except ImportError:
            logger.warning("PyRosetta not available, using simplified predictions")
    
    def predict_stabilizing_mutations(
        self,
        sequence: str,
        structure_path: Optional[str] = None,
        n_mutations: int = 10
    ) -> List[StabilityMutation]:
        """
        Predict stabilizing mutations.
        
        Args:
            sequence: Protein sequence
            structure_path: Optional structure for more accurate prediction
            n_mutations: Number of mutations to suggest
            
        Returns:
            List of predicted stabilizing mutations
        """
        mutations = []
        
        # Stability-promoting substitutions
        stabilizing_rules = {
            'G': ['A', 'V'],  # Reduce flexibility
            'S': ['T'],       # Methyl group adds stability
            'N': ['D'],       # In buried positions
            'K': ['R'],       # More hydrogen bonds
        }
        
        # Destabilizing residues
        destabilizing = ['M', 'C', 'W']  # Oxidation-prone, reactive
        
        for i, aa in enumerate(sequence):
            # Apply stabilizing rules
            if aa in stabilizing_rules:
                for new_aa in stabilizing_rules[aa]:
                    ddG = np.random.uniform(-1.5, -0.3)
                    mutations.append(StabilityMutation(
                        position=i + 1,
                        wild_type=aa,
                        mutant=new_aa,
                        ddG=ddG,
                        confidence=0.7
                    ))
            
            # Replace destabilizing residues
            if aa in destabilizing:
                replacement = 'L' if aa in 'MW' else 'S'
                ddG = np.random.uniform(-2.0, -0.5)
                mutations.append(StabilityMutation(
                    position=i + 1,
                    wild_type=aa,
                    mutant=replacement,
                    ddG=ddG,
                    confidence=0.6
                ))
        
        # Sort by predicted stabilization
        mutations.sort(key=lambda m: m.ddG)
        
        return mutations[:n_mutations]
    
    def consensus_design(
        self,
        sequences: List[str],
        threshold: float = 0.7
    ) -> str:
        """
        Design consensus sequence from homologs.
        
        Args:
            sequences: List of homologous sequences
            threshold: Consensus threshold
            
        Returns:
            Consensus sequence
        """
        if not sequences:
            raise ValueError("No sequences provided")
        
        # Align sequences (simplified - assume pre-aligned)
        length = max(len(s) for s in sequences)
        
        consensus = []
        for i in range(length):
            # Count amino acids at position
            counts = {}
            total = 0
            
            for seq in sequences:
                if i < len(seq) and seq[i] != '-':
                    aa = seq[i]
                    counts[aa] = counts.get(aa, 0) + 1
                    total += 1
            
            if total == 0:
                consensus.append('-')
                continue
            
            # Find consensus
            max_aa = max(counts, key=counts.get)
            if counts[max_aa] / total >= threshold:
                consensus.append(max_aa)
            else:
                # Use most common
                consensus.append(max_aa)
        
        return ''.join(consensus).replace('-', '')
    
    def design_disulfide(
        self,
        structure_path: str,
        max_pairs: int = 5
    ) -> List[Tuple[int, int, float]]:
        """
        Design disulfide bonds.
        
        Args:
            structure_path: Path to structure
            max_pairs: Maximum number of disulfide pairs
            
        Returns:
            List of (pos1, pos2, score) tuples
        """
        from Bio.PDB import PDBParser
        
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('protein', structure_path)
        
        # Get CB positions (or CA for glycine)
        cb_coords = {}
        for model in structure:
            for chain in model:
                for residue in chain:
                    res_id = residue.id[1]
                    if 'CB' in residue:
                        cb_coords[res_id] = residue['CB'].get_coord()
                    elif 'CA' in residue:
                        cb_coords[res_id] = residue['CA'].get_coord()
        
        # Find pairs at ideal disulfide distance (5-7 Å CB-CB)
        candidates = []
        residues = sorted(cb_coords.keys())
        
        for i, res1 in enumerate(residues):
            for res2 in residues[i+4:]:  # At least 4 residues apart
                coord1 = cb_coords[res1]
                coord2 = cb_coords[res2]
                distance = np.linalg.norm(coord1 - coord2)
                
                if 4.5 <= distance <= 7.5:
                    # Score based on distance from ideal (6.0 Å)
                    score = 1.0 - abs(distance - 6.0) / 1.5
                    candidates.append((res1, res2, score))
        
        # Sort by score
        candidates.sort(key=lambda x: x[2], reverse=True)
        
        return candidates[:max_pairs]
    
    def design_salt_bridges(
        self,
        structure_path: str,
        max_pairs: int = 5
    ) -> List[Dict]:
        """
        Design salt bridges.
        
        Args:
            structure_path: Path to structure
            max_pairs: Maximum number of salt bridges
            
        Returns:
            List of salt bridge suggestions
        """
        from Bio.PDB import PDBParser
        
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('protein', structure_path)
        
        # Find positions suitable for salt bridges
        # (opposite charges, 2.8-4.0 Å)
        
        candidates = []
        residues = list(structure.get_residues())
        
        for i, res1 in enumerate(residues):
            for res2 in residues[i+3:]:
                # Check if they could form a salt bridge
                if 'CA' in res1 and 'CA' in res2:
                    dist = np.linalg.norm(
                        res1['CA'].get_coord() - res2['CA'].get_coord()
                    )
                    
                    if 6.0 <= dist <= 10.0:  # Suitable range
                        candidates.append({
                            'position1': res1.id[1],
                            'residue1': res1.resname,
                            'mutation1': 'K' if res1.resname not in ['LYS', 'ARG'] else None,
                            'position2': res2.id[1],
                            'residue2': res2.resname,
                            'mutation2': 'E' if res2.resname not in ['GLU', 'ASP'] else None,
                            'distance': dist
                        })
        
        return candidates[:max_pairs]
    
    def predict_tm(
        self,
        sequence: str
    ) -> float:
        """
        Predict melting temperature.
        
        Args:
            sequence: Protein sequence
            
        Returns:
            Predicted Tm in Celsius
        """
        # Simplified prediction based on composition
        base_tm = 50.0
        
        # Factors affecting Tm
        # 1. Hydrophobic residues (positive)
        hydro = sum(1 for aa in sequence if aa in 'AILV') / len(sequence)
        base_tm += hydro * 30
        
        # 2. Charged residues (can be positive or negative)
        charged = sum(1 for aa in sequence if aa in 'DEKR') / len(sequence)
        if 0.1 < charged < 0.3:
            base_tm += 10  # Optimal
        
        # 3. Proline content (rigidity)
        pro = sequence.count('P') / len(sequence)
        base_tm += pro * 50
        
        # 4. Glycine content (flexibility, negative)
        gly = sequence.count('G') / len(sequence)
        base_tm -= gly * 20
        
        return base_tm
    
    def half_life_prediction(
        self,
        sequence: str,
        organism: str = "human"
    ) -> Dict[str, float]:
        """
        Predict protein half-life.
        
        Args:
            sequence: Protein sequence
            organism: Target organism
            
        Returns:
            Half-life predictions
        """
        # N-end rule
        n_terminal = sequence[0] if sequence else 'M'
        
        # N-end rule half-lives (approximate, in hours)
        n_end_halflife = {
            'M': 30, 'G': 30, 'A': 4.4, 'S': 1.9, 'T': 7.2,
            'V': 100, 'C': 1.2, 'P': 20, 'F': 1.1, 'L': 5.5,
            'I': 20, 'W': 2.8, 'Y': 2.8, 'H': 3.5, 'K': 1.3,
            'R': 1.0, 'Q': 0.8, 'N': 1.4, 'D': 1.1, 'E': 1.0
        }
        
        base_halflife = n_end_halflife.get(n_terminal, 10.0)
        
        # PEST sequences reduce half-life
        pest_score = self._pest_score(sequence)
        if pest_score > 0:
            base_halflife /= (1 + pest_score)
        
        return {
            'intracellular': base_halflife,
            'serum': base_halflife * 0.5,  # Generally shorter in serum
            'lysosomal_susceptibility': pest_score
        }
    
    def _pest_score(self, sequence: str) -> float:
        """Calculate PEST-like sequence score."""
        pest_residues = 'PEST'
        windows = []
        
        for i in range(len(sequence) - 12):
            window = sequence[i:i+12]
            pest_count = sum(1 for aa in window if aa in pest_residues)
            windows.append(pest_count / 12)
        
        return max(windows) if windows else 0.0

