"""
Protein Sequence Design Module
==============================

AI-driven protein sequence design and optimization.
"""

from typing import List, Dict, Optional, Tuple, Any
from dataclasses import dataclass
import numpy as np
from loguru import logger


@dataclass
class DesignedSequence:
    """Designed protein sequence with metadata."""
    sequence: str
    score: float
    properties: Dict[str, Any]
    design_method: str


class ProteinDesigner:
    """
    Design protein sequences using AI/ML methods.
    
    Features:
    - Inverse folding (structure to sequence)
    - Sequence optimization
    - Functional site design
    - De novo protein design
    """
    
    def __init__(self, model_name: str = "esm"):
        """
        Initialize designer.
        
        Args:
            model_name: Model to use ('esm', 'proteinmpnn')
        """
        self.model_name = model_name
        self.model = None
        logger.info(f"ProteinDesigner initialized with {model_name}")
    
    def _load_esm(self):
        """Load ESM model for sequence design."""
        try:
            import torch
            import esm
            
            self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
            self.esm_model, self.esm_alphabet = esm.pretrained.esm2_t33_650M_UR50D()
            self.esm_model = self.esm_model.eval().to(self.device)
            self.batch_converter = self.esm_alphabet.get_batch_converter()
            
            logger.info("ESM model loaded")
            
        except ImportError:
            logger.error("ESM not available")
            raise
    
    def inverse_fold(
        self,
        structure_path: str,
        n_designs: int = 10,
        temperature: float = 1.0
    ) -> List[DesignedSequence]:
        """
        Design sequences for a given structure (inverse folding).
        
        Args:
            structure_path: Path to PDB structure
            n_designs: Number of sequences to design
            temperature: Sampling temperature
            
        Returns:
            List of designed sequences
        """
        logger.info(f"Inverse folding for {structure_path}")
        
        # Extract backbone coordinates
        coords = self._extract_backbone(structure_path)
        
        # Design sequences
        designs = []
        for i in range(n_designs):
            seq = self._sample_sequence(coords, temperature)
            score = self._score_sequence(seq, coords)
            
            designs.append(DesignedSequence(
                sequence=seq,
                score=score,
                properties={'recovery': 0.0},
                design_method='inverse_folding'
            ))
        
        # Sort by score
        designs.sort(key=lambda d: d.score, reverse=True)
        
        return designs
    
    def _extract_backbone(self, pdb_path: str) -> np.ndarray:
        """Extract backbone coordinates from PDB."""
        from Bio.PDB import PDBParser
        
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('protein', pdb_path)
        
        coords = []
        for model in structure:
            for chain in model:
                for residue in chain:
                    if 'CA' in residue:
                        coords.append(residue['CA'].get_coord())
        
        return np.array(coords)
    
    def _sample_sequence(self, coords: np.ndarray, temperature: float) -> str:
        """Sample sequence given backbone coordinates."""
        # Simplified - would use ProteinMPNN or similar
        amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
        
        # Use local structure to bias amino acid selection
        sequence = []
        for i in range(len(coords)):
            # Simple heuristic based on local density
            if i > 0 and i < len(coords) - 1:
                local_dist = np.linalg.norm(coords[i] - coords[i-1])
                
                if local_dist < 3.5:  # Helix-like
                    aa = np.random.choice(list('AELKMQ'))
                else:  # Coil
                    aa = np.random.choice(list(amino_acids))
            else:
                aa = np.random.choice(list(amino_acids))
            
            sequence.append(aa)
        
        return ''.join(sequence)
    
    def _score_sequence(self, sequence: str, coords: np.ndarray) -> float:
        """Score sequence-structure compatibility."""
        # Placeholder - would use ProteinMPNN log likelihood
        return np.random.uniform(0.5, 1.0)
    
    def optimize_sequence(
        self,
        sequence: str,
        objective: str = "stability",
        constraints: Optional[Dict[int, str]] = None,
        n_iterations: int = 100
    ) -> List[DesignedSequence]:
        """
        Optimize protein sequence.
        
        Args:
            sequence: Starting sequence
            objective: Optimization objective ('stability', 'expression', 'solubility')
            constraints: Dictionary of position -> required amino acid
            n_iterations: Number of optimization steps
            
        Returns:
            Optimization trajectory
        """
        if constraints is None:
            constraints = {}
        
        current = sequence
        trajectory = []
        best_score = self._evaluate_sequence(current, objective)
        
        trajectory.append(DesignedSequence(
            sequence=current,
            score=best_score,
            properties={},
            design_method='optimization'
        ))
        
        amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
        
        for i in range(n_iterations):
            # Select random position (respecting constraints)
            mutable_positions = [
                p for p in range(len(current)) 
                if p not in constraints
            ]
            
            if not mutable_positions:
                break
            
            pos = np.random.choice(mutable_positions)
            new_aa = np.random.choice(list(amino_acids))
            
            # Create mutant
            mutant = current[:pos] + new_aa + current[pos+1:]
            new_score = self._evaluate_sequence(mutant, objective)
            
            # Accept if better
            if new_score > best_score:
                current = mutant
                best_score = new_score
                
                trajectory.append(DesignedSequence(
                    sequence=current,
                    score=best_score,
                    properties={},
                    design_method='optimization'
                ))
        
        return trajectory
    
    def _evaluate_sequence(self, sequence: str, objective: str) -> float:
        """Evaluate sequence for objective."""
        if objective == "stability":
            # Favor hydrophobic core residues
            core_aas = 'AILV'
            score = sum(1 for aa in sequence if aa in core_aas) / len(sequence)
        elif objective == "expression":
            # Avoid rare codons
            rare_aas = 'CMW'
            score = 1 - sum(1 for aa in sequence if aa in rare_aas) / len(sequence)
        elif objective == "solubility":
            # Favor charged residues
            charged = 'DEKR'
            score = sum(1 for aa in sequence if aa in charged) / len(sequence)
        else:
            score = 0.5
        
        return score
    
    def design_functional_site(
        self,
        template_sequence: str,
        site_positions: List[int],
        target_function: str
    ) -> List[DesignedSequence]:
        """
        Design functional site in protein.
        
        Args:
            template_sequence: Template sequence
            site_positions: Positions to design
            target_function: Target function ('binding', 'catalytic', 'allosteric')
            
        Returns:
            Designed variants
        """
        logger.info(f"Designing {target_function} site at positions {site_positions}")
        
        # Function-specific amino acid preferences
        if target_function == "binding":
            preferred = 'YWFHKR'  # Aromatic and charged
        elif target_function == "catalytic":
            preferred = 'DEHCSK'  # Catalytic residues
        else:
            preferred = 'ACDEFGHIKLMNPQRSTVWY'
        
        designs = []
        
        for _ in range(100):
            seq = list(template_sequence)
            
            for pos in site_positions:
                if 0 <= pos < len(seq):
                    seq[pos] = np.random.choice(list(preferred))
            
            designed_seq = ''.join(seq)
            score = self._score_functional_site(designed_seq, site_positions, target_function)
            
            designs.append(DesignedSequence(
                sequence=designed_seq,
                score=score,
                properties={'site_positions': site_positions},
                design_method='functional_site_design'
            ))
        
        designs.sort(key=lambda d: d.score, reverse=True)
        return designs[:10]
    
    def _score_functional_site(
        self,
        sequence: str,
        positions: List[int],
        function: str
    ) -> float:
        """Score functional site design."""
        site_residues = [sequence[p] for p in positions if 0 <= p < len(sequence)]
        
        if function == "binding":
            # Aromatic content
            aromatic = sum(1 for aa in site_residues if aa in 'YWF')
            return aromatic / max(len(site_residues), 1)
        elif function == "catalytic":
            # Nucleophilic content
            nucleophilic = sum(1 for aa in site_residues if aa in 'CHSTY')
            return nucleophilic / max(len(site_residues), 1)
        
        return 0.5
    
    def get_sequence_embeddings(
        self,
        sequences: List[str]
    ) -> np.ndarray:
        """
        Get ESM embeddings for sequences.
        
        Args:
            sequences: List of sequences
            
        Returns:
            Embedding matrix
        """
        if self.model is None:
            self._load_esm()
        
        import torch
        
        data = [(f"seq_{i}", seq) for i, seq in enumerate(sequences)]
        batch_labels, batch_strs, batch_tokens = self.batch_converter(data)
        batch_tokens = batch_tokens.to(self.device)
        
        with torch.no_grad():
            results = self.esm_model(batch_tokens, repr_layers=[33])
        
        embeddings = results["representations"][33]
        
        # Mean pooling over sequence length
        sequence_embeddings = embeddings.mean(dim=1).cpu().numpy()
        
        return sequence_embeddings

