"""
Antibody Analysis Module
========================

Tools for antibody sequence analysis and annotation.
"""

from typing import Dict, List, Optional, Tuple, Any
from dataclasses import dataclass, field
from loguru import logger


@dataclass
class CDRRegion:
    """CDR region information."""
    name: str  # e.g., 'H1', 'H2', 'H3', 'L1', 'L2', 'L3'
    sequence: str
    start: int
    end: int
    numbering_scheme: str = "imgt"


@dataclass
class AntibodySequence:
    """Annotated antibody sequence."""
    heavy_chain: str
    light_chain: Optional[str] = None
    vh_sequence: Optional[str] = None
    vl_sequence: Optional[str] = None
    cdrs: Dict[str, CDRRegion] = field(default_factory=dict)
    species: Optional[str] = None
    isotype: Optional[str] = None
    chain_type: Optional[str] = None  # kappa or lambda


class AntibodyAnalyzer:
    """
    Analyze antibody sequences.
    
    Features:
    - Antibody numbering (IMGT, Kabat, Chothia)
    - CDR identification
    - V/D/J gene identification
    - Species and isotype detection
    """
    
    def __init__(self, numbering_scheme: str = "imgt"):
        """
        Initialize analyzer.
        
        Args:
            numbering_scheme: Numbering scheme ('imgt', 'kabat', 'chothia')
        """
        self.numbering_scheme = numbering_scheme
        self._setup_anarci()
        logger.info(f"AntibodyAnalyzer initialized with {numbering_scheme} numbering")
    
    def _setup_anarci(self):
        """Setup ANARCI for antibody numbering."""
        try:
            from abnumber import Chain
            self.Chain = Chain
            self._has_abnumber = True
        except ImportError:
            logger.warning("abnumber not available. Limited functionality.")
            self._has_abnumber = False
    
    def analyze(
        self,
        heavy_chain: str,
        light_chain: Optional[str] = None
    ) -> AntibodySequence:
        """
        Analyze antibody sequence.
        
        Args:
            heavy_chain: Heavy chain sequence
            light_chain: Optional light chain sequence
            
        Returns:
            AntibodySequence with annotations
        """
        result = AntibodySequence(
            heavy_chain=heavy_chain,
            light_chain=light_chain
        )
        
        if self._has_abnumber:
            # Analyze heavy chain
            try:
                h_chain = self.Chain(heavy_chain, scheme=self.numbering_scheme)
                result.vh_sequence = str(h_chain)
                
                # Extract CDRs
                result.cdrs['H1'] = CDRRegion(
                    name='H1',
                    sequence=h_chain.cdr1_seq,
                    start=h_chain.cdr1_start,
                    end=h_chain.cdr1_end,
                    numbering_scheme=self.numbering_scheme
                )
                result.cdrs['H2'] = CDRRegion(
                    name='H2',
                    sequence=h_chain.cdr2_seq,
                    start=h_chain.cdr2_start,
                    end=h_chain.cdr2_end,
                    numbering_scheme=self.numbering_scheme
                )
                result.cdrs['H3'] = CDRRegion(
                    name='H3',
                    sequence=h_chain.cdr3_seq,
                    start=h_chain.cdr3_start,
                    end=h_chain.cdr3_end,
                    numbering_scheme=self.numbering_scheme
                )
                
            except Exception as e:
                logger.warning(f"Heavy chain analysis failed: {e}")
            
            # Analyze light chain
            if light_chain:
                try:
                    l_chain = self.Chain(light_chain, scheme=self.numbering_scheme)
                    result.vl_sequence = str(l_chain)
                    result.chain_type = l_chain.chain_type
                    
                    result.cdrs['L1'] = CDRRegion(
                        name='L1',
                        sequence=l_chain.cdr1_seq,
                        start=l_chain.cdr1_start,
                        end=l_chain.cdr1_end,
                        numbering_scheme=self.numbering_scheme
                    )
                    result.cdrs['L2'] = CDRRegion(
                        name='L2',
                        sequence=l_chain.cdr2_seq,
                        start=l_chain.cdr2_start,
                        end=l_chain.cdr2_end,
                        numbering_scheme=self.numbering_scheme
                    )
                    result.cdrs['L3'] = CDRRegion(
                        name='L3',
                        sequence=l_chain.cdr3_seq,
                        start=l_chain.cdr3_start,
                        end=l_chain.cdr3_end,
                        numbering_scheme=self.numbering_scheme
                    )
                    
                except Exception as e:
                    logger.warning(f"Light chain analysis failed: {e}")
        
        return result
    
    def get_cdr_sequences(
        self,
        antibody: AntibodySequence
    ) -> Dict[str, str]:
        """
        Get CDR sequences from analyzed antibody.
        
        Args:
            antibody: Analyzed antibody sequence
            
        Returns:
            Dictionary mapping CDR names to sequences
        """
        return {name: cdr.sequence for name, cdr in antibody.cdrs.items()}
    
    def calculate_sequence_identity(
        self,
        seq1: str,
        seq2: str
    ) -> float:
        """
        Calculate sequence identity between two sequences.
        
        Args:
            seq1: First sequence
            seq2: Second sequence
            
        Returns:
            Sequence identity (0-100%)
        """
        from Bio import pairwise2
        
        alignments = pairwise2.align.globalxx(seq1, seq2)
        if not alignments:
            return 0.0
        
        best = alignments[0]
        aligned_seq1, aligned_seq2 = best[0], best[1]
        
        matches = sum(a == b for a, b in zip(aligned_seq1, aligned_seq2) if a != '-')
        return matches / max(len(seq1), len(seq2)) * 100
    
    def identify_germline(
        self,
        sequence: str,
        chain_type: str = "heavy"
    ) -> Dict[str, str]:
        """
        Identify closest germline genes.
        
        Args:
            sequence: Antibody sequence
            chain_type: 'heavy' or 'light'
            
        Returns:
            Dictionary with V, D (if heavy), J gene assignments
        """
        # Placeholder - would use IMGT database or ANARCI
        logger.info(f"Identifying germline for {chain_type} chain")
        
        if chain_type == "heavy":
            return {
                "V": "IGHV3-23*01",
                "D": "IGHD3-10*01", 
                "J": "IGHJ4*02"
            }
        else:
            return {
                "V": "IGKV1-39*01",
                "J": "IGKJ2*01"
            }
    
    def predict_structure(
        self,
        heavy_chain: str,
        light_chain: Optional[str] = None,
        output_path: Optional[str] = None
    ) -> str:
        """
        Predict antibody 3D structure.
        
        Args:
            heavy_chain: Heavy chain sequence
            light_chain: Light chain sequence
            output_path: Output PDB path
            
        Returns:
            Path to predicted structure
        """
        try:
            # Try ImmuneBuilder if available
            from ImmuneBuilder import ABodyBuilder2
            
            predictor = ABodyBuilder2()
            
            if light_chain:
                structure = predictor.predict({
                    'H': heavy_chain,
                    'L': light_chain
                })
            else:
                structure = predictor.predict({'H': heavy_chain})
            
            if output_path is None:
                output_path = "antibody_structure.pdb"
            
            structure.save(output_path)
            logger.info(f"Structure saved to {output_path}")
            return output_path
            
        except ImportError:
            logger.warning("ImmuneBuilder not available")
            # Fall back to ESMFold
            from ..structure_biology.structure_prediction import ProteinStructurePredictor
            
            predictor = ProteinStructurePredictor()
            if light_chain:
                result = predictor.predict_multimer([heavy_chain, light_chain], output_path)
            else:
                result = predictor.predict(heavy_chain, output_path)
            
            return result.output_path


class AntibodyPairAnalyzer:
    """Analyze antibody-antigen pairs."""
    
    def __init__(self):
        """Initialize pair analyzer."""
        self.analyzer = AntibodyAnalyzer()
    
    def analyze_interface(
        self,
        complex_pdb: str
    ) -> Dict[str, Any]:
        """
        Analyze antibody-antigen interface.
        
        Args:
            complex_pdb: Path to complex structure
            
        Returns:
            Interface analysis results
        """
        from Bio.PDB import PDBParser, NeighborSearch
        
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('complex', complex_pdb)
        
        # Get all atoms
        atoms = list(structure.get_atoms())
        ns = NeighborSearch(atoms)
        
        # Find interface contacts (atoms within 5 Angstroms)
        contacts = []
        for atom in atoms:
            neighbors = ns.search(atom.coord, 5.0)
            for neighbor in neighbors:
                if atom.parent.parent != neighbor.parent.parent:  # Different chains
                    contacts.append((atom, neighbor))
        
        return {
            "n_contacts": len(contacts),
            "interface_residues": len(set(a.parent for a, _ in contacts))
        }
    
    def calculate_binding_energy(
        self,
        complex_pdb: str
    ) -> float:
        """
        Estimate binding energy using Rosetta or similar.
        
        Args:
            complex_pdb: Path to complex structure
            
        Returns:
            Estimated binding energy (kcal/mol)
        """
        # Placeholder - would use Rosetta InterfaceAnalyzer
        logger.info("Calculating binding energy (placeholder)")
        return -10.5  # Placeholder value

