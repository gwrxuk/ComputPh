"""
Protein Structure Prediction
============================

Tools for predicting protein 3D structure from sequence.
"""

from typing import Optional, Dict, Any, Tuple
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from loguru import logger


@dataclass
class StructurePrediction:
    """Container for structure prediction results."""
    sequence: str
    pdb_string: str
    plddt_scores: np.ndarray
    mean_plddt: float
    predicted_aligned_error: Optional[np.ndarray] = None
    output_path: Optional[str] = None


class ProteinStructurePredictor:
    """
    Protein structure prediction using ESMFold and other methods.
    
    Supports:
    - ESMFold (Meta's protein language model)
    - Integration with AlphaFold
    - Confidence scoring
    """
    
    def __init__(self, model_name: str = "esmfold"):
        """
        Initialize predictor.
        
        Args:
            model_name: Model to use ('esmfold', 'alphafold')
        """
        self.model_name = model_name
        self.model = None
        self.device = None
        logger.info(f"ProteinStructurePredictor initialized with {model_name}")
    
    def _load_esmfold(self):
        """Load ESMFold model."""
        try:
            import torch
            import esm
            
            self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
            logger.info(f"Loading ESMFold on {self.device}")
            
            self.model = esm.pretrained.esmfold_v1()
            self.model = self.model.eval().to(self.device)
            
            # Optimize for inference
            if self.device.type == "cuda":
                self.model = self.model.half()
            
            logger.info("ESMFold model loaded successfully")
            
        except ImportError as e:
            logger.error(f"Failed to import ESMFold dependencies: {e}")
            raise
    
    def predict(
        self,
        sequence: str,
        output_path: Optional[str] = None,
        num_recycles: int = 3
    ) -> StructurePrediction:
        """
        Predict protein structure from sequence.
        
        Args:
            sequence: Amino acid sequence
            output_path: Optional path to save PDB file
            num_recycles: Number of recycling iterations
            
        Returns:
            StructurePrediction object with results
        """
        import torch
        
        # Load model if not already loaded
        if self.model is None:
            self._load_esmfold()
        
        # Clean sequence
        sequence = sequence.upper().replace(" ", "").replace("\n", "")
        
        logger.info(f"Predicting structure for sequence of length {len(sequence)}")
        
        with torch.no_grad():
            output = self.model.infer_pdb(sequence)
        
        # Extract pLDDT scores from B-factors in PDB
        plddt_scores = self._extract_plddt(output)
        mean_plddt = plddt_scores.mean()
        
        # Save if requested
        if output_path:
            Path(output_path).write_text(output)
            logger.info(f"Structure saved to {output_path}")
        
        return StructurePrediction(
            sequence=sequence,
            pdb_string=output,
            plddt_scores=plddt_scores,
            mean_plddt=mean_plddt,
            output_path=output_path
        )
    
    def _extract_plddt(self, pdb_string: str) -> np.ndarray:
        """Extract pLDDT scores from PDB B-factors."""
        plddt = []
        for line in pdb_string.split('\n'):
            if line.startswith('ATOM') and ' CA ' in line:
                # B-factor is in columns 60-66
                try:
                    b_factor = float(line[60:66])
                    plddt.append(b_factor)
                except ValueError:
                    continue
        return np.array(plddt)
    
    def predict_multimer(
        self,
        sequences: list,
        output_path: Optional[str] = None
    ) -> StructurePrediction:
        """
        Predict structure of protein complex.
        
        Args:
            sequences: List of chain sequences
            output_path: Optional output path
            
        Returns:
            StructurePrediction for the complex
        """
        # Join sequences with chain break character
        combined = ":".join(sequences)
        return self.predict(combined, output_path)
    
    def batch_predict(
        self,
        sequences: list,
        output_dir: Optional[str] = None
    ) -> list:
        """
        Predict structures for multiple sequences.
        
        Args:
            sequences: List of sequences
            output_dir: Directory for output files
            
        Returns:
            List of StructurePrediction objects
        """
        if output_dir:
            Path(output_dir).mkdir(parents=True, exist_ok=True)
        
        results = []
        for i, seq in enumerate(sequences):
            output_path = None
            if output_dir:
                output_path = f"{output_dir}/structure_{i}.pdb"
            
            try:
                result = self.predict(seq, output_path)
                results.append(result)
            except Exception as e:
                logger.error(f"Failed to predict sequence {i}: {e}")
                results.append(None)
        
        return results
    
    def assess_confidence(
        self,
        prediction: StructurePrediction
    ) -> Dict[str, Any]:
        """
        Assess prediction confidence.
        
        Args:
            prediction: StructurePrediction to assess
            
        Returns:
            Dictionary with confidence metrics
        """
        plddt = prediction.plddt_scores
        
        # Confidence categories
        very_high = (plddt > 90).mean() * 100
        confident = (plddt > 70).mean() * 100
        low = (plddt < 50).mean() * 100
        
        # Find disordered regions
        disordered = []
        in_disorder = False
        start = 0
        
        for i, score in enumerate(plddt):
            if score < 50 and not in_disorder:
                in_disorder = True
                start = i
            elif score >= 50 and in_disorder:
                in_disorder = False
                if i - start >= 5:  # At least 5 residues
                    disordered.append((start, i-1))
        
        return {
            "mean_plddt": prediction.mean_plddt,
            "pct_very_high_confidence": very_high,
            "pct_confident": confident,
            "pct_low_confidence": low,
            "disordered_regions": disordered,
            "overall_quality": "high" if prediction.mean_plddt > 80 else 
                              "medium" if prediction.mean_plddt > 60 else "low"
        }


class AlphaFoldRunner:
    """
    Interface to run AlphaFold for structure prediction.
    
    Requires AlphaFold to be installed separately.
    """
    
    def __init__(
        self,
        data_dir: str = "/data/alphafold",
        output_dir: str = "./alphafold_output"
    ):
        """
        Initialize AlphaFold runner.
        
        Args:
            data_dir: Path to AlphaFold databases
            output_dir: Output directory for results
        """
        self.data_dir = Path(data_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
    
    def run(
        self,
        fasta_path: str,
        model_preset: str = "monomer",
        max_template_date: str = "2024-01-01"
    ) -> str:
        """
        Run AlphaFold prediction.
        
        Args:
            fasta_path: Path to FASTA file
            model_preset: 'monomer' or 'multimer'
            max_template_date: Maximum template date
            
        Returns:
            Path to output directory
        """
        import subprocess
        
        cmd = [
            "python", "run_alphafold.py",
            f"--fasta_paths={fasta_path}",
            f"--output_dir={self.output_dir}",
            f"--data_dir={self.data_dir}",
            f"--model_preset={model_preset}",
            f"--max_template_date={max_template_date}"
        ]
        
        logger.info(f"Running AlphaFold: {' '.join(cmd)}")
        
        result = subprocess.run(cmd, capture_output=True, text=True)
        
        if result.returncode != 0:
            logger.error(f"AlphaFold failed: {result.stderr}")
            raise RuntimeError("AlphaFold prediction failed")
        
        return str(self.output_dir)

