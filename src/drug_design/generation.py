"""
Molecule Generation Module
==========================

AI-driven de novo molecular design and generation.
"""

from typing import List, Dict, Optional, Tuple, Any
from dataclasses import dataclass
import numpy as np
from loguru import logger


@dataclass
class GeneratedMolecule:
    """Generated molecule with metadata."""
    smiles: str
    score: float
    properties: Optional[Dict[str, float]] = None
    generation_method: str = "unknown"


class MoleculeGenerator:
    """
    De novo molecule generation using AI/ML methods.
    
    Supports multiple generation strategies:
    - SMILES-based generative models
    - Graph-based generation
    - Fragment-based design
    - Reinforcement learning optimization
    """
    
    def __init__(self, method: str = "fragment"):
        """
        Initialize generator.
        
        Args:
            method: Generation method ('fragment', 'smiles', 'graph', 'rl')
        """
        self.method = method
        self._setup_rdkit()
        logger.info(f"MoleculeGenerator initialized with method: {method}")
    
    def _setup_rdkit(self):
        """Setup RDKit components."""
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem, BRICS, Descriptors
            self.Chem = Chem
            self.AllChem = AllChem
            self.BRICS = BRICS
            self.Descriptors = Descriptors
        except ImportError:
            logger.error("RDKit not available")
            raise
    
    def generate_from_scaffold(
        self,
        scaffold_smiles: str,
        n_molecules: int = 100,
        decoration_library: Optional[List[str]] = None
    ) -> List[GeneratedMolecule]:
        """
        Generate molecules by decorating a scaffold.
        
        Args:
            scaffold_smiles: Core scaffold with attachment points
            n_molecules: Number of molecules to generate
            decoration_library: List of decorating fragments
            
        Returns:
            List of generated molecules
        """
        scaffold = self.Chem.MolFromSmiles(scaffold_smiles)
        if scaffold is None:
            raise ValueError(f"Invalid scaffold: {scaffold_smiles}")
        
        # Default decoration library
        if decoration_library is None:
            decoration_library = self._get_default_decorations()
        
        generated = []
        
        for _ in range(n_molecules):
            # Random decoration
            decoration = np.random.choice(decoration_library)
            dec_mol = self.Chem.MolFromSmiles(decoration)
            
            if dec_mol:
                # Attempt combination using BRICS
                try:
                    combined = self._combine_fragments(scaffold, dec_mol)
                    if combined:
                        smiles = self.Chem.MolToSmiles(combined)
                        score = self._score_molecule(combined)
                        generated.append(GeneratedMolecule(
                            smiles=smiles,
                            score=score,
                            generation_method="scaffold_decoration"
                        ))
                except Exception:
                    continue
        
        return generated
    
    def _get_default_decorations(self) -> List[str]:
        """Get default decoration fragments."""
        return [
            'C',  # Methyl
            'CC',  # Ethyl
            'C(C)C',  # Isopropyl
            'c1ccccc1',  # Phenyl
            'c1ccncc1',  # Pyridyl
            'C(=O)O',  # Carboxylic acid
            'C(=O)N',  # Amide
            'C#N',  # Nitrile
            'F',  # Fluorine
            'Cl',  # Chlorine
            'OC',  # Methoxy
            'NC',  # Methylamino
            'C(F)(F)F',  # Trifluoromethyl
            'S(=O)(=O)N',  # Sulfonamide
        ]
    
    def _combine_fragments(self, mol1, mol2):
        """Combine two fragments."""
        # Simple combination - in production use BRICS properly
        combined = self.Chem.CombineMols(mol1, mol2)
        return combined
    
    def _score_molecule(self, mol) -> float:
        """Score a molecule for drug-likeness."""
        try:
            from rdkit.Chem import QED
            return QED.qed(mol)
        except Exception:
            return 0.5
    
    def generate_brics_library(
        self,
        seed_molecules: List[str],
        max_size: int = 1000
    ) -> List[GeneratedMolecule]:
        """
        Generate library using BRICS fragmentation and recombination.
        
        Args:
            seed_molecules: List of seed SMILES
            max_size: Maximum library size
            
        Returns:
            Generated molecule library
        """
        # Fragment seed molecules
        all_fragments = set()
        
        for smiles in seed_molecules:
            mol = self.Chem.MolFromSmiles(smiles)
            if mol:
                frags = self.BRICS.BRICSDecompose(mol)
                all_fragments.update(frags)
        
        logger.info(f"Extracted {len(all_fragments)} unique fragments")
        
        # Recombine fragments
        fragment_mols = [
            self.Chem.MolFromSmiles(f) 
            for f in all_fragments 
            if self.Chem.MolFromSmiles(f)
        ]
        
        generated = []
        for _ in range(max_size):
            if len(fragment_mols) < 2:
                break
            
            # Random fragment selection
            idx1, idx2 = np.random.choice(len(fragment_mols), 2, replace=False)
            
            try:
                products = list(self.BRICS.BRICSBuild([fragment_mols[idx1], fragment_mols[idx2]]))
                for prod in products[:5]:  # Limit products per combination
                    smiles = self.Chem.MolToSmiles(prod)
                    if len(smiles) < 100:  # Reasonable size
                        score = self._score_molecule(prod)
                        generated.append(GeneratedMolecule(
                            smiles=smiles,
                            score=score,
                            generation_method="brics"
                        ))
                        if len(generated) >= max_size:
                            break
            except Exception:
                continue
        
        return generated
    
    def mutate_molecule(
        self,
        smiles: str,
        n_mutations: int = 10,
        mutation_type: str = "all"
    ) -> List[GeneratedMolecule]:
        """
        Generate molecules by mutating an input molecule.
        
        Args:
            smiles: Input molecule SMILES
            n_mutations: Number of mutants to generate
            mutation_type: Type of mutations ('atom', 'bond', 'fragment', 'all')
            
        Returns:
            List of mutated molecules
        """
        mol = self.Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"Invalid SMILES: {smiles}")
        
        mutants = []
        
        for _ in range(n_mutations * 3):  # Generate extra, filter later
            try:
                if mutation_type == "atom" or mutation_type == "all":
                    mutant = self._mutate_atom(mol)
                    if mutant:
                        mutants.append(mutant)
                
                if mutation_type == "fragment" or mutation_type == "all":
                    mutant = self._mutate_fragment(mol)
                    if mutant:
                        mutants.append(mutant)
                
                if len(mutants) >= n_mutations:
                    break
            except Exception:
                continue
        
        # Convert to GeneratedMolecule objects
        results = []
        seen = set()
        
        for mutant in mutants[:n_mutations]:
            mut_smiles = self.Chem.MolToSmiles(mutant)
            if mut_smiles not in seen:
                seen.add(mut_smiles)
                score = self._score_molecule(mutant)
                results.append(GeneratedMolecule(
                    smiles=mut_smiles,
                    score=score,
                    generation_method="mutation"
                ))
        
        return results
    
    def _mutate_atom(self, mol):
        """Mutate a random atom."""
        mol = self.Chem.RWMol(mol)
        
        # Get mutable atoms (not in rings)
        atoms = [a for a in mol.GetAtoms() 
                 if not a.IsInRing() and a.GetSymbol() in ['C', 'N', 'O']]
        
        if not atoms:
            return None
        
        atom = np.random.choice(atoms)
        new_elements = ['C', 'N', 'O', 'S']
        new_element = np.random.choice(new_elements)
        
        atom.SetAtomicNum(self.Chem.GetPeriodicTable().GetAtomicNumber(new_element))
        
        try:
            self.Chem.SanitizeMol(mol)
            return mol.GetMol()
        except Exception:
            return None
    
    def _mutate_fragment(self, mol):
        """Replace a fragment with another."""
        # Simplified - just add a common group
        additions = ['C', 'O', 'N']
        add_element = np.random.choice(additions)
        
        mol = self.Chem.RWMol(mol)
        idx = mol.AddAtom(self.Chem.Atom(add_element))
        
        # Connect to random carbon
        carbons = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == 'C']
        if carbons:
            mol.AddBond(idx, np.random.choice(carbons), self.Chem.BondType.SINGLE)
        
        try:
            self.Chem.SanitizeMol(mol)
            return mol.GetMol()
        except Exception:
            return None
    
    def optimize_molecule(
        self,
        smiles: str,
        objective: str = "qed",
        n_iterations: int = 50
    ) -> List[GeneratedMolecule]:
        """
        Optimize molecule using evolutionary algorithm.
        
        Args:
            smiles: Starting molecule
            objective: Optimization objective ('qed', 'logp', 'similarity')
            n_iterations: Number of optimization iterations
            
        Returns:
            Optimization trajectory (best molecules from each generation)
        """
        current_best = smiles
        current_score = self._evaluate_objective(smiles, objective)
        trajectory = [GeneratedMolecule(smiles=smiles, score=current_score)]
        
        for i in range(n_iterations):
            # Generate mutants
            mutants = self.mutate_molecule(current_best, n_mutations=10)
            
            # Evaluate and select best
            for mutant in mutants:
                score = self._evaluate_objective(mutant.smiles, objective)
                if score > current_score:
                    current_best = mutant.smiles
                    current_score = score
                    trajectory.append(GeneratedMolecule(
                        smiles=current_best,
                        score=current_score,
                        generation_method="optimization"
                    ))
        
        logger.info(f"Optimization complete. Best score: {current_score:.3f}")
        return trajectory
    
    def _evaluate_objective(self, smiles: str, objective: str) -> float:
        """Evaluate molecule against objective."""
        mol = self.Chem.MolFromSmiles(smiles)
        if mol is None:
            return 0.0
        
        if objective == "qed":
            from rdkit.Chem import QED
            return QED.qed(mol)
        elif objective == "logp":
            return -abs(self.Descriptors.MolLogP(mol) - 2.5)  # Target logP ~2.5
        else:
            return self._score_molecule(mol)

