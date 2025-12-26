"""Tests for drug design module."""

import pytest


class TestMolecularPropertyCalculator:
    """Test molecular property calculations."""
    
    def test_calculate_aspirin(self):
        """Test properties for aspirin."""
        from src.drug_design import MolecularPropertyCalculator
        
        calc = MolecularPropertyCalculator()
        props = calc.calculate("CC(=O)Oc1ccccc1C(=O)O")
        
        assert props is not None
        assert 170 < props.molecular_weight < 190
        assert props.hbd >= 0
        assert props.hba >= 0
        assert 0 <= props.qed <= 1
    
    def test_invalid_smiles(self):
        """Test handling of invalid SMILES."""
        from src.drug_design import MolecularPropertyCalculator
        
        calc = MolecularPropertyCalculator()
        props = calc.calculate("invalid_smiles")
        
        assert props is None
    
    def test_lipinski_pass(self):
        """Test Lipinski rule of five."""
        from src.drug_design import MolecularPropertyCalculator
        
        calc = MolecularPropertyCalculator()
        # Small drug-like molecule
        props = calc.calculate("CC(=O)Nc1ccc(O)cc1")  # Paracetamol
        
        assert props is not None
        assert calc.is_drug_like(props)


class TestVirtualScreener:
    """Test virtual screening."""
    
    def test_similarity_screen(self):
        """Test similarity-based screening."""
        from src.drug_design import VirtualScreener
        
        screener = VirtualScreener()
        
        query = "CC(=O)Oc1ccccc1C(=O)O"
        library = [
            "CC(=O)Oc1ccccc1C(=O)O",
            "c1ccccc1",
            "CCCCCCCC",
        ]
        
        hits = screener.similarity_screen(query, library, threshold=0.3)
        
        assert len(hits) > 0
        assert hits[0].smiles == query  # Exact match should be first
        assert hits[0].score == 1.0


class TestADMETPredictor:
    """Test ADMET predictions."""
    
    def test_predict_basic(self):
        """Test basic ADMET prediction."""
        from src.drug_design import ADMETPredictor
        
        predictor = ADMETPredictor()
        profile = predictor.predict("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
        
        assert profile is not None
        assert profile.caco2_permeability is not None
        assert profile.hia is not None
        assert 0 <= profile.bioavailability <= 100


class TestMoleculeGenerator:
    """Test molecule generation."""
    
    def test_generate_from_scaffold(self):
        """Test scaffold-based generation."""
        from src.drug_design import MoleculeGenerator
        
        generator = MoleculeGenerator()
        
        generated = generator.generate_from_scaffold(
            "c1ccc2[nH]ccc2c1",
            n_molecules=5
        )
        
        assert len(generated) > 0
        for mol in generated:
            assert mol.smiles
            assert 0 <= mol.score <= 1

