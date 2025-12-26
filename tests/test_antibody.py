"""Tests for antibody engineering module."""

import pytest


class TestAntibodyAnalyzer:
    """Test antibody sequence analysis."""
    
    @pytest.fixture
    def sample_sequences(self):
        """Sample antibody sequences."""
        return {
            'heavy': "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS",
            'light': "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"
        }
    
    def test_analyze_antibody(self, sample_sequences):
        """Test antibody analysis."""
        from src.antibody_engineering import AntibodyAnalyzer
        
        analyzer = AntibodyAnalyzer()
        result = analyzer.analyze(
            sample_sequences['heavy'],
            sample_sequences['light']
        )
        
        assert result is not None
        assert result.heavy_chain == sample_sequences['heavy']
        assert result.light_chain == sample_sequences['light']


class TestCDRDesigner:
    """Test CDR design."""
    
    def test_generate_variants(self):
        """Test CDR variant generation."""
        from src.antibody_engineering import CDRDesigner
        
        designer = CDRDesigner()
        cdr_seq = "SRWGGDGFYAMDY"
        
        variants = designer.generate_variants(cdr_seq, "H3", n_variants=10)
        
        assert len(variants) <= 10
        for v in variants:
            assert v.cdr_name == "H3"
            assert v.original_sequence == cdr_seq
    
    def test_check_liabilities(self):
        """Test liability detection."""
        from src.antibody_engineering import CDRDesigner
        
        designer = CDRDesigner()
        
        # Sequence with known liabilities
        seq_with_ng = "AAARNGBBB"
        liabilities = designer.check_liabilities(seq_with_ng)
        
        deamidation = [l for l in liabilities if l['type'] == 'Deamidation']
        assert len(deamidation) > 0


class TestDevelopabilityAssessor:
    """Test developability assessment."""
    
    def test_assess_basic(self):
        """Test basic developability assessment."""
        from src.antibody_engineering import DevelopabilityAssessor
        
        assessor = DevelopabilityAssessor()
        
        heavy = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIH"
        light = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVA"
        
        profile = assessor.assess(heavy, light)
        
        assert profile is not None
        assert 0 <= profile.aggregation_propensity <= 1
        assert 0 <= profile.viscosity_score <= 1
        assert profile.overall_developability in ['low_risk', 'medium_risk', 'high_risk']

