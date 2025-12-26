"""
Antibody Developability Assessment
==================================

Tools for assessing antibody developability properties.
"""

from typing import Dict, List, Optional, Any
from dataclasses import dataclass
from loguru import logger


@dataclass
class DevelopabilityProfile:
    """Developability assessment results."""
    sequence_liabilities: List[Dict[str, Any]]
    aggregation_propensity: float
    viscosity_score: float
    expression_score: float
    solubility_score: float
    thermal_stability: float
    overall_developability: str  # 'low_risk', 'medium_risk', 'high_risk'
    recommendations: List[str]


class DevelopabilityAssessor:
    """
    Assess antibody developability.
    
    Evaluates:
    - Sequence liabilities
    - Aggregation propensity
    - Viscosity
    - Expression
    - Stability
    """
    
    def __init__(self):
        """Initialize assessor."""
        logger.info("DevelopabilityAssessor initialized")
    
    def assess(
        self,
        heavy_chain: str,
        light_chain: str
    ) -> DevelopabilityProfile:
        """
        Full developability assessment.
        
        Args:
            heavy_chain: Heavy chain sequence
            light_chain: Light chain sequence
            
        Returns:
            DevelopabilityProfile with all assessments
        """
        full_sequence = heavy_chain + light_chain
        
        # Check sequence liabilities
        liabilities = self._check_liabilities(full_sequence)
        
        # Calculate scores
        aggregation = self._predict_aggregation(heavy_chain, light_chain)
        viscosity = self._predict_viscosity(heavy_chain, light_chain)
        expression = self._predict_expression(heavy_chain, light_chain)
        solubility = self._predict_solubility(heavy_chain, light_chain)
        stability = self._predict_stability(heavy_chain, light_chain)
        
        # Determine overall risk
        risk_scores = [aggregation, viscosity, 1-expression, 1-solubility, 1-stability]
        avg_risk = sum(risk_scores) / len(risk_scores)
        
        if avg_risk < 0.3:
            overall = 'low_risk'
        elif avg_risk < 0.6:
            overall = 'medium_risk'
        else:
            overall = 'high_risk'
        
        # Generate recommendations
        recommendations = self._generate_recommendations(
            liabilities, aggregation, viscosity, expression, solubility, stability
        )
        
        return DevelopabilityProfile(
            sequence_liabilities=liabilities,
            aggregation_propensity=aggregation,
            viscosity_score=viscosity,
            expression_score=expression,
            solubility_score=solubility,
            thermal_stability=stability,
            overall_developability=overall,
            recommendations=recommendations
        )
    
    def _check_liabilities(self, sequence: str) -> List[Dict[str, Any]]:
        """Check for sequence liabilities."""
        liabilities = []
        
        # Deamidation (NG, NS, NT, NH, ND)
        deamidation_motifs = ['NG', 'NS', 'NT', 'NH']
        for motif in deamidation_motifs:
            pos = 0
            while (pos := sequence.find(motif, pos)) != -1:
                liabilities.append({
                    'type': 'Deamidation',
                    'motif': motif,
                    'position': pos + 1,
                    'severity': 'high' if motif == 'NG' else 'medium'
                })
                pos += 1
        
        # Isomerization (DG, DS, DT)
        isomerization_motifs = ['DG', 'DS', 'DT']
        for motif in isomerization_motifs:
            pos = 0
            while (pos := sequence.find(motif, pos)) != -1:
                liabilities.append({
                    'type': 'Isomerization',
                    'motif': motif,
                    'position': pos + 1,
                    'severity': 'high' if motif == 'DG' else 'medium'
                })
                pos += 1
        
        # Oxidation (M, W)
        for i, aa in enumerate(sequence):
            if aa == 'M':
                liabilities.append({
                    'type': 'Oxidation',
                    'motif': 'M',
                    'position': i + 1,
                    'severity': 'medium'
                })
            elif aa == 'W':
                liabilities.append({
                    'type': 'Oxidation',
                    'motif': 'W',
                    'position': i + 1,
                    'severity': 'low'
                })
        
        # N-glycosylation (N-X-S/T where X is not P)
        for i in range(len(sequence) - 2):
            if sequence[i] == 'N' and sequence[i+1] != 'P' and sequence[i+2] in 'ST':
                liabilities.append({
                    'type': 'N-glycosylation',
                    'motif': sequence[i:i+3],
                    'position': i + 1,
                    'severity': 'high'
                })
        
        # Free cysteines
        cys_count = sequence.count('C')
        if cys_count % 2 != 0:
            liabilities.append({
                'type': 'Unpaired_cysteine',
                'motif': 'C',
                'position': 'multiple',
                'severity': 'high'
            })
        
        # Clipping sites (DP)
        pos = 0
        while (pos := sequence.find('DP', pos)) != -1:
            liabilities.append({
                'type': 'Clipping',
                'motif': 'DP',
                'position': pos + 1,
                'severity': 'medium'
            })
            pos += 1
        
        return liabilities
    
    def _predict_aggregation(self, vh: str, vl: str) -> float:
        """Predict aggregation propensity (0-1 scale)."""
        # Aggregation-prone residues
        agg_residues = {'V': 0.1, 'I': 0.1, 'L': 0.1, 'F': 0.15, 'Y': 0.1, 'W': 0.15}
        
        full_seq = vh + vl
        agg_score = sum(agg_residues.get(aa, 0) for aa in full_seq) / len(full_seq)
        
        # Normalize to 0-1
        return min(agg_score * 5, 1.0)
    
    def _predict_viscosity(self, vh: str, vl: str) -> float:
        """Predict high concentration viscosity (0-1 scale)."""
        # Based on charge distribution and hydrophobicity
        full_seq = vh + vl
        
        # Count charged residues
        positive = sum(1 for aa in full_seq if aa in 'RKH')
        negative = sum(1 for aa in full_seq if aa in 'DE')
        
        # Net charge per residue
        net_charge = abs(positive - negative) / len(full_seq)
        
        # High charge patches correlate with viscosity
        return min(net_charge * 10, 1.0)
    
    def _predict_expression(self, vh: str, vl: str) -> float:
        """Predict expression level (0-1 scale)."""
        full_seq = vh + vl
        
        # Factors affecting expression
        # 1. Rare codons (using amino acid proxies)
        rare_aas = {'C': 0.1, 'W': 0.1, 'M': 0.05}
        rare_penalty = sum(rare_aas.get(aa, 0) for aa in full_seq) / len(full_seq)
        
        # 2. Sequence complexity
        unique_aas = len(set(full_seq))
        complexity_score = unique_aas / 20  # More diverse = better
        
        expression = complexity_score * (1 - rare_penalty * 5)
        return max(0, min(expression, 1.0))
    
    def _predict_solubility(self, vh: str, vl: str) -> float:
        """Predict solubility (0-1 scale)."""
        full_seq = vh + vl
        
        # Charged and polar residues improve solubility
        soluble_aas = {'K': 0.1, 'R': 0.1, 'D': 0.1, 'E': 0.1, 
                       'S': 0.05, 'T': 0.05, 'N': 0.05, 'Q': 0.05}
        
        soluble_score = sum(soluble_aas.get(aa, 0) for aa in full_seq) / len(full_seq)
        
        # Hydrophobic residues reduce solubility
        hydrophobic = {'V': 0.05, 'I': 0.05, 'L': 0.05, 'F': 0.1, 'W': 0.1}
        hydro_penalty = sum(hydrophobic.get(aa, 0) for aa in full_seq) / len(full_seq)
        
        return max(0, min(soluble_score * 5 - hydro_penalty * 5, 1.0))
    
    def _predict_stability(self, vh: str, vl: str) -> float:
        """Predict thermal stability (0-1 scale)."""
        full_seq = vh + vl
        
        # Stabilizing features
        # 1. Proline content (increases rigidity)
        pro_score = full_seq.count('P') / len(full_seq) * 5
        
        # 2. Hydrophobic core
        core_aas = sum(1 for aa in full_seq if aa in 'AILV') / len(full_seq)
        
        # 3. Disulfide potential (C count)
        cys_pairs = full_seq.count('C') // 2
        disulfide_score = min(cys_pairs * 0.1, 0.3)
        
        stability = (pro_score + core_aas + disulfide_score) / 2
        return max(0, min(stability, 1.0))
    
    def _generate_recommendations(
        self,
        liabilities: List[Dict],
        aggregation: float,
        viscosity: float,
        expression: float,
        solubility: float,
        stability: float
    ) -> List[str]:
        """Generate improvement recommendations."""
        recommendations = []
        
        # Liability-based recommendations
        high_severity = [l for l in liabilities if l['severity'] == 'high']
        if high_severity:
            recommendations.append(
                f"Address {len(high_severity)} high-severity sequence liabilities"
            )
        
        if aggregation > 0.6:
            recommendations.append(
                "High aggregation risk: Consider mutations to reduce hydrophobic patches"
            )
        
        if viscosity > 0.6:
            recommendations.append(
                "High viscosity risk: Consider charge engineering to reduce self-association"
            )
        
        if expression < 0.4:
            recommendations.append(
                "Low expression predicted: Optimize codon usage and remove rare codons"
            )
        
        if solubility < 0.4:
            recommendations.append(
                "Low solubility predicted: Consider surface mutations to charged residues"
            )
        
        if stability < 0.4:
            recommendations.append(
                "Low stability predicted: Consider proline substitutions in loops"
            )
        
        if not recommendations:
            recommendations.append("No major developability concerns identified")
        
        return recommendations
    
    def compare_variants(
        self,
        variants: List[Dict[str, str]]
    ) -> List[Dict[str, Any]]:
        """
        Compare developability of multiple variants.
        
        Args:
            variants: List of dicts with 'heavy' and 'light' chains
            
        Returns:
            Ranked list of variants with scores
        """
        results = []
        
        for i, variant in enumerate(variants):
            profile = self.assess(variant['heavy'], variant['light'])
            
            # Calculate composite score
            score = (
                (1 - profile.aggregation_propensity) * 0.25 +
                (1 - profile.viscosity_score) * 0.15 +
                profile.expression_score * 0.2 +
                profile.solubility_score * 0.2 +
                profile.thermal_stability * 0.2
            )
            
            results.append({
                'variant_id': i,
                'profile': profile,
                'composite_score': score
            })
        
        # Sort by score
        results.sort(key=lambda x: x['composite_score'], reverse=True)
        
        return results

