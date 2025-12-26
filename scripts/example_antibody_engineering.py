#!/usr/bin/env python3
"""
Example: Antibody Engineering Workflow
======================================

Demonstrates antibody analysis, CDR engineering, and developability assessment.
"""

from src.antibody_engineering import (
    AntibodyAnalyzer,
    CDRDesigner,
    Humanizer,
    DevelopabilityAssessor
)


def main():
    print("=" * 60)
    print("Antibody Engineering Workflow Example")
    print("=" * 60)
    
    # Example: Trastuzumab sequences
    heavy_chain = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
    light_chain = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"
    
    # 1. Antibody Analysis
    print("\n1. Antibody Sequence Analysis")
    print("-" * 40)
    
    analyzer = AntibodyAnalyzer(numbering_scheme='imgt')
    antibody = analyzer.analyze(heavy_chain, light_chain)
    
    print(f"Heavy chain length: {len(heavy_chain)}")
    print(f"Light chain length: {len(light_chain)}")
    
    # CDR sequences
    cdrs = analyzer.get_cdr_sequences(antibody)
    print("\nCDR Sequences:")
    for name, seq in cdrs.items():
        print(f"  {name}: {seq}")
    
    # 2. CDR Engineering
    print("\n\n2. CDR Engineering")
    print("-" * 40)
    
    cdr_designer = CDRDesigner()
    
    h3_seq = cdrs.get('H3', 'SRWGGDGFYAMDY')
    print(f"Original H3: {h3_seq}")
    
    variants = cdr_designer.generate_variants(
        cdr_sequence=h3_seq,
        cdr_name='H3',
        n_variants=10
    )
    
    print(f"\nGenerated {len(variants)} variants")
    print("Top 3 by predicted affinity change:")
    for v in variants[:3]:
        print(f"  {v.variant_sequence} (ΔAffinity: {v.predicted_affinity_change:+.3f})")
    
    # Check liabilities
    liabilities = cdr_designer.check_liabilities(heavy_chain)
    print(f"\nSequence liabilities found: {len(liabilities)}")
    for lib in liabilities[:5]:
        print(f"  {lib['type']} at {lib['position']}: {lib['motif']} ({lib['severity']})")
    
    # 3. Humanization
    print("\n\n3. Humanization Assessment")
    print("-" * 40)
    
    humanizer = Humanizer()
    
    humanness_vh = humanizer.calculate_humanness(heavy_chain, 'heavy')
    humanness_vl = humanizer.calculate_humanness(light_chain, 'light')
    
    print(f"VH humanness score: {humanness_vh:.2%}")
    print(f"VL humanness score: {humanness_vl:.2%}")
    
    # Find best frameworks
    vh_fw, vh_id = humanizer.find_best_framework(heavy_chain, 'heavy')
    vl_fw, vl_id = humanizer.find_best_framework(light_chain, 'light')
    
    print(f"\nBest matching frameworks:")
    print(f"  VH: {vh_fw} ({vh_id:.1%} identity)")
    print(f"  VL: {vl_fw} ({vl_id:.1%} identity)")
    
    # 4. Developability Assessment
    print("\n\n4. Developability Assessment")
    print("-" * 40)
    
    assessor = DevelopabilityAssessor()
    profile = assessor.assess(heavy_chain, light_chain)
    
    print(f"Overall risk: {profile.overall_developability}")
    print("\nProperty Scores (0=best, 1=worst):")
    print(f"  Aggregation:  {profile.aggregation_propensity:.2f}")
    print(f"  Viscosity:    {profile.viscosity_score:.2f}")
    print(f"  Expression:   {profile.expression_score:.2f}")
    print(f"  Solubility:   {profile.solubility_score:.2f}")
    print(f"  Stability:    {profile.thermal_stability:.2f}")
    
    print(f"\nSequence liabilities: {len(profile.sequence_liabilities)}")
    
    print("\nRecommendations:")
    for rec in profile.recommendations:
        print(f"  • {rec}")
    
    print("\n" + "=" * 60)
    print("Workflow complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()

