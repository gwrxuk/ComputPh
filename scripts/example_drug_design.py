#!/usr/bin/env python3
"""
Example: Drug Design Workflow
=============================

Demonstrates molecular property calculation, virtual screening,
and ADMET prediction.
"""

from src.drug_design import (
    MolecularPropertyCalculator,
    VirtualScreener,
    ADMETPredictor,
    MoleculeGenerator
)


def main():
    print("=" * 60)
    print("Drug Design Workflow Example")
    print("=" * 60)
    
    # 1. Molecular Property Calculation
    print("\n1. Molecular Property Calculation")
    print("-" * 40)
    
    calc = MolecularPropertyCalculator()
    
    molecules = [
        ('Aspirin', 'CC(=O)Oc1ccccc1C(=O)O'),
        ('Ibuprofen', 'CC(C)Cc1ccc(cc1)C(C)C(=O)O'),
        ('Caffeine', 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C'),
    ]
    
    for name, smiles in molecules:
        props = calc.calculate(smiles)
        if props:
            print(f"\n{name}:")
            print(f"  MW: {props.molecular_weight:.1f} Da")
            print(f"  LogP: {props.logp:.2f}")
            print(f"  HBD: {props.hbd}, HBA: {props.hba}")
            print(f"  TPSA: {props.tpsa:.1f} Å²")
            print(f"  QED: {props.qed:.3f}")
            print(f"  Lipinski: {'Pass' if props.lipinski_violations <= 1 else 'Fail'}")
    
    # 2. Virtual Screening
    print("\n\n2. Virtual Screening")
    print("-" * 40)
    
    screener = VirtualScreener()
    
    query = 'CC(=O)Oc1ccccc1C(=O)O'  # Aspirin
    library = [
        'CC(=O)Oc1ccccc1C(=O)O',
        'CC(C)Cc1ccc(cc1)C(C)C(=O)O',
        'c1ccc(cc1)C(=O)O',
        'CC(=O)Oc1ccc(cc1)C(=O)O',
        'OC(=O)c1ccccc1O',
    ]
    
    hits = screener.similarity_screen(
        query_smiles=query,
        library_smiles=library,
        threshold=0.3
    )
    
    print(f"Query: {query}")
    print(f"\nTop hits:")
    for hit in hits:
        print(f"  Rank {hit.rank}: Score {hit.score:.3f}")
    
    # 3. ADMET Prediction
    print("\n\n3. ADMET Prediction")
    print("-" * 40)
    
    admet = ADMETPredictor()
    
    smiles = 'CC(C)Cc1ccc(cc1)C(C)C(=O)O'  # Ibuprofen
    profile = admet.predict(smiles)
    
    print("Ibuprofen ADMET Profile:")
    print(f"  Caco-2: {profile.caco2_permeability:.2f} log cm/s")
    print(f"  HIA: {profile.hia:.1f}%")
    print(f"  Bioavailability: {profile.bioavailability:.1f}%")
    print(f"  P-gp Substrate: {profile.pgp_substrate}")
    print(f"  hERG: {profile.herg_inhibition:.2f} pIC50")
    
    alerts = admet.check_safety_alerts(profile)
    print("\nSafety alerts:")
    for alert in alerts:
        print(f"  {alert}")
    
    # 4. Molecule Generation
    print("\n\n4. Molecule Generation")
    print("-" * 40)
    
    generator = MoleculeGenerator()
    
    scaffold = 'c1ccc2[nH]ccc2c1'  # Indole
    generated = generator.generate_from_scaffold(scaffold, n_molecules=10)
    
    print(f"Generated {len(generated)} molecules from indole scaffold")
    print("\nTop 3 by QED:")
    for mol in generated[:3]:
        print(f"  Score: {mol.score:.3f}")
    
    print("\n" + "=" * 60)
    print("Workflow complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()

