#!/usr/bin/env python3
"""
Example: Structure Biology Workflow
===================================

Demonstrates protein structure prediction, analysis, and MD simulation setup.
"""

from src.structure_biology import (
    ProteinStructurePredictor,
    StructureAnalyzer,
    PDBHandler
)


def main():
    print("=" * 60)
    print("Structure Biology Workflow Example")
    print("=" * 60)
    
    # 1. Download structure from PDB
    print("\n1. Downloading Structure from PDB")
    print("-" * 40)
    
    pdb_handler = PDBHandler(cache_dir='./data/pdb_cache')
    
    try:
        pdb_path = pdb_handler.download('1CRN')
        print(f"Downloaded to: {pdb_path}")
        
        metadata = pdb_handler.get_metadata('1CRN')
        print(f"Title: {metadata['title']}")
        print(f"Resolution: {metadata['resolution']} Å")
        print(f"Method: {metadata['method']}")
    except Exception as e:
        print(f"Could not download (may need network): {e}")
        pdb_path = None
    
    # 2. Structure Prediction
    print("\n\n2. Structure Prediction (ESMFold)")
    print("-" * 40)
    
    sequence = "MNIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNTNGVITKDEAEKLFNQDVDAAVRGILRNAKLKPVYDSLDAVRRAALINMVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSRWYNQTPNRAKRVITTFRTGTWDAYKNL"
    
    print(f"Sequence length: {len(sequence)} residues")
    print("Note: Full prediction requires GPU. Skipping for demo.")
    
    # In practice:
    # predictor = ProteinStructurePredictor()
    # result = predictor.predict(sequence, output_path='predicted.pdb')
    # print(f"Mean pLDDT: {result.mean_plddt:.1f}")
    
    # 3. Structure Analysis
    print("\n\n3. Structure Analysis")
    print("-" * 40)
    
    if pdb_path:
        analyzer = StructureAnalyzer()
        
        # Secondary structure
        try:
            ss = analyzer.analyze_secondary_structure(pdb_path)
            print("Secondary Structure Content:")
            print(f"  Helix: {ss.helix_content:.1f}%")
            print(f"  Sheet: {ss.sheet_content:.1f}%")
            print(f"  Coil: {ss.coil_content:.1f}%")
        except Exception as e:
            print(f"SS analysis requires DSSP: {e}")
        
        # Contact map
        contacts = analyzer.calculate_contacts(pdb_path)
        print(f"\nContact map size: {contacts.shape}")
        print(f"Total contacts: {contacts.sum():.0f}")
        
        # Extract sequence
        seq = analyzer.get_sequence(pdb_path)
        print(f"\nExtracted sequence: {seq[:50]}...")
    else:
        print("Skipping (no structure available)")
    
    # 4. Binding Site Detection
    print("\n\n4. Binding Site Detection")
    print("-" * 40)
    
    if pdb_path:
        sites = analyzer.detect_binding_sites(pdb_path)
        print(f"Detected {len(sites)} potential binding sites")
        for i, site in enumerate(sites):
            print(f"\nSite {i+1}:")
            print(f"  Center: ({site.center[0]:.1f}, {site.center[1]:.1f}, {site.center[2]:.1f})")
            print(f"  Volume: {site.volume:.1f} Å³")
            print(f"  Druggability: {site.druggability_score:.2f}")
    else:
        print("Skipping (no structure available)")
    
    print("\n" + "=" * 60)
    print("Workflow complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()

