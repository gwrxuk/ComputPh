"""
PDB Utilities Module
====================

Utilities for working with PDB files and structures.
"""

from typing import Optional, List, Dict, Any
from pathlib import Path
import requests
from loguru import logger


class PDBHandler:
    """
    Handle PDB file operations.
    
    Features:
    - Download from RCSB PDB
    - Parse and manipulate PDB files
    - Format conversion
    """
    
    def __init__(self, cache_dir: str = "./pdb_cache"):
        """
        Initialize PDB handler.
        
        Args:
            cache_dir: Directory to cache downloaded structures
        """
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.pdb_base_url = "https://files.rcsb.org/download"
        logger.info(f"PDBHandler initialized. Cache: {self.cache_dir}")
    
    def download(
        self,
        pdb_id: str,
        format: str = "pdb"
    ) -> str:
        """
        Download structure from RCSB PDB.
        
        Args:
            pdb_id: 4-letter PDB ID
            format: File format ('pdb', 'cif', 'mmcif')
            
        Returns:
            Path to downloaded file
        """
        pdb_id = pdb_id.upper()
        
        # Check cache
        if format == "pdb":
            filename = f"{pdb_id}.pdb"
        elif format in ["cif", "mmcif"]:
            filename = f"{pdb_id}.cif"
        else:
            raise ValueError(f"Unknown format: {format}")
        
        cache_path = self.cache_dir / filename
        
        if cache_path.exists():
            logger.info(f"Using cached structure: {cache_path}")
            return str(cache_path)
        
        # Download
        if format == "pdb":
            url = f"{self.pdb_base_url}/{pdb_id}.pdb"
        else:
            url = f"{self.pdb_base_url}/{pdb_id}.cif"
        
        logger.info(f"Downloading {pdb_id} from RCSB PDB")
        
        response = requests.get(url)
        if response.status_code != 200:
            raise ValueError(f"Failed to download {pdb_id}: {response.status_code}")
        
        cache_path.write_text(response.text)
        logger.info(f"Downloaded to {cache_path}")
        
        return str(cache_path)
    
    def get_metadata(self, pdb_id: str) -> Dict[str, Any]:
        """
        Get metadata for a PDB entry.
        
        Args:
            pdb_id: 4-letter PDB ID
            
        Returns:
            Dictionary with metadata
        """
        pdb_id = pdb_id.upper()
        url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
        
        response = requests.get(url)
        if response.status_code != 200:
            raise ValueError(f"Failed to get metadata for {pdb_id}")
        
        data = response.json()
        
        return {
            "pdb_id": pdb_id,
            "title": data.get("struct", {}).get("title", ""),
            "resolution": data.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0],
            "method": data.get("exptl", [{}])[0].get("method", ""),
            "release_date": data.get("rcsb_accession_info", {}).get("initial_release_date", ""),
            "organism": data.get("rcsb_entity_source_organism", [{}])[0].get("scientific_name", "")
        }
    
    def extract_chain(
        self,
        pdb_path: str,
        chain_id: str,
        output_path: Optional[str] = None
    ) -> str:
        """
        Extract a specific chain from PDB file.
        
        Args:
            pdb_path: Path to PDB file
            chain_id: Chain ID to extract
            output_path: Output file path
            
        Returns:
            Path to extracted chain
        """
        from Bio.PDB import PDBParser, PDBIO, Select
        
        class ChainSelect(Select):
            def __init__(self, chain_id):
                self.chain_id = chain_id
            
            def accept_chain(self, chain):
                return chain.get_id() == self.chain_id
        
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('protein', pdb_path)
        
        if output_path is None:
            output_path = pdb_path.replace('.pdb', f'_chain{chain_id}.pdb')
        
        io = PDBIO()
        io.set_structure(structure)
        io.save(output_path, ChainSelect(chain_id))
        
        logger.info(f"Extracted chain {chain_id} to {output_path}")
        return output_path
    
    def remove_heterogens(
        self,
        pdb_path: str,
        output_path: Optional[str] = None,
        keep_water: bool = False
    ) -> str:
        """
        Remove heterogens (ligands, ions) from PDB.
        
        Args:
            pdb_path: Input PDB path
            output_path: Output path
            keep_water: Whether to keep water molecules
            
        Returns:
            Path to cleaned PDB
        """
        from Bio.PDB import PDBParser, PDBIO, Select
        
        class ProteinSelect(Select):
            def __init__(self, keep_water):
                self.keep_water = keep_water
            
            def accept_residue(self, residue):
                hetflag = residue.get_id()[0]
                if hetflag == ' ':
                    return True
                if self.keep_water and residue.resname == 'HOH':
                    return True
                return False
        
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('protein', pdb_path)
        
        if output_path is None:
            output_path = pdb_path.replace('.pdb', '_clean.pdb')
        
        io = PDBIO()
        io.set_structure(structure)
        io.save(output_path, ProteinSelect(keep_water))
        
        logger.info(f"Cleaned PDB saved to {output_path}")
        return output_path
    
    def renumber_residues(
        self,
        pdb_path: str,
        output_path: Optional[str] = None,
        start: int = 1
    ) -> str:
        """
        Renumber residues starting from specified number.
        
        Args:
            pdb_path: Input PDB path
            output_path: Output path
            start: Starting residue number
            
        Returns:
            Path to renumbered PDB
        """
        if output_path is None:
            output_path = pdb_path.replace('.pdb', '_renum.pdb')
        
        output_lines = []
        current_num = start
        last_res_id = None
        
        with open(pdb_path, 'r') as f:
            for line in f:
                if line.startswith(('ATOM', 'HETATM')):
                    res_id = (line[21], line[22:27])
                    if res_id != last_res_id:
                        current_num += 1
                        last_res_id = res_id
                    
                    # Replace residue number
                    new_line = line[:22] + f"{current_num:4d}" + line[26:]
                    output_lines.append(new_line)
                else:
                    output_lines.append(line)
        
        with open(output_path, 'w') as f:
            f.writelines(output_lines)
        
        logger.info(f"Renumbered PDB saved to {output_path}")
        return output_path
    
    def search_pdb(
        self,
        query: str,
        max_results: int = 100
    ) -> List[str]:
        """
        Search RCSB PDB database.
        
        Args:
            query: Search query text
            max_results: Maximum number of results
            
        Returns:
            List of PDB IDs
        """
        url = "https://search.rcsb.org/rcsbsearch/v2/query"
        
        search_request = {
            "query": {
                "type": "terminal",
                "service": "full_text",
                "parameters": {
                    "value": query
                }
            },
            "return_type": "entry",
            "request_options": {
                "results_content_type": ["experimental"],
                "paginate": {
                    "start": 0,
                    "rows": max_results
                }
            }
        }
        
        response = requests.post(url, json=search_request)
        
        if response.status_code != 200:
            logger.warning(f"Search failed: {response.status_code}")
            return []
        
        data = response.json()
        results = [hit["identifier"] for hit in data.get("result_set", [])]
        
        logger.info(f"Found {len(results)} structures for query: {query}")
        return results


class UniProtHandler:
    """Handle UniProt sequence retrieval."""
    
    def __init__(self):
        """Initialize UniProt handler."""
        self.base_url = "https://rest.uniprot.org/uniprotkb"
    
    def get_sequence(self, uniprot_id: str) -> str:
        """
        Get protein sequence from UniProt.
        
        Args:
            uniprot_id: UniProt accession ID
            
        Returns:
            Amino acid sequence
        """
        url = f"{self.base_url}/{uniprot_id}.fasta"
        
        response = requests.get(url)
        if response.status_code != 200:
            raise ValueError(f"Failed to get sequence for {uniprot_id}")
        
        # Parse FASTA
        lines = response.text.strip().split('\n')
        sequence = ''.join(lines[1:])
        
        return sequence
    
    def get_entry(self, uniprot_id: str) -> Dict[str, Any]:
        """
        Get full UniProt entry.
        
        Args:
            uniprot_id: UniProt accession ID
            
        Returns:
            Entry data as dictionary
        """
        url = f"{self.base_url}/{uniprot_id}.json"
        
        response = requests.get(url)
        if response.status_code != 200:
            raise ValueError(f"Failed to get entry for {uniprot_id}")
        
        return response.json()

