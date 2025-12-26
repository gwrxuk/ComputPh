"""
I/O Utilities
=============

File handling and data export utilities.
"""

from typing import List, Dict, Any, Optional, Union
from pathlib import Path
import json
import yaml
from loguru import logger


class FileHandler:
    """Handle various file formats."""
    
    @staticmethod
    def read_fasta(file_path: str) -> List[Dict[str, str]]:
        """
        Read FASTA file.
        
        Args:
            file_path: Path to FASTA file
            
        Returns:
            List of dicts with 'header' and 'sequence'
        """
        sequences = []
        current_header = None
        current_seq = []
        
        with open(file_path, 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    if current_header:
                        sequences.append({
                            'header': current_header,
                            'sequence': ''.join(current_seq)
                        })
                    current_header = line[1:]
                    current_seq = []
                else:
                    current_seq.append(line)
            
            if current_header:
                sequences.append({
                    'header': current_header,
                    'sequence': ''.join(current_seq)
                })
        
        logger.info(f"Read {len(sequences)} sequences from {file_path}")
        return sequences
    
    @staticmethod
    def write_fasta(
        sequences: List[Dict[str, str]],
        file_path: str,
        line_width: int = 80
    ):
        """
        Write FASTA file.
        
        Args:
            sequences: List of dicts with 'header' and 'sequence'
            file_path: Output path
            line_width: Characters per line
        """
        with open(file_path, 'w') as f:
            for entry in sequences:
                f.write(f">{entry['header']}\n")
                seq = entry['sequence']
                for i in range(0, len(seq), line_width):
                    f.write(seq[i:i+line_width] + '\n')
        
        logger.info(f"Wrote {len(sequences)} sequences to {file_path}")
    
    @staticmethod
    def read_csv(file_path: str) -> List[Dict[str, Any]]:
        """Read CSV file as list of dicts."""
        import csv
        
        with open(file_path, 'r') as f:
            reader = csv.DictReader(f)
            return list(reader)
    
    @staticmethod
    def write_csv(
        data: List[Dict[str, Any]],
        file_path: str
    ):
        """Write list of dicts to CSV."""
        import csv
        
        if not data:
            return
        
        with open(file_path, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=data[0].keys())
            writer.writeheader()
            writer.writerows(data)
        
        logger.info(f"Wrote {len(data)} rows to {file_path}")
    
    @staticmethod
    def read_json(file_path: str) -> Union[Dict, List]:
        """Read JSON file."""
        with open(file_path, 'r') as f:
            return json.load(f)
    
    @staticmethod
    def write_json(
        data: Union[Dict, List],
        file_path: str,
        indent: int = 2
    ):
        """Write JSON file."""
        with open(file_path, 'w') as f:
            json.dump(data, f, indent=indent, default=str)
        logger.info(f"Wrote JSON to {file_path}")
    
    @staticmethod
    def read_yaml(file_path: str) -> Dict:
        """Read YAML file."""
        with open(file_path, 'r') as f:
            return yaml.safe_load(f)
    
    @staticmethod
    def write_yaml(data: Dict, file_path: str):
        """Write YAML file."""
        with open(file_path, 'w') as f:
            yaml.dump(data, f, default_flow_style=False)
        logger.info(f"Wrote YAML to {file_path}")
    
    @staticmethod
    def read_sdf(file_path: str) -> List[str]:
        """
        Read molecules from SDF file.
        
        Returns list of SMILES strings.
        """
        try:
            from rdkit import Chem
            
            suppl = Chem.SDMolSupplier(file_path)
            smiles = []
            
            for mol in suppl:
                if mol:
                    smiles.append(Chem.MolToSmiles(mol))
            
            logger.info(f"Read {len(smiles)} molecules from {file_path}")
            return smiles
            
        except ImportError:
            logger.error("RDKit required for SDF reading")
            return []
    
    @staticmethod
    def write_sdf(
        smiles_list: List[str],
        file_path: str,
        properties: Optional[List[Dict]] = None
    ):
        """Write molecules to SDF file."""
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem
            
            writer = Chem.SDWriter(file_path)
            
            for i, smiles in enumerate(smiles_list):
                mol = Chem.MolFromSmiles(smiles)
                if mol:
                    AllChem.Compute2DCoords(mol)
                    
                    if properties and i < len(properties):
                        for key, value in properties[i].items():
                            mol.SetProp(key, str(value))
                    
                    writer.write(mol)
            
            writer.close()
            logger.info(f"Wrote {len(smiles_list)} molecules to {file_path}")
            
        except ImportError:
            logger.error("RDKit required for SDF writing")


class DataExporter:
    """Export data in various formats."""
    
    def __init__(self, output_dir: str = "./output"):
        """
        Initialize exporter.
        
        Args:
            output_dir: Output directory
        """
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
    
    def export_screening_results(
        self,
        results: List[Dict],
        format: str = "csv",
        filename: str = "screening_results"
    ) -> str:
        """
        Export screening results.
        
        Args:
            results: Screening results
            format: Output format ('csv', 'json', 'xlsx')
            filename: Output filename
            
        Returns:
            Path to output file
        """
        if format == "csv":
            output_path = self.output_dir / f"{filename}.csv"
            FileHandler.write_csv(results, str(output_path))
        elif format == "json":
            output_path = self.output_dir / f"{filename}.json"
            FileHandler.write_json(results, str(output_path))
        elif format == "xlsx":
            output_path = self.output_dir / f"{filename}.xlsx"
            self._export_excel(results, output_path)
        else:
            raise ValueError(f"Unknown format: {format}")
        
        return str(output_path)
    
    def _export_excel(self, data: List[Dict], output_path: Path):
        """Export to Excel."""
        try:
            import pandas as pd
            
            df = pd.DataFrame(data)
            df.to_excel(output_path, index=False)
            logger.info(f"Exported to Excel: {output_path}")
            
        except ImportError:
            logger.error("pandas and openpyxl required for Excel export")
    
    def export_structures(
        self,
        pdb_paths: List[str],
        archive_name: str = "structures"
    ) -> str:
        """
        Export structures as ZIP archive.
        
        Args:
            pdb_paths: List of PDB file paths
            archive_name: Archive name
            
        Returns:
            Path to archive
        """
        import zipfile
        
        archive_path = self.output_dir / f"{archive_name}.zip"
        
        with zipfile.ZipFile(archive_path, 'w') as zf:
            for pdb_path in pdb_paths:
                zf.write(pdb_path, Path(pdb_path).name)
        
        logger.info(f"Created archive: {archive_path}")
        return str(archive_path)
    
    def generate_report(
        self,
        data: Dict[str, Any],
        template: str = "default",
        format: str = "html"
    ) -> str:
        """
        Generate analysis report.
        
        Args:
            data: Report data
            template: Report template
            format: Output format ('html', 'pdf')
            
        Returns:
            Path to report
        """
        report_path = self.output_dir / f"report.{format}"
        
        if format == "html":
            html = self._generate_html_report(data)
            with open(report_path, 'w') as f:
                f.write(html)
        
        logger.info(f"Generated report: {report_path}")
        return str(report_path)
    
    def _generate_html_report(self, data: Dict) -> str:
        """Generate HTML report."""
        html = """
<!DOCTYPE html>
<html>
<head>
    <title>Analysis Report</title>
    <style>
        body { font-family: Arial, sans-serif; margin: 40px; }
        h1 { color: #333; }
        table { border-collapse: collapse; width: 100%; }
        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }
        th { background-color: #4CAF50; color: white; }
    </style>
</head>
<body>
    <h1>Computational Biology Analysis Report</h1>
"""
        
        for key, value in data.items():
            html += f"<h2>{key}</h2>"
            if isinstance(value, list):
                html += "<table><tr>"
                if value and isinstance(value[0], dict):
                    for col in value[0].keys():
                        html += f"<th>{col}</th>"
                    html += "</tr>"
                    for row in value:
                        html += "<tr>"
                        for v in row.values():
                            html += f"<td>{v}</td>"
                        html += "</tr>"
                html += "</table>"
            else:
                html += f"<p>{value}</p>"
        
        html += "</body></html>"
        return html

