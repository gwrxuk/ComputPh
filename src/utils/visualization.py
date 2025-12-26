"""
Visualization Utilities
=======================

Tools for visualizing molecular structures and data.
"""

from typing import Optional, List, Dict, Any
from pathlib import Path
import numpy as np
from loguru import logger


class StructureVisualizer:
    """
    Visualize molecular structures.
    
    Uses py3Dmol and nglview for interactive visualization.
    """
    
    def __init__(self):
        """Initialize visualizer."""
        self._check_dependencies()
        logger.info("StructureVisualizer initialized")
    
    def _check_dependencies(self):
        """Check visualization dependencies."""
        self.has_py3dmol = False
        self.has_nglview = False
        
        try:
            import py3Dmol
            self.py3Dmol = py3Dmol
            self.has_py3dmol = True
        except ImportError:
            logger.warning("py3Dmol not available")
        
        try:
            import nglview
            self.nglview = nglview
            self.has_nglview = True
        except ImportError:
            logger.warning("nglview not available")
    
    def show_structure(
        self,
        pdb_path: str,
        style: str = "cartoon",
        color: str = "spectrum",
        width: int = 800,
        height: int = 600
    ):
        """
        Display protein structure.
        
        Args:
            pdb_path: Path to PDB file
            style: Visualization style ('cartoon', 'stick', 'sphere')
            color: Coloring scheme ('spectrum', 'chain', 'residue')
            width: Viewer width
            height: Viewer height
            
        Returns:
            Interactive viewer object
        """
        if not self.has_py3dmol:
            raise ImportError("py3Dmol required for visualization")
        
        with open(pdb_path, 'r') as f:
            pdb_data = f.read()
        
        view = self.py3Dmol.view(width=width, height=height)
        view.addModel(pdb_data, 'pdb')
        
        if style == "cartoon":
            view.setStyle({'cartoon': {'color': color}})
        elif style == "stick":
            view.setStyle({'stick': {}})
        elif style == "sphere":
            view.setStyle({'sphere': {'radius': 0.5}})
        
        view.zoomTo()
        
        return view
    
    def show_complex(
        self,
        pdb_path: str,
        ligand_selection: str = "hetero"
    ):
        """
        Display protein-ligand complex.
        
        Args:
            pdb_path: Path to complex PDB
            ligand_selection: Ligand selection string
            
        Returns:
            Interactive viewer
        """
        if not self.has_py3dmol:
            raise ImportError("py3Dmol required")
        
        with open(pdb_path, 'r') as f:
            pdb_data = f.read()
        
        view = self.py3Dmol.view(width=800, height=600)
        view.addModel(pdb_data, 'pdb')
        
        # Protein as cartoon
        view.setStyle({'protein': True}, {'cartoon': {'color': 'spectrum'}})
        
        # Ligand as sticks
        view.setStyle({'hetero': True}, {'stick': {'colorscheme': 'greenCarbon'}})
        
        # Add surface around ligand
        view.addSurface(
            self.py3Dmol.SES,
            {'opacity': 0.7},
            {'hetero': True}
        )
        
        view.zoomTo()
        
        return view
    
    def show_trajectory(
        self,
        topology_path: str,
        trajectory_path: str
    ):
        """
        Display MD trajectory.
        
        Args:
            topology_path: Path to topology file
            trajectory_path: Path to trajectory file
            
        Returns:
            NGLView widget
        """
        if not self.has_nglview:
            raise ImportError("nglview required for trajectory visualization")
        
        import mdtraj as md
        
        traj = md.load(trajectory_path, top=topology_path)
        view = self.nglview.show_mdtraj(traj)
        
        return view
    
    def highlight_residues(
        self,
        pdb_path: str,
        residue_ids: List[int],
        color: str = "red"
    ):
        """
        Highlight specific residues.
        
        Args:
            pdb_path: Path to PDB
            residue_ids: Residue IDs to highlight
            color: Highlight color
            
        Returns:
            Viewer with highlights
        """
        view = self.show_structure(pdb_path)
        
        # Highlight selected residues
        for res_id in residue_ids:
            view.addStyle(
                {'resi': res_id},
                {'stick': {'color': color}}
            )
        
        return view
    
    def save_image(
        self,
        view,
        output_path: str,
        format: str = "png"
    ):
        """
        Save visualization as image.
        
        Args:
            view: Viewer object
            output_path: Output path
            format: Image format
        """
        # For py3Dmol in Jupyter
        if hasattr(view, 'png'):
            png_data = view.png()
            with open(output_path, 'wb') as f:
                f.write(png_data)
            logger.info(f"Image saved to {output_path}")


class PlotGenerator:
    """Generate publication-quality plots."""
    
    def __init__(self, style: str = "seaborn"):
        """
        Initialize plot generator.
        
        Args:
            style: Matplotlib style
        """
        import matplotlib.pyplot as plt
        import seaborn as sns
        
        self.plt = plt
        self.sns = sns
        
        plt.style.use(style)
        sns.set_palette("husl")
    
    def plot_rmsd(
        self,
        rmsd_data: np.ndarray,
        time_step: float = 0.002,
        output_path: Optional[str] = None
    ):
        """
        Plot RMSD trajectory.
        
        Args:
            rmsd_data: RMSD values
            time_step: Time step in ns
            output_path: Optional output path
        """
        fig, ax = self.plt.subplots(figsize=(10, 6))
        
        time = np.arange(len(rmsd_data)) * time_step
        ax.plot(time, rmsd_data, linewidth=1.5)
        
        ax.set_xlabel('Time (ns)', fontsize=12)
        ax.set_ylabel('RMSD (nm)', fontsize=12)
        ax.set_title('RMSD Over Time', fontsize=14)
        
        if output_path:
            fig.savefig(output_path, dpi=300, bbox_inches='tight')
        
        return fig
    
    def plot_contact_map(
        self,
        contact_matrix: np.ndarray,
        output_path: Optional[str] = None
    ):
        """
        Plot contact map.
        
        Args:
            contact_matrix: Contact matrix
            output_path: Optional output path
        """
        fig, ax = self.plt.subplots(figsize=(10, 10))
        
        self.sns.heatmap(
            contact_matrix,
            cmap='Blues',
            square=True,
            ax=ax
        )
        
        ax.set_xlabel('Residue', fontsize=12)
        ax.set_ylabel('Residue', fontsize=12)
        ax.set_title('Contact Map', fontsize=14)
        
        if output_path:
            fig.savefig(output_path, dpi=300, bbox_inches='tight')
        
        return fig
    
    def plot_property_distribution(
        self,
        values: List[float],
        property_name: str,
        output_path: Optional[str] = None
    ):
        """
        Plot property distribution.
        
        Args:
            values: Property values
            property_name: Name of property
            output_path: Optional output path
        """
        fig, ax = self.plt.subplots(figsize=(10, 6))
        
        self.sns.histplot(values, kde=True, ax=ax)
        
        ax.set_xlabel(property_name, fontsize=12)
        ax.set_ylabel('Count', fontsize=12)
        ax.set_title(f'Distribution of {property_name}', fontsize=14)
        
        if output_path:
            fig.savefig(output_path, dpi=300, bbox_inches='tight')
        
        return fig
    
    def plot_binding_curve(
        self,
        concentrations: List[float],
        responses: List[float],
        fit_params: Optional[Dict] = None,
        output_path: Optional[str] = None
    ):
        """
        Plot binding curve with optional fit.
        
        Args:
            concentrations: Ligand concentrations
            responses: Binding responses
            fit_params: Optional fit parameters
            output_path: Optional output path
        """
        fig, ax = self.plt.subplots(figsize=(10, 6))
        
        ax.scatter(concentrations, responses, s=50, alpha=0.7)
        
        if fit_params:
            # Plot fit curve
            x_fit = np.logspace(
                np.log10(min(concentrations)),
                np.log10(max(concentrations)),
                100
            )
            kd = fit_params.get('Kd', 1e-6)
            bmax = fit_params.get('Bmax', max(responses))
            y_fit = bmax * x_fit / (kd + x_fit)
            ax.plot(x_fit, y_fit, 'r-', linewidth=2)
        
        ax.set_xscale('log')
        ax.set_xlabel('Concentration (M)', fontsize=12)
        ax.set_ylabel('Response', fontsize=12)
        ax.set_title('Binding Curve', fontsize=14)
        
        if output_path:
            fig.savefig(output_path, dpi=300, bbox_inches='tight')
        
        return fig

