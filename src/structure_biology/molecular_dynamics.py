"""
Molecular Dynamics Simulation Module
====================================

Tools for running and analyzing MD simulations.
"""

from typing import Optional, Dict, Any, List
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from loguru import logger


@dataclass
class SimulationConfig:
    """Configuration for MD simulation."""
    temperature: float = 300.0  # Kelvin
    pressure: float = 1.0  # bar
    timestep: float = 2.0  # femtoseconds
    total_steps: int = 500000  # Total simulation steps
    save_frequency: int = 1000  # Save every N steps
    platform: str = "CUDA"  # OpenMM platform
    

@dataclass
class SimulationResult:
    """Results from MD simulation."""
    trajectory_path: str
    energy_trajectory: np.ndarray
    temperature_trajectory: np.ndarray
    rmsd_trajectory: np.ndarray
    final_structure_path: str


class MDSimulator:
    """
    Molecular dynamics simulation using OpenMM.
    
    Features:
    - System setup and minimization
    - NPT/NVT simulations
    - Analysis and visualization
    """
    
    def __init__(self, work_dir: str = "./md_work"):
        """
        Initialize MD simulator.
        
        Args:
            work_dir: Working directory for simulations
        """
        self.work_dir = Path(work_dir)
        self.work_dir.mkdir(parents=True, exist_ok=True)
        self._check_openmm()
        logger.info(f"MDSimulator initialized. Work dir: {self.work_dir}")
    
    def _check_openmm(self):
        """Check OpenMM availability."""
        try:
            import openmm
            from openmm import app, unit
            self.openmm = openmm
            self.app = app
            self.unit = unit
            
            # Check available platforms
            platforms = [
                openmm.Platform.getPlatform(i).getName() 
                for i in range(openmm.Platform.getNumPlatforms())
            ]
            logger.info(f"OpenMM platforms available: {platforms}")
            
        except ImportError:
            logger.error("OpenMM not available")
            raise
    
    def prepare_system(
        self,
        pdb_path: str,
        forcefield: str = "amber14-all.xml",
        water_model: str = "amber14/tip3pfb.xml",
        ionic_strength: float = 0.15,
        padding: float = 1.0
    ) -> tuple:
        """
        Prepare system for simulation.
        
        Args:
            pdb_path: Path to input PDB
            forcefield: Force field to use
            water_model: Water model
            ionic_strength: Ionic strength in M
            padding: Padding around protein in nm
            
        Returns:
            Tuple of (topology, positions, system)
        """
        from pdbfixer import PDBFixer
        
        logger.info(f"Preparing system from {pdb_path}")
        
        # Fix PDB
        fixer = PDBFixer(filename=pdb_path)
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.4)
        
        # Save fixed structure
        fixed_path = self.work_dir / "fixed.pdb"
        with open(fixed_path, 'w') as f:
            self.app.PDBFile.writeFile(fixer.topology, fixer.positions, f)
        
        # Load force field
        forcefield_obj = self.app.ForceField(forcefield, water_model)
        
        # Add solvent
        modeller = self.app.Modeller(fixer.topology, fixer.positions)
        modeller.addSolvent(
            forcefield_obj,
            padding=padding * self.unit.nanometers,
            ionicStrength=ionic_strength * self.unit.molar
        )
        
        # Create system
        system = forcefield_obj.createSystem(
            modeller.topology,
            nonbondedMethod=self.app.PME,
            nonbondedCutoff=1.0 * self.unit.nanometers,
            constraints=self.app.HBonds
        )
        
        logger.info(f"System created with {modeller.topology.getNumAtoms()} atoms")
        
        return modeller.topology, modeller.positions, system
    
    def minimize(
        self,
        topology,
        positions,
        system,
        tolerance: float = 10.0,
        max_iterations: int = 1000
    ):
        """
        Energy minimize the system.
        
        Args:
            topology: System topology
            positions: Initial positions
            system: OpenMM system
            tolerance: Minimization tolerance (kJ/mol/nm)
            max_iterations: Maximum iterations
            
        Returns:
            Minimized positions
        """
        logger.info("Starting energy minimization")
        
        integrator = self.openmm.LangevinMiddleIntegrator(
            300 * self.unit.kelvin,
            1 / self.unit.picosecond,
            2 * self.unit.femtoseconds
        )
        
        simulation = self.app.Simulation(topology, system, integrator)
        simulation.context.setPositions(positions)
        
        # Get initial energy
        state = simulation.context.getState(getEnergy=True)
        initial_energy = state.getPotentialEnergy()
        logger.info(f"Initial energy: {initial_energy}")
        
        # Minimize
        simulation.minimizeEnergy(
            tolerance=tolerance * self.unit.kilojoule_per_mole / self.unit.nanometer,
            maxIterations=max_iterations
        )
        
        # Get final energy
        state = simulation.context.getState(getEnergy=True, getPositions=True)
        final_energy = state.getPotentialEnergy()
        logger.info(f"Final energy: {final_energy}")
        
        return state.getPositions()
    
    def run_simulation(
        self,
        pdb_path: str,
        config: Optional[SimulationConfig] = None,
        output_prefix: str = "simulation"
    ) -> SimulationResult:
        """
        Run MD simulation.
        
        Args:
            pdb_path: Input PDB file
            config: Simulation configuration
            output_prefix: Prefix for output files
            
        Returns:
            SimulationResult with trajectory data
        """
        if config is None:
            config = SimulationConfig()
        
        # Prepare system
        topology, positions, system = self.prepare_system(pdb_path)
        
        # Minimize
        positions = self.minimize(topology, positions, system)
        
        # Add barostat for NPT
        system.addForce(self.openmm.MonteCarloBarostat(
            config.pressure * self.unit.bar,
            config.temperature * self.unit.kelvin
        ))
        
        # Create integrator
        integrator = self.openmm.LangevinMiddleIntegrator(
            config.temperature * self.unit.kelvin,
            1 / self.unit.picosecond,
            config.timestep * self.unit.femtoseconds
        )
        
        # Select platform
        try:
            platform = self.openmm.Platform.getPlatformByName(config.platform)
        except Exception:
            platform = self.openmm.Platform.getPlatformByName("CPU")
            logger.warning(f"Using CPU platform")
        
        # Create simulation
        simulation = self.app.Simulation(topology, system, integrator, platform)
        simulation.context.setPositions(positions)
        simulation.context.setVelocitiesToTemperature(config.temperature * self.unit.kelvin)
        
        # Setup reporters
        trajectory_path = self.work_dir / f"{output_prefix}.dcd"
        log_path = self.work_dir / f"{output_prefix}.log"
        
        simulation.reporters.append(
            self.app.DCDReporter(str(trajectory_path), config.save_frequency)
        )
        simulation.reporters.append(
            self.app.StateDataReporter(
                str(log_path),
                config.save_frequency,
                step=True,
                time=True,
                potentialEnergy=True,
                temperature=True,
                speed=True
            )
        )
        
        # Run simulation
        logger.info(f"Starting {config.total_steps} steps of MD simulation")
        simulation.step(config.total_steps)
        
        # Save final structure
        final_path = self.work_dir / f"{output_prefix}_final.pdb"
        state = simulation.context.getState(getPositions=True)
        with open(final_path, 'w') as f:
            self.app.PDBFile.writeFile(topology, state.getPositions(), f)
        
        logger.info(f"Simulation complete. Trajectory: {trajectory_path}")
        
        # Parse log for analysis
        energies, temperatures = self._parse_log(log_path)
        
        return SimulationResult(
            trajectory_path=str(trajectory_path),
            energy_trajectory=energies,
            temperature_trajectory=temperatures,
            rmsd_trajectory=np.array([]),  # Calculated separately
            final_structure_path=str(final_path)
        )
    
    def _parse_log(self, log_path: Path) -> tuple:
        """Parse simulation log file."""
        energies = []
        temperatures = []
        
        with open(log_path, 'r') as f:
            next(f)  # Skip header
            for line in f:
                parts = line.strip().split(',')
                if len(parts) >= 4:
                    try:
                        energies.append(float(parts[2]))
                        temperatures.append(float(parts[3]))
                    except ValueError:
                        continue
        
        return np.array(energies), np.array(temperatures)
    
    def analyze_trajectory(
        self,
        trajectory_path: str,
        topology_path: str,
        reference_path: Optional[str] = None
    ) -> Dict[str, Any]:
        """
        Analyze MD trajectory.
        
        Args:
            trajectory_path: Path to trajectory file
            topology_path: Path to topology PDB
            reference_path: Optional reference for RMSD
            
        Returns:
            Analysis results
        """
        try:
            import mdtraj as md
        except ImportError:
            logger.error("MDTraj not available")
            return {}
        
        logger.info(f"Analyzing trajectory: {trajectory_path}")
        
        # Load trajectory
        traj = md.load(trajectory_path, top=topology_path)
        
        # Reference structure
        if reference_path:
            ref = md.load(reference_path)
        else:
            ref = traj[0]
        
        # Calculate RMSD
        rmsd = md.rmsd(traj, ref, atom_indices=traj.topology.select('name CA'))
        
        # Calculate RMSF
        rmsf = md.rmsf(traj, ref, atom_indices=traj.topology.select('name CA'))
        
        # Radius of gyration
        rg = md.compute_rg(traj)
        
        return {
            "n_frames": traj.n_frames,
            "rmsd": rmsd,
            "rmsf": rmsf,
            "radius_of_gyration": rg,
            "mean_rmsd": rmsd.mean(),
            "mean_rg": rg.mean()
        }

