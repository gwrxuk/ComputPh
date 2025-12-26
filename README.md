# 🧬 Computational Biology & AI-Driven Drug Design Platform

A comprehensive Docker-based platform for computational drug design, structural biology, antibody engineering, and protein drug design.

## 🚀 Features

### 💊 Drug Design
- **Molecular Property Calculation**: Calculate MW, LogP, TPSA, QED, Lipinski's rules
- **Virtual Screening**: Similarity-based and pharmacophore screening
- **Molecular Docking**: Protein-ligand docking with AutoDock Vina
- **ADMET Prediction**: Absorption, distribution, metabolism, excretion, toxicity
- **De Novo Generation**: AI-driven molecule generation and optimization

### 🔬 Structure Biology
- **Protein Structure Prediction**: ESMFold and AlphaFold integration
- **Structure Analysis**: Secondary structure, contact maps, binding sites
- **Molecular Dynamics**: OpenMM-powered simulations
- **PDB Utilities**: Download, parse, and manipulate structures

### 🧪 Antibody Engineering
- **Sequence Analysis**: CDR identification, numbering (IMGT, Kabat, Chothia)
- **CDR Engineering**: Affinity maturation, variant generation
- **Humanization**: Framework selection, back-mutation analysis
- **Developability**: Aggregation, viscosity, expression assessment

### 🧫 Protein Drug Design
- **Sequence Design**: Inverse folding, functional site design
- **Peptide Design**: CPP, antimicrobial peptide design
- **Stability Engineering**: Consensus design, disulfide engineering
- **PPI Design**: Binder design and optimization

## 📦 Quick Start

### Prerequisites
- Docker & Docker Compose
- NVIDIA GPU (optional but recommended)
- 16GB+ RAM

### Installation

1. **Clone the repository**
```bash
git clone https://github.com/yourusername/ComputPh.git
cd ComputPh
```

2. **Build the Docker image**

For GPU systems:
```bash
docker-compose build compbio-gpu
```

For CPU-only systems:
```bash
docker-compose --profile cpu build compbio-cpu
```

3. **Start the platform**

GPU version:
```bash
docker-compose up compbio-gpu
```

CPU version:
```bash
docker-compose --profile cpu up compbio-cpu
```

4. **Access Jupyter Lab**

Open your browser and navigate to:
- GPU version: http://localhost:8888
- CPU version: http://localhost:8889

## 📁 Project Structure

```
ComputPh/
├── docker/
│   ├── Dockerfile           # GPU-enabled Docker image
│   ├── Dockerfile.cpu       # CPU-only Docker image
│   └── init-db.sql          # Database initialization
├── src/
│   ├── drug_design/         # Drug design modules
│   │   ├── molecular_properties.py
│   │   ├── virtual_screening.py
│   │   ├── docking.py
│   │   ├── admet.py
│   │   └── generation.py
│   ├── structure_biology/   # Structural biology modules
│   │   ├── structure_prediction.py
│   │   ├── structure_analysis.py
│   │   ├── molecular_dynamics.py
│   │   └── pdb_utils.py
│   ├── antibody_engineering/ # Antibody modules
│   │   ├── antibody_analysis.py
│   │   ├── cdr_engineering.py
│   │   ├── humanization.py
│   │   └── developability.py
│   ├── protein_design/      # Protein design modules
│   │   ├── sequence_design.py
│   │   ├── peptide_design.py
│   │   ├── stability.py
│   │   └── ppi_design.py
│   └── utils/               # Utility modules
│       ├── visualization.py
│       ├── io_utils.py
│       └── ml_utils.py
├── notebooks/               # Jupyter notebooks
├── scripts/                 # Example scripts
├── data/                    # Data directory
├── configs/                 # Configuration files
├── tests/                   # Unit tests
├── docker-compose.yml
├── requirements.txt
└── README.md
```

## 🔧 Usage Examples

### Drug Design

```python
from src.drug_design import MolecularPropertyCalculator, ADMETPredictor

# Calculate molecular properties
calc = MolecularPropertyCalculator()
props = calc.calculate("CC(=O)Oc1ccccc1C(=O)O")  # Aspirin
print(f"MW: {props.molecular_weight:.1f}, QED: {props.qed:.3f}")

# Predict ADMET properties
admet = ADMETPredictor()
profile = admet.predict("CC(C)Cc1ccc(cc1)C(C)C(=O)O")  # Ibuprofen
print(f"Bioavailability: {profile.bioavailability:.1f}%")
```

### Structure Prediction

```python
from src.structure_biology import ProteinStructurePredictor

# Predict structure with ESMFold
predictor = ProteinStructurePredictor()
result = predictor.predict(
    "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQV",
    output_path="structure.pdb"
)
print(f"Mean pLDDT: {result.mean_plddt:.1f}")
```

### Antibody Analysis

```python
from src.antibody_engineering import AntibodyAnalyzer, DevelopabilityAssessor

# Analyze antibody
analyzer = AntibodyAnalyzer()
antibody = analyzer.analyze(heavy_chain, light_chain)
cdrs = analyzer.get_cdr_sequences(antibody)
print(f"CDR-H3: {cdrs['H3']}")

# Assess developability
assessor = DevelopabilityAssessor()
profile = assessor.assess(heavy_chain, light_chain)
print(f"Risk: {profile.overall_developability}")
```

## 🐳 Docker Services

| Service | Port | Description |
|---------|------|-------------|
| `compbio-gpu` | 8888 | Main platform with GPU support |
| `compbio-cpu` | 8889 | CPU-only version |
| `postgres` | 5432 | Results database (full profile) |
| `redis` | 6379 | Job queue (full profile) |
| `mlflow` | 5002 | Experiment tracking (full profile) |

### Profiles

```bash
# Basic GPU setup
docker-compose up compbio-gpu

# Basic CPU setup
docker-compose --profile cpu up

# Full setup with database and MLflow
docker-compose --profile full up
```

## 🧪 Running Tests

```bash
# Inside container
pytest tests/ -v

# Or from host
docker-compose exec compbio-gpu pytest tests/ -v
```

## 📊 Key Dependencies

| Package | Version | Purpose |
|---------|---------|---------|
| PyTorch | 2.1+ | Deep learning |
| RDKit | 2023.09+ | Cheminformatics |
| OpenMM | 8.0+ | Molecular dynamics |
| BioPython | 1.81+ | Bioinformatics |
| ESM | 2.0+ | Protein language models |
| MDTraj | 1.9+ | Trajectory analysis |

## 🤝 Contributing

1. Fork the repository
2. Create a feature branch
3. Commit your changes
4. Push to the branch
5. Open a Pull Request

## 📄 License

This project is licensed under the MIT License - see the LICENSE file for details.

## 📚 References

- ESMFold: https://github.com/facebookresearch/esm
- AlphaFold: https://github.com/deepmind/alphafold
- OpenMM: https://openmm.org
- RDKit: https://www.rdkit.org
- ANARCI: https://github.com/oxpig/ANARCI

## 📧 Contact

For questions or support, please open an issue on GitHub.

---

**Happy Computing! 🧬💻**

