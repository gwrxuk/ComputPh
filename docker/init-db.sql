-- =============================================================================
-- Database Initialization for Computational Drug Design Platform
-- =============================================================================

-- Create extensions
CREATE EXTENSION IF NOT EXISTS "uuid-ossp";

-- =============================================================================
-- Molecules Table
-- =============================================================================
CREATE TABLE IF NOT EXISTS molecules (
    id UUID PRIMARY KEY DEFAULT uuid_generate_v4(),
    smiles TEXT NOT NULL,
    name VARCHAR(255),
    molecular_weight FLOAT,
    logp FLOAT,
    hbd INTEGER,  -- H-bond donors
    hba INTEGER,  -- H-bond acceptors
    tpsa FLOAT,   -- Topological polar surface area
    rotatable_bonds INTEGER,
    properties JSONB,
    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
    updated_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
);

CREATE INDEX idx_molecules_smiles ON molecules(smiles);
CREATE INDEX idx_molecules_name ON molecules(name);

-- =============================================================================
-- Proteins Table
-- =============================================================================
CREATE TABLE IF NOT EXISTS proteins (
    id UUID PRIMARY KEY DEFAULT uuid_generate_v4(),
    uniprot_id VARCHAR(20),
    pdb_id VARCHAR(10),
    name VARCHAR(255),
    sequence TEXT NOT NULL,
    organism VARCHAR(255),
    function TEXT,
    structure_file_path TEXT,
    metadata JSONB,
    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
);

CREATE INDEX idx_proteins_uniprot ON proteins(uniprot_id);
CREATE INDEX idx_proteins_pdb ON proteins(pdb_id);

-- =============================================================================
-- Antibodies Table
-- =============================================================================
CREATE TABLE IF NOT EXISTS antibodies (
    id UUID PRIMARY KEY DEFAULT uuid_generate_v4(),
    name VARCHAR(255),
    heavy_chain_sequence TEXT,
    light_chain_sequence TEXT,
    vh_sequence TEXT,    -- Variable heavy
    vl_sequence TEXT,    -- Variable light
    cdr_h1 TEXT,
    cdr_h2 TEXT,
    cdr_h3 TEXT,
    cdr_l1 TEXT,
    cdr_l2 TEXT,
    cdr_l3 TEXT,
    isotype VARCHAR(20),
    species VARCHAR(100),
    target_antigen VARCHAR(255),
    binding_affinity FLOAT,
    metadata JSONB,
    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
);

CREATE INDEX idx_antibodies_name ON antibodies(name);
CREATE INDEX idx_antibodies_target ON antibodies(target_antigen);

-- =============================================================================
-- Docking Results Table
-- =============================================================================
CREATE TABLE IF NOT EXISTS docking_results (
    id UUID PRIMARY KEY DEFAULT uuid_generate_v4(),
    molecule_id UUID REFERENCES molecules(id),
    protein_id UUID REFERENCES proteins(id),
    docking_score FLOAT,
    binding_energy FLOAT,
    pose_file_path TEXT,
    interactions JSONB,
    software VARCHAR(100),
    parameters JSONB,
    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
);

CREATE INDEX idx_docking_molecule ON docking_results(molecule_id);
CREATE INDEX idx_docking_protein ON docking_results(protein_id);

-- =============================================================================
-- ML Predictions Table
-- =============================================================================
CREATE TABLE IF NOT EXISTS ml_predictions (
    id UUID PRIMARY KEY DEFAULT uuid_generate_v4(),
    entity_type VARCHAR(50),  -- 'molecule', 'protein', 'antibody'
    entity_id UUID,
    model_name VARCHAR(255),
    model_version VARCHAR(50),
    prediction_type VARCHAR(100),
    prediction_value FLOAT,
    confidence FLOAT,
    metadata JSONB,
    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
);

CREATE INDEX idx_ml_predictions_entity ON ml_predictions(entity_type, entity_id);
CREATE INDEX idx_ml_predictions_model ON ml_predictions(model_name);

-- =============================================================================
-- Experiments Table
-- =============================================================================
CREATE TABLE IF NOT EXISTS experiments (
    id UUID PRIMARY KEY DEFAULT uuid_generate_v4(),
    name VARCHAR(255) NOT NULL,
    description TEXT,
    experiment_type VARCHAR(100),
    status VARCHAR(50) DEFAULT 'pending',
    parameters JSONB,
    results JSONB,
    started_at TIMESTAMP,
    completed_at TIMESTAMP,
    created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
);

CREATE INDEX idx_experiments_name ON experiments(name);
CREATE INDEX idx_experiments_status ON experiments(status);

