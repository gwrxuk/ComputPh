"""
Machine Learning Utilities
==========================

Common ML utilities for drug design.
"""

from typing import List, Dict, Optional, Tuple, Any
from pathlib import Path
import numpy as np
from loguru import logger


class FeatureExtractor:
    """Extract molecular features for ML."""
    
    def __init__(self):
        """Initialize feature extractor."""
        self._setup_rdkit()
        logger.info("FeatureExtractor initialized")
    
    def _setup_rdkit(self):
        """Setup RDKit."""
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem, Descriptors
            self.Chem = Chem
            self.AllChem = AllChem
            self.Descriptors = Descriptors
        except ImportError:
            logger.error("RDKit not available")
            raise
    
    def get_fingerprint(
        self,
        smiles: str,
        fp_type: str = "morgan",
        radius: int = 2,
        n_bits: int = 2048
    ) -> Optional[np.ndarray]:
        """
        Get molecular fingerprint.
        
        Args:
            smiles: SMILES string
            fp_type: Fingerprint type
            radius: Morgan radius
            n_bits: Number of bits
            
        Returns:
            Fingerprint as numpy array
        """
        mol = self.Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        
        if fp_type == "morgan":
            fp = self.AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
        elif fp_type == "rdkit":
            fp = self.Chem.RDKFingerprint(mol, fpSize=n_bits)
        else:
            raise ValueError(f"Unknown fingerprint type: {fp_type}")
        
        return np.array(fp)
    
    def get_descriptors(
        self,
        smiles: str,
        descriptor_list: Optional[List[str]] = None
    ) -> Optional[Dict[str, float]]:
        """
        Get molecular descriptors.
        
        Args:
            smiles: SMILES string
            descriptor_list: List of descriptors to compute
            
        Returns:
            Dictionary of descriptor values
        """
        mol = self.Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        
        if descriptor_list is None:
            descriptor_list = [
                'MolWt', 'MolLogP', 'TPSA', 'NumHDonors',
                'NumHAcceptors', 'NumRotatableBonds', 'RingCount'
            ]
        
        descriptors = {}
        for name in descriptor_list:
            if hasattr(self.Descriptors, name):
                func = getattr(self.Descriptors, name)
                try:
                    descriptors[name] = func(mol)
                except Exception:
                    descriptors[name] = None
        
        return descriptors
    
    def batch_fingerprints(
        self,
        smiles_list: List[str],
        **kwargs
    ) -> np.ndarray:
        """
        Get fingerprints for batch of molecules.
        
        Args:
            smiles_list: List of SMILES
            **kwargs: Fingerprint parameters
            
        Returns:
            Fingerprint matrix
        """
        fps = []
        for smiles in smiles_list:
            fp = self.get_fingerprint(smiles, **kwargs)
            if fp is not None:
                fps.append(fp)
            else:
                fps.append(np.zeros(kwargs.get('n_bits', 2048)))
        
        return np.array(fps)
    
    def get_protein_features(
        self,
        sequence: str,
        feature_type: str = "composition"
    ) -> np.ndarray:
        """
        Get protein sequence features.
        
        Args:
            sequence: Amino acid sequence
            feature_type: Feature type ('composition', 'physicochemical')
            
        Returns:
            Feature vector
        """
        amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
        
        if feature_type == "composition":
            # Amino acid composition
            features = np.zeros(20)
            for i, aa in enumerate(amino_acids):
                features[i] = sequence.count(aa) / len(sequence)
            return features
        
        elif feature_type == "physicochemical":
            # Physicochemical properties
            hydrophobicity = sum(1 for aa in sequence if aa in 'AILV') / len(sequence)
            charge = (sequence.count('K') + sequence.count('R') - 
                     sequence.count('D') - sequence.count('E')) / len(sequence)
            aromatic = sum(1 for aa in sequence if aa in 'FWY') / len(sequence)
            polar = sum(1 for aa in sequence if aa in 'STNQ') / len(sequence)
            
            return np.array([hydrophobicity, charge, aromatic, polar])
        
        return np.zeros(20)


class ModelTrainer:
    """Train machine learning models."""
    
    def __init__(self, model_dir: str = "./models"):
        """
        Initialize trainer.
        
        Args:
            model_dir: Directory for saving models
        """
        self.model_dir = Path(model_dir)
        self.model_dir.mkdir(parents=True, exist_ok=True)
        logger.info(f"ModelTrainer initialized. Model dir: {self.model_dir}")
    
    def train_classifier(
        self,
        X: np.ndarray,
        y: np.ndarray,
        model_type: str = "random_forest",
        **kwargs
    ) -> Any:
        """
        Train classification model.
        
        Args:
            X: Feature matrix
            y: Labels
            model_type: Model type
            **kwargs: Model parameters
            
        Returns:
            Trained model
        """
        from sklearn.model_selection import train_test_split
        from sklearn.metrics import accuracy_score, classification_report
        
        # Split data
        X_train, X_test, y_train, y_test = train_test_split(
            X, y, test_size=0.2, random_state=42
        )
        
        # Select model
        if model_type == "random_forest":
            from sklearn.ensemble import RandomForestClassifier
            model = RandomForestClassifier(
                n_estimators=kwargs.get('n_estimators', 100),
                random_state=42
            )
        elif model_type == "gradient_boosting":
            from sklearn.ensemble import GradientBoostingClassifier
            model = GradientBoostingClassifier(random_state=42)
        elif model_type == "svm":
            from sklearn.svm import SVC
            model = SVC(random_state=42)
        else:
            raise ValueError(f"Unknown model type: {model_type}")
        
        # Train
        model.fit(X_train, y_train)
        
        # Evaluate
        y_pred = model.predict(X_test)
        accuracy = accuracy_score(y_test, y_pred)
        
        logger.info(f"Model accuracy: {accuracy:.4f}")
        logger.info(f"\n{classification_report(y_test, y_pred)}")
        
        return model
    
    def train_regressor(
        self,
        X: np.ndarray,
        y: np.ndarray,
        model_type: str = "random_forest",
        **kwargs
    ) -> Any:
        """
        Train regression model.
        
        Args:
            X: Feature matrix
            y: Target values
            model_type: Model type
            **kwargs: Model parameters
            
        Returns:
            Trained model
        """
        from sklearn.model_selection import train_test_split
        from sklearn.metrics import mean_squared_error, r2_score
        
        X_train, X_test, y_train, y_test = train_test_split(
            X, y, test_size=0.2, random_state=42
        )
        
        if model_type == "random_forest":
            from sklearn.ensemble import RandomForestRegressor
            model = RandomForestRegressor(
                n_estimators=kwargs.get('n_estimators', 100),
                random_state=42
            )
        elif model_type == "gradient_boosting":
            from sklearn.ensemble import GradientBoostingRegressor
            model = GradientBoostingRegressor(random_state=42)
        else:
            raise ValueError(f"Unknown model type: {model_type}")
        
        model.fit(X_train, y_train)
        
        y_pred = model.predict(X_test)
        rmse = np.sqrt(mean_squared_error(y_test, y_pred))
        r2 = r2_score(y_test, y_pred)
        
        logger.info(f"RMSE: {rmse:.4f}, R²: {r2:.4f}")
        
        return model
    
    def save_model(
        self,
        model: Any,
        name: str,
        format: str = "joblib"
    ) -> str:
        """
        Save trained model.
        
        Args:
            model: Trained model
            name: Model name
            format: Save format ('joblib', 'pickle')
            
        Returns:
            Path to saved model
        """
        if format == "joblib":
            import joblib
            path = self.model_dir / f"{name}.joblib"
            joblib.dump(model, path)
        elif format == "pickle":
            import pickle
            path = self.model_dir / f"{name}.pkl"
            with open(path, 'wb') as f:
                pickle.dump(model, f)
        else:
            raise ValueError(f"Unknown format: {format}")
        
        logger.info(f"Model saved to {path}")
        return str(path)
    
    def load_model(
        self,
        path: str
    ) -> Any:
        """
        Load trained model.
        
        Args:
            path: Path to model
            
        Returns:
            Loaded model
        """
        if path.endswith('.joblib'):
            import joblib
            return joblib.load(path)
        elif path.endswith('.pkl'):
            import pickle
            with open(path, 'rb') as f:
                return pickle.load(f)
        else:
            raise ValueError("Unknown model format")
    
    def cross_validate(
        self,
        model: Any,
        X: np.ndarray,
        y: np.ndarray,
        cv: int = 5,
        scoring: str = "accuracy"
    ) -> Dict[str, float]:
        """
        Perform cross-validation.
        
        Args:
            model: Model to evaluate
            X: Features
            y: Labels
            cv: Number of folds
            scoring: Scoring metric
            
        Returns:
            Cross-validation results
        """
        from sklearn.model_selection import cross_val_score
        
        scores = cross_val_score(model, X, y, cv=cv, scoring=scoring)
        
        return {
            'mean': scores.mean(),
            'std': scores.std(),
            'scores': scores.tolist()
        }

