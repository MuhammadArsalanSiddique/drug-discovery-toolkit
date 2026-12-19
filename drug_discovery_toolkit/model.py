"""Drug-likeness scoring: demo ML model plus a labelled rule-based fallback.

The bundled training rows are small, synthetic demo data for teaching and
pipeline testing. They are NOT clinical, experimental, or validated ADMET
data, and scores must not be used for medical or regulatory decisions.
Companies should retrain on their own curated, licensed data.
"""

from .lipinski import lipinski_check

FEATURES = ("molecular_weight", "logp", "hydrogen_bond_donors", "hydrogen_bond_acceptors")

# (molecular_weight, logp, hydrogen_bond_donors, hydrogen_bond_acceptors, drug_like)
# Synthetic demo rows mirrored in data/sample_training.csv.
DEMO_TRAINING_DATA = [
    (180.2, 1.2, 1, 4, 1), (194.2, -0.1, 0, 6, 1), (206.3, 3.5, 1, 2, 1),
    (180.2, -3.2, 5, 6, 1), (256.3, 2.4, 2, 5, 1), (314.5, 3.1, 1, 6, 1),
    (361.4, 1.8, 3, 8, 1), (445.5, 4.2, 2, 9, 1), (152.2, 0.5, 2, 3, 1),
    (732.8, 6.2, 6, 12, 0), (408.6, 7.1, 1, 2, 0), (620.0, 2.0, 2, 8, 0),
    (300.0, 6.0, 1, 4, 0), (280.0, 1.0, 8, 6, 0), (290.0, 1.5, 2, 14, 0),
    (850.0, 8.0, 9, 15, 0), (540.0, 5.8, 6, 11, 0), (120.0, 7.5, 0, 1, 0),
]


def feature_vector(molecular_weight, logp, hydrogen_bond_donors, hydrogen_bond_acceptors):
    """Return model features in the fixed FEATURES order."""
    return [float(molecular_weight), float(logp),
            float(hydrogen_bond_donors), float(hydrogen_bond_acceptors)]


def rule_based_score(molecular_weight, logp, hydrogen_bond_donors, hydrogen_bond_acceptors):
    """Transparent fallback scorer: 1.0 minus 0.25 per Lipinski violation."""
    result = lipinski_check(molecular_weight, logp,
                            hydrogen_bond_donors, hydrogen_bond_acceptors)
    return max(0.0, 1.0 - 0.25 * len(result["violations"]))


def train_demo_model(training_data=None):
    """Train a scikit-learn logistic-regression model on demo/sample data.

    Raises ImportError if scikit-learn is not installed; callers can then
    use rule_based_score, which is always labelled as the fallback.
    """
    try:
        from sklearn.linear_model import LogisticRegression
        from sklearn.pipeline import Pipeline
        from sklearn.preprocessing import StandardScaler
    except ImportError as exc:
        raise ImportError(
            "scikit-learn is not installed; install requirements.txt "
            "or use the rule-based fallback scorer") from exc
    rows = DEMO_TRAINING_DATA if training_data is None else training_data
    features = [list(row[:4]) for row in rows]
    labels = [int(row[4]) for row in rows]
    if len(set(labels)) < 2:
        raise ValueError("training data needs both drug_like classes (0 and 1)")
    model = Pipeline([
        ("scaler", StandardScaler()),
        ("classifier", LogisticRegression(max_iter=1000)),
    ])
    model.fit(features, labels)
    return model


def ml_score(model, molecular_weight, logp, hydrogen_bond_donors, hydrogen_bond_acceptors):
    """Return the model's estimated probability of the drug_like class."""
    vector = [feature_vector(molecular_weight, logp,
                             hydrogen_bond_donors, hydrogen_bond_acceptors)]
    probabilities = model.predict_proba(vector)[0]
    classes = list(model.classes_)
    return float(probabilities[classes.index(1)])
