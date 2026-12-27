import argparse
import json
from itertools import count
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import yaml
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, confusion_matrix, f1_score, precision_score, recall_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import LabelEncoder, StandardScaler


def load_split_arrays(directory):
    root = Path(directory)
    train = np.load(root / "train" / "expression_matrix.npy")
    test = np.load(root / "test" / "expression_matrix.npy")
    train_labels = np.load(root / "train" / "labels_train.npy").reshape(-1)
    test_labels = np.load(root / "test" / "labels_test.npy").reshape(-1)
    return flatten_profiles(train), flatten_profiles(test), train_labels, test_labels


def flatten_profiles(matrix):
    if matrix.ndim not in (2, 3):
        raise ValueError(f"Expected a 2D or 3D expression array, got {matrix.shape}.")
    if matrix.ndim == 3:
        matrix = matrix.reshape(matrix.shape[0], -1)
    return matrix.astype(np.float32, copy=False)


def run_supervised(model_name, train, test, train_labels, test_labels, params, seed):
    params = params.copy()
    input_dim = train.shape[1]
    n_components = min(params.pop("n_components"), train.shape[0] - 1, input_dim)
    svd = TruncatedSVD(n_components=n_components, random_state=seed)
    train = svd.fit_transform(train)
    test = svd.transform(test)

    encoder = LabelEncoder().fit(np.concatenate([train_labels, test_labels]))
    y_train, y_test = encoder.transform(train_labels), encoder.transform(test_labels)
    if model_name == "logistic_regression":
        model = make_pipeline(StandardScaler(with_mean=False), LogisticRegression(random_state=seed, **params))
    else:
        from xgboost import XGBClassifier

        num_classes = len(encoder.classes_)
        objective = {"objective": "binary:logistic", "eval_metric": "logloss"}
        if num_classes > 2:
            objective = {"objective": "multi:softprob", "eval_metric": "mlogloss", "num_class": num_classes}
        model = XGBClassifier(random_state=seed, **objective, **params)
    model.fit(train, y_train)
    feature_info = {
        "feature_method": "pca",  # Original output name for the truncated SVD path.
        "input_dim": input_dim,
        "n_components": n_components,
        "explained_variance_ratio_sum": float(svd.explained_variance_ratio_.sum()),
    }
    return model, encoder, y_train, model.predict(train), y_test, model.predict(test), feature_info


def run_scanvi(train, test, train_labels, test_labels, params, seed):
    import anndata as ad
    import scvi

    scvi.settings.seed = seed
    train_labels = train_labels.astype(str)
    test_labels = test_labels.astype(str)
    unlabeled = params["unlabeled_category"]
    if unlabeled in train_labels or unlabeled in test_labels:
        raise ValueError("The configured unlabeled category must be distinct from reference labels.")

    # Pass all expression columns through to both models. No HVG filter or SVD.
    adata = ad.AnnData(np.concatenate([train, test], axis=0))
    adata.obs["labels"] = np.concatenate([train_labels, np.full(len(test_labels), unlabeled, dtype=object)])
    adata.obs["split"] = ["train"] * len(train_labels) + ["test"] * len(test_labels)
    scvi.model.SCVI.setup_anndata(adata, batch_key="split")
    reference = scvi.model.SCVI(
        adata, n_hidden=params["n_hidden"], n_latent=params["n_latent"], n_layers=params["n_layers"]
    )
    reference.train(max_epochs=params["scvi_max_epochs"], batch_size=params["batch_size"])
    model = scvi.model.SCANVI.from_scvi_model(
        reference, adata=adata, labels_key="labels", unlabeled_category=unlabeled
    )
    model.train(max_epochs=params["scanvi_max_epochs"], batch_size=params["batch_size"])

    predictions = np.asarray(model.predict(adata)).astype(str)
    encoder = LabelEncoder().fit(np.concatenate([train_labels, test_labels, predictions]))
    train_pred = encoder.transform(predictions[:len(train_labels)])
    test_pred = encoder.transform(predictions[len(train_labels):])
    feature_info = {
        "feature_method": "none",
        "raw_input_dim": train.shape[1],
        "scanvi_latent_dim": params["n_latent"],
        "feature_method_note": "scANVI learns its latent representation from all supplied features.",
    }
    return model, encoder, encoder.transform(train_labels), train_pred, encoder.transform(test_labels), test_pred, feature_info


def make_result_dir(args, feature_method, seed):
    cohort = args.disease_name.replace("'", "").replace(" ", "_")
    base = Path(args.result_folder) / args.task / cohort / args.model_name
    name = f"features_{feature_method}_rs{seed}"
    for index in count(1):
        path = base / (name if index == 1 else f"{name}_{index}")
        try:
            path.mkdir(parents=True)
        except FileExistsError:
            continue
        return path


def save_outputs(directory, configuration, encoder, y_train, train_pred, y_test, test_pred):
    metrics = {
        "train_accuracy": float(accuracy_score(y_train, train_pred)),
        "train_f1_macro": float(f1_score(y_train, train_pred, average="macro", zero_division=0)),
        "test_accuracy": float(accuracy_score(y_test, test_pred)),
        "test_f1_macro": float(f1_score(y_test, test_pred, average="macro", zero_division=0)),
        "test_precision_macro": float(precision_score(y_test, test_pred, average="macro", zero_division=0)),
        "test_recall_macro": float(recall_score(y_test, test_pred, average="macro", zero_division=0)),
        "classes": [str(c) for c in encoder.classes_],
    }
    (directory / "metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    (directory / "config.json").write_text(json.dumps(configuration, indent=2), encoding="utf-8")
    pd.DataFrame({"label": y_train, "prediction": train_pred}).to_csv(directory / "TrainingPred.txt", index=False)
    pd.DataFrame({"label": y_test, "prediction": test_pred}).to_csv(directory / "TestPred.txt", index=False)
    pd.DataFrame(confusion_matrix(y_test, test_pred)).to_csv(directory / "TestConfusionMatrix.csv", index=False, header=False)

    # Preserve the archive's text format, including the unused loss fields.
    summary = (
        "\n-------------BEST TEST ACCURACY MODEL ID INFO: 0 -------------\n"
        "--- TRAIN ---\nBEST MODEL TRAIN LOSS: 0\n"
        f"BEST MODEL TRAIN ACCURACY: {metrics['train_accuracy']}\n"
        f"BEST MODEL TRAIN F1 SCORE: {metrics['train_f1_macro']}\n"
        "--- TEST ---\nBEST MODEL TEST LOSS: 0\n"
        f"BEST MODEL TEST ACCURACY: {metrics['test_accuracy']}\n"
        f"BEST MODEL TEST F1 SCORE: {metrics['test_f1_macro']}\n"
    )
    (directory / "best_model_info.txt").write_text(summary, encoding="utf-8")
    print(summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model_name", choices=("logistic_regression", "xgboost", "scanvi"), required=True)
    parser.add_argument("--dataset_output_dir", required=True)
    parser.add_argument("--result_folder", default="Simple_model_results")
    parser.add_argument("--task", required=True)
    parser.add_argument("--disease_name", required=True, help="Cohort name recorded in the output directory.")
    parser.add_argument("--label_column", required=True, help="Metadata recorded in config.json.")
    parser.add_argument("--tissue_general", default=None)
    parser.add_argument("--sample_ratio", type=float, default=None)
    parser.add_argument("--random_state", type=int, default=None)
    parser.add_argument("--config", type=Path, help="Model configuration YAML. Defaults to configs/<model_name>.yaml.")
    args = parser.parse_args()

    config_path = args.config or Path(__file__).with_name("configs") / f"{args.model_name}.yaml"
    settings = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    seed = settings["random_state"] if args.random_state is None else args.random_state
    params = settings["hyperparameters"]
    data = load_split_arrays(args.dataset_output_dir)
    if args.model_name == "scanvi":
        result = run_scanvi(*data, params, seed)
    else:
        result = run_supervised(args.model_name, *data, params, seed)

    model, encoder, y_train, train_pred, y_test, test_pred, feature_info = result
    configuration = {**vars(args), **params, **feature_info, "random_state": seed}
    configuration.pop("config")
    directory = make_result_dir(args, feature_info["feature_method"], seed)
    if args.model_name == "scanvi":
        model.save(str(directory / "scanvi_model"), overwrite=True)
    else:
        joblib.dump(model, directory / "model.pkl")
    save_outputs(directory, configuration, encoder, y_train, train_pred, y_test, test_pred)


if __name__ == "__main__":
    main()
