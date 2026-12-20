"""Reference implementations. Compare after attempting the exercises."""
import numpy as np


def overlap(train_ids, validation_ids):
    """01. Return the set of animals that appear in both collections."""
    return set(train_ids) & set(validation_ids)


def logistic_gradient(x, y, w):
    """02. Return the gradient of mean binary log loss at w. The intercept is a column of x."""
    z = np.clip(x @ w, -60, 60)
    p = 1 / (1 + np.exp(-z))
    return x.T @ (p - y) / len(y)


def stable_loss(logits, y):
    """03. Compute mean binary cross entropy from raw logits, including extreme inputs."""
    return np.mean(np.logaddexp(0, logits) - y * logits)


def remove_axis(x, train_mean, unit_axis):
    """04. Subtract the training mean, then remove each row's projection onto a unit vector."""
    centered = x - train_mean
    return centered - (centered @ unit_axis)[:, None] * unit_axis


def poisson_rate(counts, exposure):
    """05. Estimate a common Poisson rate per unit of exposure for independent observations."""
    return np.sum(counts) / np.sum(exposure)


def attend(q, k, v):
    """06. Return row-normalized scaled dot-product attention applied to v. Inputs are 2-D."""
    scores = q @ k.T / np.sqrt(q.shape[-1])
    weights = np.exp(scores - scores.max(axis=1, keepdims=True))
    return (weights / weights.sum(axis=1, keepdims=True)) @ v


def rc_dna(one_hot):
    """07. Reverse-complement a [4, L] one-hot DNA array with channel order A, C, G, T."""
    return one_hot[::-1, ::-1].copy()


def effective_loss(loss_means, sizes):
    """08. Combine mean losses from differently sized microbatches into one sample mean."""
    return np.dot(loss_means, sizes) / np.sum(sizes)


def flow_target(x0, eps, t):
    """09. Return (x_t, target_velocity) for rectified flow x_t = (1-t)x0 + t*eps at scalar t."""
    x_t = (1.0 - t) * x0 + t * eps
    return x_t, eps - x0


def kl_normal(mu, logvar):
    """10. Return mean per-sample KL(N(mu, exp(logvar)) || N(0, I)) for 2-D arrays [batch, dim]."""
    return float(np.mean(-0.5 * np.sum(1.0 + logvar - mu ** 2 - np.exp(logvar), axis=1)))


def message(features, neighbors):
    """11. Compute the row mean of neighbor features. neighbors[i] lists the indices for node i."""
    return features[neighbors].mean(axis=1)


def recall_at_one(similarity, matching_column):
    """12. Return the fraction of rows whose highest-scoring column is the true match."""
    return np.mean(np.argmax(similarity, axis=1) == matching_column)


def pairwise_distances(coords):
    """13. Return the [N, N] Euclidean distance matrix for 3-D coordinates of shape [N, 3]."""
    diff = coords[:, None, :] - coords[None, :, :]
    return np.sqrt(np.sum(diff ** 2, axis=-1))


def low_rank(x, weight, a, b):
    """14. Use row samples and linear-layer weight convention. Add the learned low-rank update."""
    return x @ weight.T + (x @ a.T) @ b.T


def ucb_select(means, stds, beta, k):
    """15. Return the sorted list/array of k indices with largest mu + beta*std (ties broken by index)."""
    scores = np.asarray(means) + beta * np.asarray(stds)
    chosen = np.argsort(-scores, kind="stable")[:k]
    return np.sort(chosen)


def animal_prob(logits, temperature):
    """16. For one animal, average replicate logits, divide by temperature, then apply sigmoid."""
    return 1 / (1 + np.exp(-np.mean(logits) / temperature))
