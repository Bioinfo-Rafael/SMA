"""Exact neighbors on GPU, UMAP weights and igraph Leiden with a fixed seed."""

import random

import anndata as ad
import igraph as ig
import numpy as np
import scanpy as sc
from audit_inputs import require
from scipy import sparse
from settings import RUN


def neighbors(coords, k=20):
    """Return sorted Euclidean neighbors including self. Bound GPU memory per block."""
    import torch

    torch.set_float32_matmul_precision("highest")
    x = torch.as_tensor(np.ascontiguousarray(coords), device="cuda", dtype=torch.float32)
    result = []
    for part in x.split(2048):
        d = torch.cdist(part, x, compute_mode="donot_use_mm_for_euclid_dist")
        vals, ids = d.topk(k, largest=False, sorted=True)
        result.append((ids.cpu().numpy(), vals.cpu().numpy()))
        del d
    indices, distances = (np.concatenate(a) for a in zip(*result))
    # Ties among identical coordinates may put self in another position or outside k.
    rows = np.flatnonzero(indices[:, 0] != np.arange(len(x)))
    for i in rows:
        same = np.flatnonzero(indices[i] == i)
        j = int(same[0]) if same.size else k - 1
        indices[i, j] = indices[i, 0]
        distances[i, j] = distances[i, 0]
        indices[i, 0], distances[i, 0] = i, 0
    require(np.isfinite(distances).all() and np.all(distances[:, 0] == 0), "distances")
    return indices, distances


def weights(index, distance, k):
    from umap.umap_ import fuzzy_simplicial_set

    graph, _, _ = fuzzy_simplicial_set(
        sparse.csr_matrix((len(index), 1), dtype=np.float32),
        n_neighbors=k,
        random_state=np.random.RandomState(0),
        metric="euclidean",
        knn_indices=index[:, :k].copy(),
        knn_dists=distance[:, :k].copy(),
        set_op_mix_ratio=1.0,
        local_connectivity=1.0,
    )
    return graph.tocsr()


def igraph_from_weights(matrix):
    # Preserve Scanpy's weighted, undirected edge convention and vertex order.
    coo = matrix.tocoo()
    g = ig.Graph(n=matrix.shape[0], edges=np.column_stack([coo.row, coo.col]), directed=False)
    g.es["weight"] = coo.data
    return g


def leiden(graph, res, seed):
    ig.set_random_number_generator(random.Random(seed))
    try:
        part = graph.community_leiden(
            objective_function="modularity", weights="weight", resolution=res, n_iterations=2
        )
    finally:
        ig.set_random_number_generator(None)
    return np.asarray(part.membership, dtype=int)


def save_graph(tag, z, idx, dst, w):
    np.savez(RUN / f"{tag}_knn.npz", index=idx, dist=dst, z=z)
    sparse.save_npz(RUN / f"{tag}_weights.npz", w)


def project(tag):
    from sklearn.decomposition import PCA

    z = np.load(RUN / f"{tag}_knn.npz")["z"]
    a = ad.AnnData(z)
    a.obsm["X_pca"] = z
    a.obsp["connectivities"] = sparse.load_npz(RUN / f"{tag}_weights.npz")
    a.uns["neighbors"] = {
        "connectivities_key": "connectivities",
        "distances_key": "distances",
        "params": {"method": "umap", "metric": "euclidean", "n_neighbors": 15, "use_rep": "X_pca"},
    }
    init = PCA(n_components=2, random_state=0).fit_transform(z)
    sc.tl.umap(a, random_state=0, init_pos=init, maxiter=150 if len(a) > 100000 else 200)
    np.save(RUN / f"{tag}_umap.npy", a.obsm["X_umap"])
    print("UMAP", tag, len(a))


if __name__ == "__main__":
    import sys

    project(sys.argv[1])
