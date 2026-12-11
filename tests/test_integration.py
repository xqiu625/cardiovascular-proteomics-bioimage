import sys
from types import SimpleNamespace
import numpy as np
import pandas as pd
import pytest
from platelet_cv import integrate


def test_harmony_failure_is_not_silently_published(monkeypatch):
    def noop(*args, **kwargs): pass
    def fail(*args, **kwargs): raise ImportError('harmonypy unavailable')
    scanpy = SimpleNamespace(pp=SimpleNamespace(filter_genes=noop, normalize_total=noop, log1p=noop,
        highly_variable_genes=noop, pca=noop, neighbors=noop), tl=SimpleNamespace(umap=noop),
        external=SimpleNamespace(pp=SimpleNamespace(harmony_integrate=fail)))
    monkeypatch.setitem(sys.modules, 'scanpy', scanpy)
    a = SimpleNamespace(obs={'sample': [1,1,2,2]}, var=pd.DataFrame({'highly_variable':[True]*3}),
        X=np.ones((4,3)), layers={}, n_obs=4, uns={})
    with pytest.raises(ImportError, match='harmonypy'):
        integrate(a, {'integration': {'method': 'harmony'}})
    assert 'integration' not in a.uns
    with pytest.raises(ValueError, match='Unsupported'):
        integrate(a, {'integration': {'method': 'scvi'}})
    seen_seeds = {}
    def rec_neighbors(adata, **kw): seen_seeds['neighbors'] = kw.get('random_state')
    def rec_umap(adata, **kw): seen_seeds['umap'] = kw.get('random_state')
    scanpy.pp.neighbors = rec_neighbors
    scanpy.tl.umap = rec_umap
    assert integrate(a, {'random_seed': 7, 'integration': {'method': 'pca'}}).uns['integration']['rep'] == 'X_pca'
    assert seen_seeds == {'neighbors': 7, 'umap': 7}
